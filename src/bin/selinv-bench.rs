//! Benchmark driver: `selinv-bench <suite> [reps] [name-filter]`, CSV on stdout.
//!
//! Suites: `rust` (method comparison), `kernels` (ablation), `threads` (scaling),
//! `scaling` (growth with n). Results are checked before they are reported:
//! selinv by its residual, the baselines by comparing diagonals with selinv.
//! A `threads` value is a maximum; small problems run on one thread regardless.
//! `factor_s` = 0 in the `scaling` suite means "not measured".

use selinv::baseline::{dense_inverse, SimplicialLdl};
use selinv::*;
use std::hint::black_box;
use std::sync::Arc;
use std::time::Instant;

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    let k = v.len() / 2;
    if v.len() % 2 == 1 { v[k] } else { 0.5 * (v[k - 1] + v[k]) }
}

/// Median time of `reps` runs; `setup` is not timed. There is an untimed warm-up
/// run unless `reps` = 1.
fn time<S, R>(reps: usize, mut setup: impl FnMut() -> S, mut f: impl FnMut(S) -> R) -> (f64, R) {
    let mut last = None;
    if reps > 1 {
        f(setup());
    }
    let mut t = Vec::new();
    for _ in 0..reps {
        let s = setup();
        let t0 = Instant::now();
        let r = black_box(f(s));
        t.push(t0.elapsed().as_secs_f64());
        last = Some(r);
    }
    (median(t), last.unwrap())
}

fn suite() -> Vec<(&'static str, SymCsc)> {
    vec![
        ("lap2d_100", gen::laplace2d(100, 100, 0.01)),
        ("lap2d_300", gen::laplace2d(300, 300, 0.01)),
        ("lap2d_1000", gen::laplace2d(1000, 1000, 0.01)),
        ("spde2d_100", gen::spde2d(100, 100, 0.1)),
        ("spde2d_300", gen::spde2d(300, 300, 0.1)),
        ("lap3d_20", gen::laplace3d(20, 20, 20, 0.01)),
        ("lap3d_32", gen::laplace3d(32, 32, 32, 0.01)),
        ("fem3d_12x3", gen::fem3d(12, 12, 12, 3, 1)),
        ("fem3d_16x3", gen::fem3d(16, 16, 16, 3, 1)),
        ("chain_300k", gen::tree(300_000, 1)),
        ("tree_300k", gen::tree(300_000, 3)),
        ("random_20k", gen::random(20_000, 3.0, 1.1, false, 7)),
    ]
}

fn max_diff(a: &[f64], b: &[f64]) -> f64 {
    let scale = b.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    // NaN marks columns that a sampled method skipped; there must be some that were not.
    let mut computed = a.iter().zip(b).filter(|(x, _)| !x.is_nan()).peekable();
    assert!(computed.peek().is_some(), "nothing was computed");
    computed.fold(0.0f64, |m, (x, y)| m.max((x - y).abs())) / scale
}

struct Case<'a> {
    name: &'a str,
    a: &'a SymCsc,
    sym: Arc<Symbolic>,
}

impl Case<'_> {
    fn row(&self, method: &str, threads: usize, factor: f64, invert: f64, err: f64, note: &str) {
        assert!(err < 1e-8, "{} {method}: error {err}", self.name);
        println!("{},{},{},{},{method},{threads},{factor:.6e},{invert:.6e},{err:.1e},{note}", self.name, self.a.n(), self.a.nnz_lower(), self.sym.nnz_l());
    }

    /// Supernodal method; returns the diagonal for checking the others against.
    fn supernodal(&self, label: &str, sym: &Arc<Symbolic>, method: Method, kernel: Kernel, threads: usize, reps: usize, reference: Option<&[f64]>) -> Vec<f64> {
        let (tf, f) = time(reps, || (), |_| Factor::new(sym.clone(), self.a, method, threads).unwrap());
        let (ti, z) = time(reps, || f.clone(), |f| f.selected_inverse(kernel, threads).unwrap());
        let d = z.diag();
        let err = z.identity_residual(self.a).max(reference.map_or(0.0, |r| max_diff(&d, r)));
        let note = if method == Method::Cholesky {
            format!("{:.1}|{:.1} GF/s", sym.factor_flops() / tf / 1e9, sym.inverse_flops() / ti / 1e9)
        } else {
            String::new()
        };
        self.row(label, threads, tf, ti, err, &note);
        d
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let what = args.get(1).map(String::as_str).unwrap_or("rust");
    let reps: usize = args.get(2).map_or(5, |s| s.parse().expect("reps must be a number"));
    println!("matrix,n,nnz_a,nnz_l,method,threads,factor_s,invert_s,error,note");

    let problems = match what {
        "scaling" => {
            let mut v = Vec::new();
            for m in [50usize, 100, 200, 400, 800, 1600] {
                v.push(("lap2d", gen::laplace2d(m, m, 0.01)));
            }
            for m in [10usize, 15, 20, 30, 40, 50] {
                v.push(("lap3d", gen::laplace3d(m, m, m, 0.01)));
            }
            v
        }
        _ => suite(),
    };

    let filter = args.get(3).map_or("", String::as_str);
    for (name, a) in problems.iter().filter(|p| p.0.contains(filter)) {
        let (t_sym, sym) = time(reps.clamp(2, 3), || (), |_| Arc::new(Symbolic::analyze(a, &Ordering::Amd, Relax::default()).unwrap()));
        let c = Case { name, a, sym: sym.clone() };
        match what {
            "rust" => {
                let z = c.supernodal("selinv", &sym, Method::Cholesky, Kernel::Auto, 1, reps, None);
                c.supernodal("selinv-ldlt", &sym, Method::Ldlt, Kernel::Auto, 1, reps, Some(&z));
                c.supernodal("selinv", &sym, Method::Cholesky, Kernel::Auto, 8, reps, Some(&z));
                c.row("analysis (AMD+symbolic)", 1, t_sym, 0.0, 0.0, "");

                let small = sym.inverse_flops() < 5e9;
                let r = if small { reps } else { 3 }; // a single run can be off by a factor of 5
                let (tf, ldl) = time(r, || (), |_| SimplicialLdl::new(&sym, a).unwrap());
                let (ti, d) = time(r, || (), |_| ldl.takahashi_diag());
                c.row("simplicial Takahashi", 1, tf, ti, max_diff(&d, &z), "");
                // Column sampling keeps this affordable; the time is scaled up to all n columns.
                let cols = if small { 2000 } else { 200 };
                let (d, done, t) = ldl.direct_diag(cols);
                let t = t * a.n() as f64 / done as f64;
                let note = if done < a.n() { format!("extrapolated from {done} columns") } else { String::new() };
                c.row("direct inversion", 1, tf, t, max_diff(&d, &z), &note);
                if a.n() <= 10_000 {
                    let (t, d) = time(1, || (), |_| dense_inverse(a, true).unwrap());
                    let d: Vec<f64> = (0..a.n()).map(|j| d[j * (a.n() + 1)]).collect();
                    c.row("dense LAPACK", 0, 0.0, t, max_diff(&d, &z), "Accelerate default threading; time includes factorization");
                }
            }
            "kernels" => {
                let exact = Arc::new(Symbolic::analyze(a, &Ordering::Amd, Relax::none()).unwrap());
                for (rl, s) in [("exact", &exact), ("relaxed", &sym)] {
                    for (kl, k) in [("auto", Kernel::Auto), ("block-in-place (Alg. 4)", Kernel::BlockInPlace), ("gather", Kernel::Gather), ("scalar", Kernel::Scalar)] {
                        if k == Kernel::Scalar && sym.inverse_flops() > 5e9 {
                            continue;
                        }
                        c.supernodal(&format!("{rl}/{kl}"), s, Method::Cholesky, k, 1, reps, None);
                    }
                }
            }
            "threads" => {
                for t in [1, 2, 4, 6, 8, 10] {
                    c.supernodal("selinv", &sym, Method::Cholesky, Kernel::Auto, t, reps, None);
                }
            }
            "scaling" => {
                let z = c.supernodal("selinv", &sym, Method::Cholesky, Kernel::Auto, 1, reps, None);
                let ldl = SimplicialLdl::new(&sym, a).unwrap();
                if sym.inverse_flops() < 1e10 {
                    let (ti, d) = time(1, || (), |_| ldl.takahashi_diag());
                    c.row("simplicial Takahashi", 1, 0.0, ti, max_diff(&d, &z), "");
                }
                let (d, done, t) = ldl.direct_diag(200);
                c.row("direct inversion", 1, 0.0, t * a.n() as f64 / done as f64, max_diff(&d, &z), "extrapolated from 200 columns");
            }
            _ => panic!("unknown suite {what}"),
        }
    }
}
