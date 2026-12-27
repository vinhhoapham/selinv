//! Accuracy: closed forms, ill-conditioned, badly scaled and indefinite matrices,
//! invariances and identities, and a randomized comparison with an independent oracle.
mod common;
use common::*;
use selinv::*;
use std::sync::Arc;

fn factor(m: &Mat, method: Method) -> Result<Factor, Error> {
    let a = m.sym();
    Factor::new(Arc::new(Symbolic::analyze(&a, &Ordering::Amd, Relax::default())?), &a, method, 1)
}

/// Random edges: a spanning tree of most nodes plus extras.
fn random_edges(n: usize, extra: usize, rng: &mut Rng) -> Edges {
    let mut e: Edges = (1..n).filter_map(|i| rng.chance(0.9).then(|| (i, rng.below(i)))).collect();
    e.extend((0..extra).map(|_| (rng.below(n), rng.below(n))).filter(|e| e.0 != e.1));
    e
}

/// Q diag(ev) Q' for a product Q of random Householder reflections.
fn with_spectrum(ev: &[f64], rng: &mut Rng) -> Mat {
    let n = ev.len();
    let mut a = vec![0.0; n * n];
    (0..n).for_each(|i| a[i * (n + 1)] = ev[i]);
    for _ in 0..4 {
        let v: Vec<f64> = (0..n).map(|_| rng.range(-1.0, 1.0)).collect();
        let vv: f64 = v.iter().map(|x| x * x).sum();
        let av: Vec<f64> = (0..n).map(|i| (0..n).map(|j| a[i + j * n] * v[j]).sum::<f64>() * 2.0 / vv).collect();
        let c = v.iter().zip(&av).map(|(x, y)| x * y).sum::<f64>() / vv;
        for j in 0..n {
            for i in 0..n {
                a[i + j * n] += -av[i] * v[j] - v[i] * av[j] + 2.0 * c * v[i] * v[j];
            }
        }
    }
    Mat::from_dense(n, &a)
}

#[test]
fn oracle_is_right() {
    // inv(Hilbert) has known integer entries; H is scaled so that it is exact.
    let mut m = Mat::new(8);
    let lcm = 360360.0;
    for i in 0..8 {
        (0..=i).for_each(|j| m.add(i, j, lcm / (i + j + 1) as f64));
    }
    let o = Oracle::new(&m);
    let binom = |n: usize, k: usize| (1..=k).fold(1.0, |b, q| b * (n + 1 - q) as f64 / q as f64);
    for i in 1..=8usize {
        for j in 1..=8usize {
            let sign = if (i + j) % 2 == 0 { 1.0 } else { -1.0 };
            let want = sign * (i + j - 1) as f64 * binom(7 + i, 8 - j) * binom(7 + j, 8 - i) * binom(i + j - 2, i - 1).powi(2) / lcm;
            assert!((o.at(i - 1, j - 1) - want).abs() < 1e-13 * want.abs(), "{i} {j}");
        }
    }
    assert!(oracle(&Mat { n: 2, t: vec![(0, 0, 1.0), (1, 0, 2.0), (1, 1, 4.0)] }).is_none());
    let e = eigenvalues(3, &[2.0, -1.0, 0.0, -1.0, 2.0, -1.0, 0.0, -1.0, 2.0]);
    for (e, want) in e.iter().zip([2.0 - 2f64.sqrt(), 2.0, 2.0 + 2f64.sqrt()]) {
        assert!((e - want).abs() < 1e-14);
    }
}

#[test]
fn tridiagonal_closed_form() {
    // tridiag(-1, 2, -1): inv[i, j] = (i+1)(n-j)/(n+1) for i <= j, determinant n + 1.
    for n in [1, 2, 3, 10, 1000, 20_000] {
        let mut m = Mat::new(n);
        (0..n).for_each(|i| m.add(i, i, 2.0));
        (1..n).for_each(|i| m.add(i, i - 1, -1.0));
        for ordering in [Ordering::Amd, Ordering::Natural] {
            let z = selected_inverse(&m.sym(), &Options { ordering, ..Default::default() }).unwrap();
            let c = z.to_csc(true);
            // The condition number is about (2n/pi)^2 / 2, half that for each entry's own scale.
            let tol = 8.0 * EPS * (n * n) as f64;
            for j in 0..n {
                for q in c.colptr[j]..c.colptr[j + 1] {
                    let i = c.rowidx[q] as usize;
                    let want = (i + 1) as f64 * (n - j) as f64 / (n + 1) as f64;
                    assert!((c.values[q] - want).abs() <= tol * want, "n={n} ({i},{j}): {} {want}", c.values[q]);
                }
            }
            assert!((z.log_abs_det() - ((n + 1) as f64).ln()).abs() < EPS * (n * n) as f64 + 1e-14);
        }
        tally(1);
    }
}

#[test]
fn ar1_covariance() {
    // Precision of a stationary AR(1) process: covariance phi^|i-j| / (1 - phi^2).
    for phi in [0.0, 0.3, -0.7, 0.95, 0.999, -0.9999] {
        let n = 50_000;
        let mut m = Mat::new(n);
        (0..n).for_each(|i| m.add(i, i, if i == 0 || i == n - 1 { 1.0 } else { 1.0 + phi * phi }));
        (1..n).for_each(|i| m.add(i, i - 1, -phi));
        let var = 1.0 / ((1.0 - phi) * (1.0 + phi));
        let cond = ((1.0 + phi.abs()) / (1.0 - phi.abs())).powi(2);
        let tol = 100.0 * EPS * cond * var;
        for threads in [1, 4] {
            let z = selected_inverse(&m.sym(), &Options { threads, ..Default::default() }).unwrap();
            for (i, d) in z.diag().iter().enumerate() {
                assert!((d - var).abs() <= tol, "phi={phi} var {i}: {d} {var}");
            }
            for i in 1..n {
                assert!((z.get(i, i - 1).unwrap() - phi * var).abs() <= tol, "phi={phi} cov {i}");
            }
            // det of the precision matrix is 1 - phi^2.
            assert!((z.log_abs_det() + var.ln()).abs() < 1e-14 * n as f64 * cond.sqrt());
        }
        // Lags far outside the pattern.
        let at: Vec<(u32, u32)> = [0, 1, 2, 5, 40].iter().map(|k| (777 + k, 777)).collect();
        let (v, ..) = selected_entries(&m.sym(), &at, &Options::default(), None).unwrap();
        for (v, k) in v.iter().zip([0, 1, 2, 5, 40]) {
            assert!((v - phi.powi(k) * var).abs() <= tol, "phi={phi} lag {k}");
        }
        tally(1);
    }
}

#[test]
fn arrow_and_random_effects_closed_form() {
    // D plus one dense row: Schur complement s = c - sum b_i^2 / d_i.
    let n = 30_000;
    let mut rng = Rng::new(20);
    for hub in [0, n / 3, n - 1] {
        let d: Vec<f64> = (0..n).map(|_| 10f64.powf(rng.range(-3.0, 3.0))).collect();
        let b: Vec<f64> = d.iter().map(|d| rng.range(-1.0, 1.0) * d.sqrt()).collect();
        let others = || (0..n).filter(|&i| i != hub);
        let sum: f64 = others().map(|i| b[i] * b[i] / d[i]).sum();
        let mut m = Mat::new(n);
        m.add(hub, hub, sum + 2.0);
        others().for_each(|i| m.add(i, i, d[i]));
        others().for_each(|i| m.add(i, hub, b[i]));
        let z = selected_inverse(&m.sym(), &Options::default()).unwrap();
        // s = 2 is what remains of a sum of size 1e4.
        assert!((z.get(hub, hub).unwrap() - 0.5).abs() < 1e-10);
        for i in others() {
            let (off, own) = (-b[i] / d[i] / 2.0, 1.0 / d[i] + (b[i] / d[i]).powi(2) / 2.0);
            assert!((z.get(i, i).unwrap() - own).abs() < 1e-10 * own);
            assert!((z.get(i, hub).unwrap() - off).abs() < 1e-10 * own.sqrt());
        }
        tally(1);
    }
}

#[test]
fn ill_conditioned_spd() {
    let mut rng = Rng::new(21);
    let mut worst_cond = 0.0f64;
    let mut run = |name: &str, m: &Mat, rng: &mut Rng| {
        worst_cond = worst_cond.max(Oracle::new(m).cond);
        check_reliable(name, m, true, rng);
    };
    for k in (0..=12).step_by(2) {
        let e = 10f64.powi(-k);
        // One tiny eigenvalue with a smooth eigenvector: Neumann Laplacians.
        for (nx, ny) in [(60, 1), (9, 8)] {
            let mut m = Mat::new(nx * ny);
            for c in 0..nx * ny {
                m.add(c, c, e);
                for (inside, d) in [(c % nx + 1 < nx, c + 1), (c + nx < nx * ny, c + nx)] {
                    if inside {
                        m.add(c, c, 1.0);
                        m.add(d, d, 1.0);
                        m.add(d, c, -1.0);
                    }
                }
            }
            run("Neumann", &m, &mut rng);
        }
        // Dense with a geometric spectrum, and with one tiny eigenvalue.
        let n = 25;
        let ev: Vec<f64> = (0..n).map(|i| e.powf(i as f64 / (n - 1) as f64)).collect();
        run("geometric spectrum", &with_spectrum(&ev, &mut rng), &mut rng);
        let ev: Vec<f64> = (0..n).map(|i| if i == 7 { e } else { 1.0 }).collect();
        run("one small eigenvalue", &with_spectrum(&ev, &mut rng), &mut rng);
        // Sparse least squares with little regularization.
        let edges = random_edges(60, 60, &mut rng);
        run("gram", &gram(60, &edges, e, false, &mut rng), &mut rng);
    }
    for n in 2..=9 {
        let mut m = Mat::new(n);
        (0..n).for_each(|i| (0..=i).for_each(|j| m.add(i, j, 1.0 / (i + j + 1) as f64)));
        run("Hilbert", &m, &mut rng);
    }
    assert!(worst_cond > 1e12, "{worst_cond:.1e}");
    report();
}

#[test]
fn badly_scaled_spd() {
    // Units differing by up to 16 orders of magnitude; the tolerance is per entry.
    let mut rng = Rng::new(22);
    for decades in [2.0, 5.0, 8.0] {
        for n in [5, 30, 80] {
            for _ in 0..4 {
                let e = random_edges(n, n, &mut rng);
                let d: Vec<f64> = (0..n).map(|_| 10f64.powf(rng.range(-decades, decades))).collect();
                check_reliable("scaled gram", &gram(n, &e, 0.01, false, &mut rng).scale(&d), true, &mut rng);
                check_reliable("scaled dominant", &dominant(n, &e, true, &mut rng).scale(&d), false, &mut rng);
            }
        }
    }
    report();
}

#[test]
fn huge_and_tiny_units() {
    let mut rng = Rng::new(23);
    for n in [1, 2, 12, 50] {
        let e = random_edges(n, n, &mut rng);
        for indefinite in [false, true] {
            let m = dominant(n, &e, indefinite, &mut rng);
            for c in [1e-60, 1e-20, 1e20, 1e60] {
                check_reliable("extreme units", &m.scale(&vec![c; n]), !indefinite, &mut rng);
            }
        }
    }
}

#[test]
fn quasi_definite_kkt() {
    // [H B'; B -D] with H, D positive definite has an LDL' under every ordering. Pivots can
    // be as small as delta, which costs a factor 1/delta^2: 1e-12 at delta = 1e-2, but
    // beyond the promised 1e-8 from delta = 1e-4 on, where refusals are legitimate.
    let mut rng = Rng::new(24);
    let (mut ok, mut refused) = (0, 0);
    for delta in [1.0, 1e-2, 1e-4, 1e-6, 1e-8] {
        for (nx, nc) in [(6, 2), (20, 8), (50, 30)] {
            for _ in 0..6 {
                let e = random_edges(nx, nx / 2, &mut rng);
                let mut m = gram(nx, &e, 0.1, false, &mut rng);
                m.n += nc;
                for c in 0..nc {
                    (0..3).for_each(|_| m.add(nx + c, rng.below(nx), rng.range(-1.0, 1.0)));
                    m.add(nx + c, nx + c, -delta);
                }
                let r = check_honest("quasi-definite", &m, &mut rng);
                if delta >= 1e-2 {
                    ok += r.0;
                    refused += r.1;
                }
                if let Ok(f) = factor(&m, Method::Auto) {
                    assert_eq!((f.kind(), f.negative_pivots()), (FactorKind::Ldlt, nc));
                }
            }
        }
    }
    println!("quasi-definite, delta >= 1e-2: {ok} accepted, {refused} refused");
    assert!(refused == 0, "{refused} of {} mildly regularized systems refused", ok + refused);
    report();
}

#[test]
fn saddle_point_kkt() {
    // Zero (2,2) block, with and without its diagonal being stored: may be refused.
    let mut rng = Rng::new(25);
    let (mut ok, mut refused) = (0, 0);
    for (nx, nc) in [(2, 1), (6, 2), (12, 6), (40, 15)] {
        for _ in 0..40 {
            let e = random_edges(nx, nx / 2, &mut rng);
            let mut m = gram(nx, &e, 0.1, false, &mut rng);
            m.n += nc;
            for c in 0..nc {
                // Row c has its own variable, so the constraints are independent.
                m.add(nx + c, c, rng.sign());
                m.add(nx + c, rng.below(nx - nc) + nc, rng.range(-1.0, 1.0));
            }
            let r = check_honest("saddle point", &m, &mut rng);
            ok += r.0;
            refused += r.1;
        }
    }
    println!("saddle point: {ok} accepted, {refused} refused");
    assert!(ok > 0);
    report();
}

#[test]
fn shifted_laplacians() {
    // Indefinite, eigenvalues on both sides of the shift.
    let mut rng = Rng::new(26);
    let (mut ok, mut refused) = (0, 0);
    for (nx, ny) in [(70, 1), (10, 9)] {
        for k in 0..40 {
            let mut m = Mat::new(nx * ny);
            for c in 0..nx * ny {
                m.add(c, c, if ny > 1 { 4.0 } else { 2.0 } - 0.0987 * k as f64);
                if c % nx + 1 < nx {
                    m.add(c, c + 1, -1.0);
                }
                if c + nx < nx * ny {
                    m.add(c, c + nx, -1.0);
                }
            }
            let r = check_honest("shifted Laplacian", &m, &mut rng);
            ok += r.0;
            refused += r.1;
        }
    }
    println!("shifted Laplacians: {ok} accepted, {refused} refused");
    assert!(ok > 9 * refused);
    report();
}

/// Exact determinant (Bareiss).
fn determinant(n: usize, a: &[i128]) -> i128 {
    let mut a = a.to_vec();
    let (mut sign, mut prev) = (1, 1);
    for k in 0..n {
        let Some(p) = (k..n).find(|&i| a[i + k * n] != 0) else { return 0 };
        if p != k {
            (0..n).for_each(|j| a.swap(k + j * n, p + j * n));
            sign = -sign;
        }
        for i in k + 1..n {
            for j in k + 1..n {
                a[i + j * n] = (a[i + j * n] * a[k + k * n] - a[i + k * n] * a[k + j * n]) / prev;
            }
        }
        prev = a[k + k * n];
    }
    sign * prev
}

/// 3000 random matrices with n <= 14 of six kinds, six configurations each.
#[test]
fn random_small_matrices() {
    let mut rng = Rng::new(20261226);
    let mut honest = [(0, 0); 3];
    for case in 0..3000 {
        let n = 1 + rng.below(14);
        let extra = rng.below(2 * n);
        let e = random_edges(n, extra, &mut rng);
        match case % 6 {
            0 => check_reliable("gram", &gram(n, &e, 0.02, false, &mut rng), true, &mut rng),
            1 => check_reliable("dominant", &dominant(n, &e, true, &mut rng), false, &mut rng),
            2 => {
                let d: Vec<f64> = (0..n).map(|_| 10f64.powf(rng.range(-4.0, 4.0))).collect();
                check_reliable("scaled", &gram(n, &e, 0.02, false, &mut rng).scale(&d), true, &mut rng);
            }
            kind => {
                let mut m = Mat::new(n);
                for &(i, j) in &e {
                    m.add(i, j, if kind == 3 { rng.below(7) as f64 - 3.0 } else { rng.range(-2.0, 2.0) });
                }
                for i in 0..n {
                    match kind {
                        3 => m.add(i, i, rng.below(5) as f64 - 2.0),
                        4 => m.add(i, i, rng.range(-1.0, 1.0)),
                        // Pivots from tiny to ordinary, or absent.
                        _ if rng.chance(0.3) => {}
                        _ => m.add(i, i, rng.sign() * 10f64.powf(rng.range(-12.0, 0.0))),
                    }
                }
                let r = check_honest(["integer", "general", "tiny pivots"][kind - 3], &m, &mut rng);
                honest[kind - 3].0 += r.0;
                honest[kind - 3].1 += r.1;
            }
        }
    }
    println!("integer, general, tiny pivots (accepted, refused): {honest:?}");
    assert!(honest[1].0 > 9 * honest[1].1, "too many ordinary indefinite matrices refused");
    report();
}

#[test]
fn exactly_singular_matrices_are_refused() {
    let mut rng = Rng::new(27);
    let mut singular = 0;
    while singular < 400 {
        let n = 2 + rng.below(7);
        let mut m = Mat::new(n);
        let extra = rng.below(n);
        for (i, j) in random_edges(n, extra, &mut rng) {
            m.add(i, j, rng.below(5) as f64 - 2.0);
        }
        (0..n).for_each(|i| m.add(i, i, rng.below(5) as f64 - 2.0));
        let d: Vec<i128> = m.dense().iter().map(|&v| v as i128).collect();
        if determinant(n, &d) != 0 {
            continue;
        }
        singular += 1;
        for o in configurations(n, &mut rng) {
            let r = selected_inverse(&m.sym(), &o);
            let refused = matches!(r, Err(Error::SingularPivot(_) | Error::Unstable(_) | Error::NumericallySingular(_)));
            assert!(refused, "singular matrix accepted: {o:?}\n{:?}\n{:?}", m.t, r.map(|z| z.diag()));
        }
        tally(1);
    }
    report();
}

#[test]
fn singular_matrix_with_zero_diagonal_is_refused() {
    // [0 B'; B 0] with B = [1 1; 3 3]. A check of a_jj z_jj alone cannot see
    // this: the diagonals are zero, while other entries of the "inverse" exceed 1e15.
    let a = SymCsc::from_lower_triplets(4, &[(2, 0, 1.0), (3, 0, 3.0), (2, 1, 1.0), (3, 1, 3.0)]);
    let r = selected_inverse(&a, &Options::default());
    assert!(r.is_err(), "{:?}", r.unwrap().to_csc(false).values);
}

#[test]
fn error_from_a_tiny_pivot_is_noticed() {
    // Condition number 12; the pivots of columns 0 and 2 are tiny.
    let t = [(1, 0, 2.0), (3, 0, 2.0), (5, 0, -1.3), (2, 1, -0.7), (3, 2, -0.9), (4, 2, -1.6), (5, 3, -1.1), (0, 0, 9e-7), (2, 2, -9e-7)];
    let m = Mat { n: 6, t: t.to_vec() };
    let o = Options { ordering: Ordering::Natural, relax: Relax::none(), ..Default::default() };
    if let Ok(z) = selected_inverse(&m.sym(), &o) {
        let e = Oracle::new(&m).error(&z, &m.sym(), Judge::Documented);
        assert!(e <= 1.0, "{e:.1e} times the documented error; inv[0, 0] = {:e}", z.get(0, 0).unwrap());
    }
}

#[test]
fn random_medium_matrices() {
    let mut rng = Rng::new(28);
    for _ in 0..60 {
        let n = 40 + rng.below(80);
        let extra = rng.below(3 * n);
        let e = random_edges(n, extra, &mut rng);
        check_reliable("gram", &gram(n, &e, 0.02, false, &mut rng), true, &mut rng);
        check_honest("gram", &gram(n, &e, 0.02, true, &mut rng), &mut rng);
    }
    report();
}

#[test]
fn log_determinant_inertia_and_solve() {
    let mut rng = Rng::new(29);
    let mut done = 0;
    for case in 0..300 {
        let n = 1 + rng.below(40);
        let e = random_edges(n, n / 2, &mut rng);
        let m = match case % 3 {
            0 => gram(n, &e, 0.1, false, &mut rng),
            1 => dominant(n, &e, true, &mut rng),
            _ => gram(n, &e, 0.1, true, &mut rng),
        };
        let (a, want, dense) = (m.sym(), Oracle::new(&m), m.dense());
        let ev = eigenvalues(n, &dense);
        for method in [Method::Auto, Method::Ldlt] {
            let f = match factor(&m, method) {
                Ok(f) if f.backward_error(&a) < 1e-12 => f,
                _ if case % 3 == 2 => continue,
                r => panic!("{:?}", r.map(|f| f.backward_error(&a))),
            };
            assert_eq!(f.kind() == FactorKind::Cholesky, method == Method::Auto && case % 3 == 0 || method == Method::Auto && ev[0] > 0.0);
            assert!((f.log_abs_det() - want.log_abs_det).abs() < 1e-11 * want.cond.max(n as f64));
            let product: f64 = ev.iter().map(|e| e.abs().ln()).sum();
            assert!((f.log_abs_det() - product).abs() < 1e-11 * want.cond.max(n as f64));
            assert_eq!(f.negative_pivots(), ev.iter().filter(|e| **e < 0.0).count());
            let x: Vec<f64> = (0..n).map(|_| rng.range(-1.0, 1.0)).collect();
            let b: Vec<f64> = (0..n).map(|i| (0..n).map(|j| dense[i + j * n] * x[j]).sum()).collect();
            for (got, x) in f.solve(&b).iter().zip(&x) {
                assert!((got - x).abs() < 1e-11 * want.cond, "{got} {x}");
            }
            done += 1;
        }
        tally(1);
    }
    assert!(done > 500, "{done}");
    report();
}

/// Entries computed for both matrices, as (i, j, z1, z2); `p` maps indices of 1 to 2.
fn common(z1: &SelectedInverse, z2: &SelectedInverse, p: &[usize]) -> Vec<(usize, usize, f64, f64)> {
    let n = z1.n();
    let all = (0..n).flat_map(|j| (j..n).map(move |i| (i, j)));
    let v: Vec<_> = all.filter_map(|(i, j)| Some((i, j, z1.get(i, j)?, z2.get(p[i], p[j])?))).collect();
    assert!(v.len() >= n);
    v
}

#[test]
fn permutation_and_scaling_invariance() {
    let mut rng = Rng::new(30);
    for case in 0..80 {
        let n = 50 + rng.below(400);
        let e = random_edges(n, n / 2, &mut rng);
        let m = if case % 2 == 0 { gram(n, &e, 0.1, false, &mut rng) } else { dominant(n, &e, true, &mut rng) };
        let (a, o) = (m.sym(), Options::default());
        let z = selected_inverse(&a, &o).unwrap();
        let d = z.diag();
        let k: f64 = (0..n).map(|j| (a.values()[a.colptr()[j]] * d[j]).abs()).sum();
        let tol = |i: usize, j: usize| 16.0 * EPS * k * (d[i] * d[j]).abs().sqrt();
        let id: Vec<usize> = (0..n).collect();

        let p = rng.perm(n);
        let zp = selected_inverse(&m.relabel(&p).sym(), &o).unwrap();
        for (i, j, u, v) in common(&z, &zp, &p) {
            assert!((u - v).abs() <= tol(i, j), "inv(PAP') ({i},{j}): {u} {v}");
        }
        assert!((z.log_abs_det() - zp.log_abs_det()).abs() < 1e-12 * k);
        for c in [3.7e-9, 0.1, 1e12] {
            let zc = selected_inverse(&Mat { n, t: m.t.iter().map(|&(i, j, v)| (i, j, c * v)).collect() }.sym(), &o).unwrap();
            for (i, j, u, v) in common(&z, &zc, &id) {
                assert!((u - v * c).abs() <= tol(i, j), "inv(cA) ({i},{j}): {u} {}", v * c);
            }
            assert!((zc.log_abs_det() - z.log_abs_det() - n as f64 * c.ln()).abs() < 1e-12 * k * n as f64);
        }
        let s: Vec<f64> = (0..n).map(|_| 10f64.powf(rng.range(-5.0, 5.0))).collect();
        let zs = selected_inverse(&m.scale(&s).sym(), &o).unwrap();
        for (i, j, u, v) in common(&z, &zs, &id) {
            assert!((u - v * s[i] * s[j]).abs() <= tol(i, j), "inv(SAS) ({i},{j})");
        }
        if case % 2 == 1 {
            let zm = selected_inverse(&Mat { n, t: m.t.iter().map(|&(i, j, v)| (i, j, -v)).collect() }.sym(), &o).unwrap();
            for (i, j, u, v) in common(&z, &zm, &id) {
                assert!((u + v).abs() <= tol(i, j), "inv(-A)");
            }
        }
        tally(1);
    }
    report();
}

#[test]
fn block_identities() {
    let mut rng = Rng::new(31);
    for case in 0..60 {
        let (n1, n2) = (5 + rng.below(40), 5 + rng.below(40));
        let mut make = |n: usize| {
            let e = random_edges(n, n / 2, &mut rng);
            if case % 2 == 0 { gram(n, &e, 0.1, false, &mut rng) } else { dominant(n, &e, true, &mut rng) }
        };
        let (a, b) = (make(n1), make(n2));
        let n = n1 + n2;
        // Block diagonal: each block is inverted on its own.
        let mut m = a.clone();
        m.n = n;
        m.t.extend(b.t.iter().map(|&(i, j, v)| (n1 + i, n1 + j, v)));
        let z = selected_inverse(&m.sym(), &Options::default()).unwrap();
        let (oa, ob) = (Oracle::new(&a), Oracle::new(&b));
        let (ta, tb) = (oa.tolerance(Judge::Tight), ob.tolerance(Judge::Tight));
        for j in 0..n {
            for i in j..n {
                let Some(v) = z.get(i, j) else { continue };
                if i < n1 {
                    assert!((v - oa.at(i, j)).abs() <= ta(i, j));
                } else if j >= n1 {
                    assert!((v - ob.at(i - n1, j - n1)).abs() <= tb(i - n1, j - n1));
                } else {
                    assert_eq!(v, 0.0, "coupling between unconnected blocks");
                }
            }
        }
        assert!((z.log_abs_det() - oa.log_abs_det - ob.log_abs_det).abs() < 1e-11 * (oa.cond + ob.cond));

        // Coupled: inv(M)[2,2] = inv(B - C inv(A) C'), positive definite case only.
        if case % 2 == 0 {
            let mut c = vec![0.0; n2 * n1];
            for _ in 0..n {
                c[rng.below(n2) + n2 * rng.below(n1)] = 0.02 * rng.sign();
            }
            for q in 0..n2 * n1 {
                if c[q] != 0.0 {
                    m.add(n1 + q % n2, q / n2, c[q]);
                }
            }
            let mut s = b.dense();
            for i in 0..n2 {
                for j in 0..n2 {
                    for p in (0..n1).filter(|p| c[i + n2 * p] != 0.0) {
                        s[i + j * n2] -= (0..n1).map(|q| c[i + n2 * p] * oa.at(p, q) * c[j + n2 * q]).sum::<f64>();
                    }
                }
            }
            let schur = Oracle::new(&Mat::from_dense(n2, &s));
            // The complement has to be formed first, which costs cond(A) as well.
            let tol = 100.0 * EPS * oa.cond * schur.cond * schur.inv.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            let z = selected_inverse(&m.sym(), &Options::default()).unwrap();
            for j in 0..n2 {
                for i in j..n2 {
                    if let Some(v) = z.get(n1 + i, n1 + j) {
                        assert!((v - schur.at(i, j)).abs() <= tol, "Schur ({i},{j}): {v} {}", schur.at(i, j));
                    }
                }
            }
        }
        tally(1);
    }
    report();
}

#[test]
fn gradient_of_the_log_determinant() {
    // d log|det A| / d a_ij = z_ij (2 z_ij off the diagonal), what TMB and INLA rely on.
    let mut rng = Rng::new(32);
    for indefinite in [false, true] {
        let e = random_edges(60, 40, &mut rng);
        let m = dominant(60, &e, indefinite, &mut rng);
        let mut a = m.sym();
        let sym = Arc::new(Symbolic::analyze(&a, &Ordering::Amd, Relax::default()).unwrap());
        let z = selected_inverse(&a, &Options::default()).unwrap().at_pattern(&a).unwrap();
        for j in 0..60 {
            for q in a.colptr()[j]..a.colptr()[j + 1] {
                let old = a.values()[q];
                let h = 1e-5;
                let mut at = |v: f64| {
                    a.values_mut()[q] = v;
                    Factor::new(sym.clone(), &a, Method::Auto, 1).unwrap().log_abs_det()
                };
                let slope = (at(old + h) - at(old - h)) / (2.0 * h);
                a.values_mut()[q] = old;
                let want = if a.rowidx()[q] as usize == j { z[q] } else { 2.0 * z[q] };
                assert!((slope - want).abs() < 1e-6 * (1.0 + want.abs()), "{slope} {want}");
            }
        }
        tally(1);
    }
}

#[test]
fn large_dense_indefinite_blocks() {
    // One supernode, so this exercises the blocked factorization and inverse with 2x2 pivots.
    let mut rng = Rng::new(31);
    for (n, zero_diagonal, scaled) in [(49, true, false), (97, false, false), (200, true, false), (333, false, true), (400, true, true)] {
        let mut t = Vec::new();
        for j in 0..n {
            for i in j..n {
                let s = if scaled { 10f64.powi((i % 7) as i32 - 3) * 10f64.powi((j % 7) as i32 - 3) } else { 1.0 };
                // KKT-like: a zero block at the end when `zero_diagonal`.
                let v = if zero_diagonal && j >= 2 * n / 3 { 0.0 } else { rng.range(-1.0, 1.0) };
                t.push((i as u32, j as u32, v * s));
            }
        }
        let a = SymCsc::from_lower_triplets(n, &t);
        let o = Options { ordering: Ordering::Natural, method: Method::Ldlt, ..Default::default() };
        let z = selected_inverse(&a, &o).unwrap();
        assert_eq!(z.symbolic().num_supernodes(), 1);
        let (a, d) = (a.to_dense(), z.to_csc(false));
        let mut inv = vec![0.0; n * n];
        for j in 0..n {
            for q in d.colptr[j]..d.colptr[j + 1] {
                let i = d.rowidx[q] as usize;
                inv[i + j * n] = d.values[q];
                inv[j + i * n] = d.values[q];
            }
        }
        for j in 0..n {
            for i in 0..n {
                let (mut r, mut size) = (if i == j { -1.0 } else { 0.0 }, 1.0);
                for k in 0..n {
                    let v = a[i + k * n] * inv[k + j * n];
                    r += v;
                    size += f64::abs(v);
                }
                assert!(r.abs() < 1e-9 * size, "n = {n}: residual ({i}, {j}) {r:e} of {size:e}");
            }
        }
    }
}

/// Growth inside a supernode, which only the product of backward error and condition number
/// reveals: the result without pivoting has a relative error of 8e-4.
#[test]
fn growth_without_pivoting_is_an_error() {
    let a = SymCsc::from_lower_triplets(3, &[(0, 0, 9e-7), (1, 0, -4.0), (2, 0, 4.0), (1, 1, 4.0), (2, 1, -2.0), (2, 2, 7e-7)]);
    assert!(matches!(selected_inverse(&a, &Options::selinv2011()), Err(Error::Unstable(_))));
    let z = selected_inverse(&a, &Options::default()).unwrap();
    assert!((z.get(0, 0).unwrap() / 270270.1 - 1.0).abs() < 1e-5);
}

/// Rows connected to everything must not make an ordering quadratic.
#[test]
fn orderings_handle_dense_rows() {
    let n = 200_000u32;
    let mut t: Vec<_> = (0..n).map(|i| (i, i, if i < 3 { 2.0 * n as f64 } else { 8.0 })).collect();
    t.extend((0..3).flat_map(|j| (j + 1..n).map(move |i| (i, j, 1.0))));
    let a = SymCsc::from_lower_triplets(n as usize, &t);
    for ordering in [Ordering::Mmd, Ordering::NestedDissection, Ordering::Auto] {
        let t0 = std::time::Instant::now();
        let z = selected_inverse(&a, &Options { ordering: ordering.clone(), ..Default::default() }).unwrap();
        assert!(z.symbolic().nnz_l() < 5 * n as usize, "{ordering:?}");
        assert!(t0.elapsed().as_secs_f64() < 5.0, "{ordering:?} took {:?}", t0.elapsed()); // was minutes
    }
}
