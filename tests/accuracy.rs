use selinv::baseline::{dense_inverse, SimplicialLdl};
use selinv::*;
use std::sync::Arc;

fn problems() -> Vec<(String, SymCsc, bool)> {
    let mut v: Vec<(String, SymCsc, bool)> = vec![
        ("1x1".into(), SymCsc::from_lower_triplets(1, &[(0, 0, 4.0)]), true),
        ("diagonal".into(), gen::random(50, 0.0, 1.0, false, 3), true),
        ("tridiagonal".into(), gen::laplace2d(300, 1, 0.01), true),
        ("lap2d".into(), gen::laplace2d(23, 17, 0.05), true),
        ("lap3d".into(), gen::laplace3d(8, 9, 7, 0.05), true),
        ("spde".into(), gen::spde2d(20, 21, 0.3), true),
        ("fem3d".into(), gen::fem3d(5, 4, 5, 3, 1), true),
        ("dense".into(), gen::random(60, 200.0, 1.1, false, 5), true),
    ];
    for seed in 0..12 {
        let n = 20 + 37 * seed as usize;
        v.push((format!("rand{seed}"), gen::random(n, 1.0 + 0.4 * seed as f64, 1.2, false, seed), true));
        v.push((format!("indef{seed}"), gen::random(n, 1.0 + 0.4 * seed as f64, 1.2, true, 100 + seed), false));
    }
    // Indefinite, not diagonally dominant: a shifted Laplacian (Helmholtz-like).
    v.push(("helmholtz".into(), gen::laplace2d(21, 19, -1.234), false));
    v
}

fn check(name: &str, a: &SymCsc, opts: &Options, dense: &[f64], tol: f64) {
    let n = a.n();
    let z = selected_inverse(a, opts).unwrap_or_else(|e| panic!("{name}: {e}"));
    let scale = dense.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    for (j, d) in z.diag().iter().enumerate() {
        assert!((d - dense[j * (n + 1)]).abs() <= tol * scale, "{name}: diag {j} {d} vs {}", dense[j * (n + 1)]);
    }
    for upper in [false, true] {
        let c = z.to_csc(upper);
        assert_eq!(c.rowidx.len(), z.symbolic().nnz_stored(), "{name}: nnz");
        for j in 0..n {
            let r = &c.rowidx[c.colptr[j]..c.colptr[j + 1]];
            assert!(r.windows(2).all(|w| w[0] < w[1]), "{name}: unsorted output");
            for q in c.colptr[j]..c.colptr[j + 1] {
                let i = c.rowidx[q] as usize;
                assert!(if upper { i <= j } else { i >= j });
                assert!((c.values[q] - dense[i + j * n]).abs() <= tol * scale, "{name}: ({i},{j})");
            }
        }
    }
    assert!(z.at_pattern(a).is_some(), "{name}: pattern of A must be covered");
    assert!(z.identity_residual(a) < tol * 1e3, "{name}: residual {}", z.identity_residual(a));
}

#[test]
fn matches_dense_inverse_for_every_configuration() {
    for (name, a, spd) in problems() {
        let dense = dense_inverse(&a, spd).unwrap();
        // Pivoting is confined to supernodes, so element growth costs a few digits on
        // strongly indefinite matrices that are not diagonally dominant.
        let tol = if name == "helmholtz" { 1e-7 } else { 1e-10 };
        for ordering in [Ordering::Amd, Ordering::Natural] {
            for relax in [Relax::default(), Relax::none()] {
                for kernel in [Kernel::Auto, Kernel::Scalar, Kernel::Gather, Kernel::BlockInPlace, Kernel::LeftLooking] {
                    for method in [Method::Auto, Method::Ldlt] {
                        for threads in [1, 4] {
                            let o = Options { ordering: ordering.clone(), relax, method, kernel, threads };
                            check(&format!("{name} {o:?}"), &a, &o, &dense, tol);
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn baselines_agree() {
    for (name, a, spd) in problems() {
        let dense = dense_inverse(&a, spd).unwrap();
        let sym = Symbolic::analyze(&a, &Ordering::Amd, Relax::none()).unwrap();
        let ldl = SimplicialLdl::new(&sym, &a).unwrap();
        let (direct, done, _) = ldl.direct_diag(usize::MAX);
        assert_eq!(done, a.n());
        let scale = dense.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        for (j, (t, d)) in ldl.takahashi_diag().iter().zip(&direct).enumerate() {
            let want = dense[j * (a.n() + 1)];
            assert!((t - want).abs() < 1e-9 * scale && (d - want).abs() < 1e-9 * scale, "{name} {j}: {t} {d} {want}");
        }
    }
}

#[test]
fn exact_supernodes_store_exactly_nnz_l() {
    for (name, a, _) in problems() {
        for o in [Ordering::Amd, Ordering::Natural] {
            let s = Symbolic::analyze(&a, &o, Relax::none()).unwrap();
            assert_eq!(s.nnz_l(), s.nnz_stored(), "{name}");
        }
    }
}

#[test]
fn logdet_and_inertia() {
    // Eigenvalues of the 1D Laplacian: 2 - 2cos(k pi/(n+1)) + shift.
    let n = 40;
    let shift = -0.7;
    let a = gen::laplace2d(n, 1, shift);
    let ev: Vec<f64> = (1..=n).map(|k| 2.0 - 2.0 * (k as f64 * std::f64::consts::PI / (n + 1) as f64).cos() + shift).collect();
    let want: f64 = ev.iter().map(|e| e.abs().ln()).sum();
    let neg = ev.iter().filter(|e| **e < 0.0).count();
    let sym = Arc::new(Symbolic::analyze(&a, &Ordering::Amd, Relax::default()).unwrap());
    let f = Factor::new(sym.clone(), &a, Method::Auto, 1).unwrap();
    assert_eq!(f.kind(), FactorKind::Ldlt);
    assert!((f.log_abs_det() - want).abs() < 1e-9);
    assert_eq!(f.negative_pivots(), neg);

    let b = gen::laplace2d(n, 1, 0.5);
    let f = Factor::new(sym, &b, Method::Auto, 1).unwrap(); // reuse the analysis
    assert_eq!(f.kind(), FactorKind::Cholesky);
    let want: f64 = ev.iter().map(|e| (e - shift + 0.5).ln()).sum();
    assert!((f.log_abs_det() - want).abs() < 1e-9);
}

#[test]
fn errors() {
    let o = Options::default();
    let singular = SymCsc::from_lower_triplets(3, &[(0, 0, 1.0), (1, 1, 1.0)]);
    assert!(matches!(selected_inverse(&singular, &o), Err(Error::SingularPivot(2))));
    let indef = gen::laplace2d(5, 5, -3.0);
    assert!(matches!(
        selected_inverse(&indef, &Options { method: Method::Cholesky, ..o.clone() }),
        Err(Error::NotPositiveDefinite(_))
    ));
    let bad = |r: Result<SymCsc, Error>| assert!(matches!(r, Err(Error::InvalidInput(_))));
    bad(SymCsc::from_csc(2, &[0, 1], &[0], &[1.0], Triangle::Lower));
    bad(SymCsc::from_csc(2, &[0, 1, 2], &[0, 5], &[1.0, 1.0], Triangle::Lower));
    bad(SymCsc::from_csc(1, &[0, 1], &[0], &[f64::NAN], Triangle::Lower));
    bad(SymCsc::from_csc(2, &[0, 2, 3], &[0, 1, 1], &[1.0, 0.5, 1.0], Triangle::Full));
    bad(SymCsc::from_csc(2, &[0, 1, 3], &[0, 0, 1], &[1.0, 0.5, 1.0], Triangle::Lower));
    let a = gen::laplace2d(3, 3, 1.0);
    let p = Ordering::Given(vec![0; 9]);
    assert!(matches!(Symbolic::analyze(&a, &p, Relax::default()), Err(Error::InvalidInput(_))));
}

#[test]
fn input_forms_are_equivalent() {
    let l = SymCsc::from_csc(3, &[0, 2, 4, 5], &[1, 0, 1, 2, 2], &[-1.0, 4.0, 4.0, -1.0, 4.0], Triangle::Lower).unwrap();
    let u = SymCsc::from_csc(3, &[0, 1, 3, 5], &[0, 0, 1, 1, 2], &[4.0, -1.0, 4.0, -1.0, 4.0], Triangle::Upper).unwrap();
    let f = SymCsc::from_csc(3, &[0, 2, 5, 7], &[0, 1, 0, 1, 2, 1, 2], &[4.0, -1.0, -1.0, 4.0, -1.0, -1.0, 4.0], Triangle::Full).unwrap();
    assert_eq!(l, u);
    assert_eq!(l, f);
}

#[test]
fn empty_matrix() {
    let a = SymCsc::from_lower_triplets(0, &[]);
    assert!(selected_inverse(&a, &Options::default()).unwrap().diag().is_empty());
}

#[test]
fn unreliable_results_are_errors() {
    // Nonsingular (cond 4e6) but indefinite with near-zero pivots, and a singular
    // graph Laplacian that Cholesky lets through because of rounding.
    let near = gen::laplace2d(20, 20, -4.0 + 1e-6);
    let mut singular = gen::laplace2d(30, 30, 0.0);
    let mut deg = vec![0.0; 900];
    for j in 0..900 {
        for q in singular.colptr()[j]..singular.colptr()[j + 1] {
            let i = singular.rowidx()[q] as usize;
            if i != j {
                deg[i] += 1.0;
                deg[j] += 1.0;
            }
        }
    }
    let cp = singular.colptr().to_vec();
    for j in 0..900 {
        singular.values_mut()[cp[j]] = deg[j];
    }
    // Tiny pivots whose damage diag(A Z) cannot see, and an exactly singular 2x2.
    let star = |e: f64| {
        let mut t: Vec<_> = (0..16).map(|i| (i, i, if i == 15 { e } else { 1.0 })).collect();
        t.extend((0..16).map(|i| (16, i, 1.0)));
        t.push((16, 16, 3.0));
        SymCsc::from_lower_triplets(17, &t)
    };
    let w = 0.47226381263037387;
    let two = SymCsc::from_lower_triplets(2, &[(0, 0, w), (1, 0, -w), (1, 1, w)]);
    // Condition number 9, good backward error, yet the inversion loses 11 digits.
    let v = [
        1e-6, 0., 1e-7, 2., 0., 1., 0., 0., 0., 1e-7, 0., 0., 0., 0., 3., 0., 2., 0., 0., 1., 1e-6, -1., 2., -1., 0., 0., 0., 3.,
        0., 1., 0., 2., 0., 0., 0., 1e-6, 0., 0., 0., -1., 2., -1., 0., 0., 3e-7,
    ];
    // (Without the zeros: storing them would give one dense, fully pivoted supernode.)
    let packed = (0..9u32).flat_map(|j| (0..=j).map(move |i| (j, i)));
    let t: Vec<_> = packed.zip(v).map(|((j, i), x)| (j, i, x)).filter(|e| e.2 != 0.0).collect();
    let growth = SymCsc::from_lower_triplets(9, &t);
    for a in [near, singular, growth, star(1e-20), star(1e-16), two] {
        for method in [Method::Auto, Method::Ldlt] {
            let r = selected_inverse(&a, &Options { method, ..Default::default() });
            assert!(matches!(r, Err(Error::Unstable(_) | Error::NumericallySingular(_) | Error::SingularPivot(_))), "{method:?}");
        }
    }
}

#[test]
fn solve_works_for_both_factorizations() {
    for (name, a, spd) in problems() {
        for method in [Method::Auto, Method::Ldlt] {
            let sym = Arc::new(Symbolic::analyze(&a, &Ordering::Amd, Relax::default()).unwrap());
            let f = Factor::new(sym, &a, method, 1).unwrap();
            let e = f.backward_error(&a);
            assert!(e < if spd { 1e-13 } else { 1e-10 }, "{name} {method:?}: {e}");
        }
    }
}

#[test]
fn asymmetric_input_is_rejected_despite_a_huge_entry() {
    let r = SymCsc::from_csc(3, &[0, 1, 3, 5], &[0, 1, 2, 1, 2], &[1e12, 1.0, 0.9, -0.9, 1.0], Triangle::Full);
    assert!(matches!(r, Err(Error::InvalidInput(_))));
}

#[test]
fn parallel_is_reproducible_and_agrees_with_sequential() {
    let mut star: Vec<_> = (0..200_000u32).map(|i| (i, i, 5.0)).collect();
    star.extend((0..199_999u32).map(|i| (199_999, i, 0.001)));
    let cases = [
        gen::laplace2d(200, 200, 0.01),
        gen::laplace3d(20, 20, 20, 0.01),
        gen::tree(200_000, 3),
        SymCsc::from_lower_triplets(200_000, &star),
        gen::random(300_000, 0.0, 1.0, false, 1), // forest of single nodes
    ];
    for a in &cases {
        let run = |threads| selected_inverse(a, &Options { threads, ..Default::default() }).unwrap().to_csc(false);
        let want = run(1);
        for threads in [2, 7, usize::MAX] {
            // Large operations are split differently for different thread counts, which
            // changes the last digits; for a given count nothing may depend on timing.
            let got = run(threads);
            assert!(got == run(threads), "{threads} threads: not reproducible");
            assert_eq!((&got.colptr, &got.rowidx), (&want.colptr, &want.rowidx));
            let top = want.values.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            for (x, y) in got.values.iter().zip(&want.values) {
                assert!((x - y).abs() <= 1e-12 * top, "{threads} threads: {x} {y}");
            }
        }
    }
}

#[test]
fn oversized_factor_is_an_error() {
    let a = gen::tree(6_000_000, 1);
    let relax = Relax { enabled: true, cols: [usize::MAX; 3], zeros: [1.0; 3] };
    let r = selected_inverse(&a, &Options { relax, ordering: Ordering::Natural, ..Default::default() });
    assert!(matches!(r, Err(Error::TooLarge(_))));
}

#[test]
fn original_selinv_configuration_matches_dense_inverse() {
    let mut refused = 0;
    for (name, a, spd) in problems() {
        let dense = dense_inverse(&a, spd).unwrap();
        for ordering in [Ordering::Mmd, Ordering::Natural] {
            for relax in [Relax::none(), Relax::default()] {
                for kernel in [Kernel::BlockInPlace, Kernel::Auto] {
                    for threads in [1, 4] {
                        let o = Options { ordering: ordering.clone(), relax, kernel, threads, ..Options::selinv2011() };
                        // Without any pivoting a strongly indefinite matrix may be refused.
                        if name == "helmholtz" && selected_inverse(&a, &o).is_err() {
                            refused += 1;
                            continue;
                        }
                        check(&format!("{name} {o:?}"), &a, &o, &dense, if name == "helmholtz" { 1e-7 } else { 1e-10 });
                    }
                }
            }
        }
    }
    println!("helmholtz: refused {refused} of 16 configurations");
    // Larger problems, where supernodes are wide and the work is split between threads.
    for a in [gen::laplace3d(22, 22, 22, 0.05), gen::fem3d(9, 9, 9, 3, 1), gen::spde2d(70, 70, 0.2)] {
        let want = selected_inverse(&a, &Options::default()).unwrap();
        let sym = Arc::new(Symbolic::analyze(&a, &Ordering::Mmd, Relax::none()).unwrap());
        for threads in [1, 6] {
            let f = Factor::new(sym.clone(), &a, Method::LdlNoPivot, threads).unwrap();
            assert_eq!((f.kind(), f.negative_pivots()), (FactorKind::Ldlt, 0));
            assert!((f.log_abs_det() - want.log_abs_det()).abs() < 1e-9 * want.log_abs_det().abs());
            assert!(f.backward_error(&a) < 1e-13);
            for kernel in [Kernel::BlockInPlace, Kernel::Auto, Kernel::LeftLooking] {
                let z = f.clone().selected_inverse(kernel, threads).unwrap();
                for (x, y) in z.diag().iter().zip(want.diag()) {
                    assert!((x - y).abs() < 1e-11 * y, "{x} {y}");
                }
            }
        }
    }
}
