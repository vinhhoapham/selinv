//! Every option combination, reuse of an analysis, invalid input, requested entries, and
//! agreement between the ways of reading a result.
mod common;
use common::*;
use selinv::*;
use std::sync::Arc;

fn grid(nx: usize, ny: usize) -> Edges {
    let n = nx * ny;
    (0..n).flat_map(|c| [(c % nx + 1 < nx, c + 1), (c + nx < n, c + nx)].into_iter().filter(|e| e.0).map(move |e| (c, e.1))).collect()
}

const KERNELS: [Kernel; 4] = [Kernel::Auto, Kernel::Scalar, Kernel::Gather, Kernel::BlockInPlace];

#[test]
fn all_option_combinations() {
    let mut rng = Rng::new(40);
    // Irregular pattern with a dense corner: narrow and wide supernodes, long and short runs.
    let mut e = grid(9, 8);
    e.extend((0..20).flat_map(|i| (0..i).map(move |j| (52 + i, 52 + j))));
    e.extend((0..30).map(|_| (rng.below(72), rng.below(72))).filter(|e| e.0 != e.1));
    let wide = Relax { enabled: true, cols: [usize::MAX; 3], zeros: [1.0; 3] };
    for indefinite in [false, true] {
        let m = dominant(72, &e, indefinite, &mut rng);
        let (a, want) = (m.sym(), Oracle::new(&m));
        for ordering in [Ordering::Amd, Ordering::Natural, given(&mut rng, 72)] {
            for relax in [Relax::default(), Relax::none(), eager_relax(), wide] {
                for method in [Method::Auto, Method::Cholesky, Method::Ldlt] {
                    for kernel in KERNELS {
                        for threads in [1, 2, 4] {
                            let o = Options { ordering: ordering.clone(), relax, method, kernel, threads };
                            let r = selected_inverse(&a, &o);
                            if indefinite && method == Method::Cholesky {
                                assert!(matches!(r, Err(Error::NotPositiveDefinite(j)) if j < 72), "{o:?}");
                                continue;
                            }
                            let z = r.unwrap_or_else(|e| panic!("{o:?}: {e}"));
                            let e = want.error(&z, &a, Judge::Tight);
                            assert!(e <= 1.0, "{o:?}: {e} times the tolerance");
                            check_pattern(&z, &m, relax.enabled);
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn thread_counts_do_not_change_the_result() {
    let mut rng = Rng::new(41);
    let e = grid(60, 50);
    for indefinite in [false, true] {
        let a = dominant(3000, &e, indefinite, &mut rng).sym();
        for method in [Method::Auto, Method::Ldlt] {
            for kernel in KERNELS {
                let run = |threads| selected_inverse(&a, &Options { threads, method, kernel, ..Default::default() }).unwrap();
                let want = run(1);
                for threads in [0, 2, 3, 4, 64] {
                    let z = run(threads);
                    assert!(z.to_csc(false) == want.to_csc(false), "{threads} threads, {method:?} {kernel:?}");
                    assert_eq!(z.log_abs_det(), want.log_abs_det());
                }
            }
        }
    }
}

#[test]
fn concurrent_callers() {
    let mut rng = Rng::new(42);
    let a = dominant(900, &grid(30, 30), false, &mut rng).sym();
    let want = selected_inverse(&a, &Options::default()).unwrap().to_csc(false);
    std::thread::scope(|s| {
        for t in 0..4 {
            let (a, want) = (&a, &want);
            s.spawn(move || {
                for _ in 0..10 {
                    let o = Options { threads: 1 + t % 2, ..Default::default() };
                    assert!(selected_inverse(a, &o).unwrap().to_csc(false) == *want);
                }
            });
        }
    });
}

#[test]
fn analysis_is_reused_for_changed_values() {
    let mut rng = Rng::new(43);
    let e = grid(8, 7);
    let first = dominant(56, &e, false, &mut rng);
    let mut a = first.sym();
    let sym = Arc::new(Symbolic::analyze(&a, &Ordering::Amd, Relax::default()).unwrap());
    for k in 0..20 {
        // Alternate between definite and indefinite values, so nothing may be remembered.
        let m = dominant(56, &e, k % 2 == 1, &mut rng);
        a.values_mut().copy_from_slice(m.sym().values());
        assert_eq!(a, m.sym());
        let f = Factor::new(sym.clone(), &a, Method::Auto, 1).unwrap();
        assert_eq!(f.kind(), if k % 2 == 1 { FactorKind::Ldlt } else { FactorKind::Cholesky });
        assert!(Arc::ptr_eq(f.symbolic(), &sym));
        assert!(f.backward_error(&a) < 1e-14);
        let z = f.selected_inverse(Kernel::Auto, 1).unwrap();
        assert!(Oracle::new(&m).error(&z, &a, Judge::Tight) <= 1.0);
        assert!(z.identity_residual(&a) < 1e-12);
        assert!(z.condition_bound(&a) >= 1.0 && z.condition_bound(&a) < 100.0);
        assert!(z.to_csc(false) == selected_inverse(&a, &Options::default()).unwrap().to_csc(false));
    }
    // Zeros that appear in the values do not change the pattern.
    let cp = a.colptr().to_vec();
    for j in 0..56 {
        a.values_mut()[cp[j]] = 2.0 + j as f64;
        a.values_mut()[cp[j] + 1..cp[j + 1]].fill(0.0);
    }
    let z = Factor::new(sym.clone(), &a, Method::Auto, 1).unwrap().selected_inverse(Kernel::Auto, 1).unwrap();
    for j in 0..56 {
        assert!((z.get(j, j).unwrap() * (2.0 + j as f64) - 1.0).abs() < 1e-14);
    }

    let invalid = |a: &SymCsc| assert!(matches!(Factor::new(sym.clone(), a, Method::Auto, 1), Err(Error::InvalidInput(_))));
    invalid(&dominant(56, &e[1..], false, &mut rng).sym());
    invalid(&dominant(57, &e, false, &mut rng).sym());
    for v in [f64::NAN, f64::INFINITY] {
        let mut b = a.clone();
        b.values_mut()[5] = v;
        invalid(&b);
        assert!(matches!(selected_inverse(&b, &Options::default()), Err(Error::InvalidInput(_))));
    }
}

#[test]
fn invalid_matrices() {
    use Triangle::*;
    let bad = |n, p: &[usize], i: &[u32], x: &[f64], t| {
        let r = SymCsc::from_csc(n, p, i, x, t);
        assert!(matches!(r, Err(Error::InvalidInput(_))), "{p:?} {i:?} {x:?} {t:?}");
    };
    for t in [Lower, Upper, Full] {
        bad(2, &[], &[], &[], t);
        bad(2, &[0, 1, 2, 2], &[0, 1], &[1.0; 2], t);
        bad(2, &[1, 1, 2], &[0, 1], &[1.0; 2], t); // does not start at 0
        bad(2, &[0, 1, 1], &[0, 1], &[1.0; 2], t); // does not end at nnz
        bad(2, &[0, 3, 2], &[0, 1], &[1.0; 2], t); // decreasing
        bad(2, &[0, 1, 2], &[0, 1], &[1.0; 3], t);
        bad(2, &[0, 1, 2], &[0, 2], &[1.0; 2], t); // row out of range
        bad(2, &[0, 1, 2], &[0, u32::MAX], &[1.0; 2], t);
        for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            bad(2, &[0, 1, 2], &[0, 1], &[1.0, v], t);
        }
        bad(i32::MAX as usize, &[0], &[], &[], t);
    }
    bad(2, &[0, 2, 3], &[0, 1, 1], &[1.0, 0.5, 1.0], Upper);
    bad(2, &[0, 1, 3], &[0, 0, 1], &[1.0, 0.5, 1.0], Lower);
    bad(2, &[0, 2, 4], &[0, 1, 0, 1], &[1.0, 0.5, 0.6, 1.0], Full);
    bad(2, &[0, 2, 4], &[0, 1, 0, 1], &[1.0, 0.5, -0.5, 1.0], Full);
    // Rounding-level asymmetry is fine, and so is a zero stored on one side only.
    assert!(SymCsc::from_csc(2, &[0, 2, 4], &[0, 1, 0, 1], &[1.0, 0.5, 0.5 + 1e-15, 1.0], Full).is_ok());
    assert!(SymCsc::from_csc(2, &[0, 2, 3], &[0, 1, 1], &[1.0, 0.0, 1.0], Full).is_ok());
}

#[test]
#[should_panic(expected = "outside lower triangle")]
fn upper_triplets_panic() {
    SymCsc::from_lower_triplets(3, &[(0, 1, 1.0)]);
}

#[test]
fn invalid_orderings() {
    let a = dominant(4, &[(0, 1), (2, 3)], false, &mut Rng::new(44)).sym();
    for p in [vec![], vec![0, 1, 2], vec![0, 1, 2, 3, 4], vec![0, 1, 2, 2], vec![0, 1, 2, 4], vec![0, 1, 2, u32::MAX]] {
        let r = selected_inverse(&a, &Options { ordering: Ordering::Given(p.clone()), ..Default::default() });
        assert!(matches!(r, Err(Error::InvalidInput(_))), "{p:?}");
    }
}

#[test]
fn input_forms_agree() {
    // Shuffled rows, duplicates and missing diagonals, given as either triangle or both.
    let mut rng = Rng::new(45);
    for _ in 0..200 {
        let n = 1 + rng.below(12);
        let mut m = Mat::new(n);
        for _ in 0..rng.below(4 * n) {
            // Small integers, so sums do not depend on their order.
            m.add(rng.below(n), rng.below(n), rng.below(9) as f64 - 4.0);
        }
        let want = m.sym();
        for tri in [Triangle::Lower, Triangle::Upper, Triangle::Full] {
            let mut cols: Vec<Vec<(u32, f64)>> = vec![Vec::new(); n];
            for &(i, j, v) in &m.t {
                if tri != Triangle::Upper {
                    cols[j].push((i as u32, v));
                }
                if tri == Triangle::Upper || (tri == Triangle::Full && i != j) {
                    cols[i].push((j as u32, v));
                }
            }
            let (mut p, mut idx, mut x) = (vec![0], Vec::new(), Vec::new());
            for c in &cols {
                for k in rng.perm(c.len()) {
                    idx.push(c[k].0);
                    x.push(c[k].1);
                }
                p.push(idx.len());
            }
            let a = SymCsc::from_csc(n, &p, &idx, &x, tri).unwrap();
            assert_eq!(a, want, "{tri:?}");
            assert_eq!(a.to_dense(), m.dense());
            assert!((0..n).all(|j| a.rowidx()[a.colptr()[j]] == j as u32), "diagonal comes first");
        }
    }
}

#[test]
fn accessors_agree() {
    let mut rng = Rng::new(46);
    for n in [1, 2, 17, 90] {
        let e: Edges = (0..2 * n).map(|_| (rng.below(n), rng.below(n))).filter(|e| e.0 != e.1).collect();
        let m = dominant(n, &e, false, &mut rng);
        let a = m.sym();
        for relax in [Relax::none(), Relax::default(), eager_relax()] {
            let z = selected_inverse(&a, &Options { relax, ..Default::default() }).unwrap();
            assert_eq!((z.n(), z.diag().len()), (n, n));
            let (l, u) = (z.to_csc(false), z.to_csc(true));
            for c in [&l, &u] {
                assert_eq!((c.nrow, c.ncol, c.colptr.len(), c.colptr[0], c.colptr[n]), (n, n, n + 1, 0, c.values.len()));
                assert_eq!(c.rowidx.len(), c.values.len());
            }
            // Upper is the transpose of lower, bit for bit.
            let entries = |c: &Csc, flip: bool| {
                let mut v: Vec<(usize, usize, u64)> = (0..n)
                    .flat_map(|j| (c.colptr[j]..c.colptr[j + 1]).map(move |q| (j, q)))
                    .map(|(j, q)| (c.rowidx[q] as usize, j, c.values[q].to_bits()))
                    .map(|(i, j, v)| if flip { (j, i, v) } else { (i, j, v) })
                    .collect();
                v.sort_unstable();
                v
            };
            assert_eq!(entries(&l, false), entries(&u, true));
            // at_pattern: same order as a.values(), also for a smaller pattern.
            for b in [a.clone(), dominant(n, &e[..e.len() / 2], false, &mut rng).sym()] {
                let v = z.at_pattern(&b).unwrap();
                assert_eq!(v.len(), b.nnz_lower());
                for j in 0..n {
                    for q in b.colptr()[j]..b.colptr()[j + 1] {
                        assert_eq!(Some(v[q]), z.get(b.rowidx()[q] as usize, j));
                    }
                }
            }
            assert_eq!(z.at_pattern(&dominant(n + 1, &[], false, &mut rng).sym()), None);
            let missing = (0..n * n).map(|q| (q % n, q / n)).find(|&(i, j)| z.get(i, j).is_none());
            if let Some((i, j)) = missing {
                assert_eq!(z.at_pattern(&dominant(n, &[(i, j)], false, &mut rng).sym()), None);
            }
        }
    }
}

#[test]
fn symbolic_accounting() {
    let mut rng = Rng::new(47);
    let a = dominant(56, &grid(8, 7), false, &mut rng).sym();
    for ordering in [Ordering::Amd, Ordering::Natural, given(&mut rng, 56)] {
        let exact = Symbolic::analyze(&a, &ordering, Relax::none()).unwrap();
        let relaxed = Symbolic::analyze(&a, &ordering, eager_relax()).unwrap();
        for s in [&exact, &relaxed] {
            let mut p = s.perm().to_vec();
            p.sort_unstable();
            assert_eq!(p, (0..56).collect::<Vec<u32>>());
            assert_eq!((s.n(), s.nnz_l()), (56, exact.nnz_stored()));
        }
        assert!(relaxed.num_supernodes() <= exact.num_supernodes());
        assert!(relaxed.nnz_stored() >= exact.nnz_stored());
        assert!(relaxed.factor_flops() >= exact.factor_flops() && exact.factor_flops() > 0.0);
    }
}

#[test]
fn requested_entries() {
    let mut rng = Rng::new(48);
    let star: Edges = (1..60).map(|i| (0, i)).collect();
    let chain: Edges = (1..60).map(|i| (i - 1, i)).collect();
    let random: Edges = (0..80).map(|_| (rng.below(60), rng.below(60))).filter(|e| e.0 != e.1).collect();
    for e in [grid(10, 6), star, chain, random, vec![]] {
        for indefinite in [false, true] {
            let m = dominant(60, &e, indefinite, &mut rng);
            let (a, want) = (m.sym(), Oracle::new(&m));
            let tol = want.tolerance(Judge::Tight);
            for k in [0, 1, 7, 200] {
                let mut at: Vec<(u32, u32)> = (0..k).map(|_| (rng.below(60) as u32, rng.below(60) as u32)).collect();
                at.extend_from_within(..k / 2); // repeats
                at.extend(at.clone().iter().map(|&(i, j)| (j, i))); // transposes
                for (c, o) in configurations(60, &mut rng).into_iter().enumerate() {
                    let force = [None, Some(Strategy::Augment), Some(Strategy::Solve(0))][c % 3];
                    let (v, z, used) = selected_entries(&a, &at, &o, force).unwrap();
                    assert_eq!(v.len(), at.len());
                    let mut outside = false;
                    for (v, &(i, j)) in v.iter().zip(&at) {
                        let (i, j) = (i as usize, j as usize);
                        assert!((v - want.at(i, j)).abs() <= tol(i, j), "{used:?} {o:?} ({i},{j}): {v} {}", want.at(i, j));
                        match z.get(i, j) {
                            Some(q) => assert_eq!(*v, q),
                            None => outside = true,
                        }
                    }
                    match used {
                        Strategy::Solve(columns) => assert!(outside && columns > 0 && columns <= 60),
                        _ => assert!(!outside),
                    }
                    assert!(want.error(&z, &a, Judge::Tight) <= 1.0);
                }
            }
        }
    }
}

/// Entries that come from solves must be as trustworthy as the others.
#[test]
fn requested_entries_of_general_indefinite_matrices() {
    let mut rng = Rng::new(49);
    let (mut ok, mut refused) = (0, 0);
    for case in 0..600 {
        let n = 3 + rng.below(12);
        let mut m = Mat::new(n);
        for i in 1..n {
            m.add(i, rng.below(i), rng.range(-2.0, 2.0));
        }
        for i in 0..n {
            m.add(i, i, if case % 2 == 0 { rng.range(-1.0, 1.0) } else { rng.sign() * 10f64.powf(rng.range(-9.0, 0.0)) });
        }
        let Some(want) = oracle(&m) else { continue };
        let tol = want.tolerance(Judge::Documented);
        let at: Vec<(u32, u32)> = (0..n * n).map(|q| ((q % n) as u32, (q / n) as u32)).collect();
        for force in [None, Some(Strategy::Augment), Some(Strategy::Solve(0))] {
            match selected_entries(&m.sym(), &at, &Options::default(), force) {
                Ok((v, _, used)) => {
                    ok += 1;
                    for (v, &(i, j)) in v.iter().zip(&at) {
                        let w = want.at(i as usize, j as usize);
                        assert!((v - w).abs() <= tol(i as usize, j as usize), "{used:?} ({i},{j}): {v} {w}, cond {:.1e}\n{:?}", want.cond, m.t);
                    }
                }
                Err(Error::Unstable(_) | Error::SingularPivot(_) | Error::NumericallySingular(_)) => refused += 1,
                Err(e) => panic!("{e}"),
            }
        }
    }
    println!("{ok} accepted, {refused} refused");
    assert!(ok > refused);
}

#[test]
fn requested_positions_are_validated() {
    let a = dominant(5, &[(0, 1)], false, &mut Rng::new(50)).sym();
    let o = Options::default();
    for (at, which) in [(vec![(5, 0)], 1), (vec![(0, 0), (0, 5)], 2), (vec![(0, 0), (1, 1), (u32::MAX, 0)], 3)] {
        let r = selected_entries(&a, &at, &o, None);
        assert!(matches!(&r, Err(Error::InvalidInput(m)) if m.contains(&format!("position {which}"))));
    }
    // Errors of the factorization come through every route.
    let singular = SymCsc::from_lower_triplets(3, &[(0, 0, 1.0), (1, 1, 1.0)]);
    for force in [None, Some(Strategy::Augment), Some(Strategy::Solve(0))] {
        assert!(selected_entries(&singular, &[(0, 1)], &o, force).is_err());
    }
    let empty = SymCsc::from_lower_triplets(0, &[]);
    assert!(selected_entries(&empty, &[], &o, None).unwrap().0.is_empty());
    assert!(selected_entries(&empty, &[(0, 0)], &o, None).is_err());
}

#[test]
fn error_messages() {
    let a = SymCsc::from_lower_triplets(3, &[(0, 0, 1.0), (1, 1, -1.0), (2, 2, 1.0)]);
    let e = selected_inverse(&a, &Options { method: Method::Cholesky, ..Default::default() }).unwrap_err();
    assert_eq!(e, Error::NotPositiveDefinite(1));
    assert!(e.to_string().contains("column 2"), "1-based for people: {e}");
    let all = [
        Error::InvalidInput("x".into()),
        Error::SingularPivot(0),
        Error::TooLarge(1),
        Error::Unstable(1.0),
        Error::Interrupted,
        Error::NumericallySingular(1e20),
    ];
    assert!(all.iter().all(|e| !e.to_string().is_empty()));
}
