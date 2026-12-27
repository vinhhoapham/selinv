use selinv::baseline::dense_inverse;
use selinv::*;

#[test]
fn requested_entries_match_the_dense_inverse() {
    let cases = [
        (gen::laplace2d(17, 15, 0.05), true),
        (gen::laplace3d(6, 5, 7, 0.05), true),
        (gen::tree(200, 1), true),
        (gen::random(150, 3.0, 1.2, false, 3), true),
        (gen::random(150, 3.0, 1.2, true, 4), false),
        (gen::random(40, 0.0, 1.0, false, 5), true), // diagonal: all other entries are exactly 0
    ];
    let mut rng = gen::Rng::new(9);
    for (a, spd) in &cases {
        let n = a.n();
        let d = dense_inverse(a, *spd).unwrap();
        let top = d.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        let mut requests: Vec<Vec<(u32, u32)>> = vec![
            vec![],
            (0..n as u32).map(|i| (i, i)).collect(),
            (0..n as u32).map(|i| (i, 3)).collect(),           // a column
            (0..n as u32).map(|i| (3, i)).collect(),           // a row
            vec![(0, n as u32 - 1), (n as u32 - 1, 0), (0, n as u32 - 1)], // both triangles, repeated
            (0..n as u32).flat_map(|i| (0..n as u32).map(move |j| (i, j))).collect(), // everything
        ];
        for k in [1, 10, 300] {
            requests.push((0..k).map(|_| (rng.below(n) as u32, rng.below(n) as u32)).collect());
        }
        for at in &requests {
            for ordering in [Ordering::Amd, Ordering::Natural] {
                for strategy in [None, Some(Strategy::Augment), Some(Strategy::Solve(0))] {
                    for threads in [1, 4] {
                        let o = Options { ordering: ordering.clone(), threads, ..Default::default() };
                        let (v, _, used) = selected_entries(a, at, &o, strategy).unwrap();
                        assert_eq!(v.len(), at.len());
                        for (v, &(i, j)) in v.iter().zip(at) {
                            assert!((v - d[i as usize + n * j as usize]).abs() <= 1e-10 * top, "{used:?} ({i},{j})");
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn positions_are_checked_first() {
    let singular = SymCsc::from_lower_triplets(3, &[(0, 0, 1.0)]);
    let r = selected_entries(&singular, &[(0, 0), (3, 1)], &Options::default(), None);
    assert!(matches!(r, Err(Error::InvalidInput(m)) if m.contains("position 2")));
}

#[test]
fn singular_with_zero_diagonal_is_an_error() {
    // Rows 3 and 4 are proportional; the huge entries of the "inverse" sit on a_33 = a_44 = 0.
    let a = SymCsc::from_lower_triplets(4, &[(0, 0, 1.0), (1, 0, 1.0), (1, 1, -3.0), (2, 0, 2.0), (2, 1, 2.0), (3, 0, 3.0), (3, 1, 3.0)]);
    for relax in [Relax::default(), Relax::none()] {
        let o = Options { relax, ..Default::default() };
        assert!(selected_inverse(&a, &o).is_err());
        for s in [None, Some(Strategy::Augment), Some(Strategy::Solve(0))] {
            assert!(selected_entries(&a, &[(0, 1), (2, 3)], &o, s).is_err());
        }
    }
}
