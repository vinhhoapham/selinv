//! One test per family of sparsity patterns. Each pattern is filled with four kinds of
//! values (see `family`) and compared with an independent dense inverse in six
//! configurations; the closed-form tests at the end go to sizes no dense inverse reaches.
mod common;
use common::*;
use selinv::*;
use std::f64::consts::PI;

/// Positive definite (dominant and not), dominant indefinite, and general indefinite values.
fn family(name: &str, n: usize, edges: &[(usize, usize)]) {
    let mut rng = Rng::new(n as u64 * 1_000_003 + edges.len() as u64);
    check_reliable(name, &dominant(n, edges, false, &mut rng), true, &mut rng);
    check_reliable(name, &gram(n, edges, 0.01, false, &mut rng), true, &mut rng);
    check_reliable(name, &dominant(n, edges, true, &mut rng), false, &mut rng);
    check_honest(name, &gram(n, edges, 0.01, true, &mut rng), &mut rng);
    report();
}

fn relabel(edges: &[(usize, usize)], p: &[usize]) -> Edges {
    edges.iter().map(|&(i, j)| (p[i], p[j])).collect()
}

fn band(n: usize, b: usize) -> Edges {
    (0..n).flat_map(|i| (i + 1..n.min(i + b + 1)).map(move |j| (i, j))).collect()
}

fn clique(v: &[usize]) -> Edges {
    v.iter().enumerate().flat_map(|(k, &i)| v[k + 1..].iter().map(move |&j| (i, j))).collect()
}

/// Neighbours at all `offsets` on a grid; with `wrap`, periodic.
fn grid(d: [usize; 3], offsets: &[[i64; 3]], wrap: bool) -> Edges {
    let mut e = Vec::new();
    for c in 0..d[0] * d[1] * d[2] {
        let x = [c % d[0], c / d[0] % d[1], c / d[0] / d[1]];
        for o in offsets {
            let y: Vec<i64> = (0..3).map(|k| x[k] as i64 + o[k]).collect();
            let inside = (0..3).all(|k| (0..d[k] as i64).contains(&y[k]));
            if inside || wrap {
                let y: Vec<usize> = (0..3).map(|k| y[k].rem_euclid(d[k] as i64) as usize).collect();
                let m = y[0] + d[0] * (y[1] + d[1] * y[2]);
                if m != c {
                    e.push((c, m));
                }
            }
        }
    }
    e
}
const FIVE: &[[i64; 3]] = &[[1, 0, 0], [0, 1, 0]];
const NINE: &[[i64; 3]] = &[[1, 0, 0], [0, 1, 0], [1, 1, 0], [-1, 1, 0]];
const SEVEN: &[[i64; 3]] = &[[1, 0, 0], [0, 1, 0], [0, 0, 1]];
fn twenty_seven() -> Vec<[i64; 3]> {
    (14..27).map(|q| [q % 3 - 1, q / 3 % 3 - 1, q / 9 - 1]).collect()
}

#[test]
fn every_pattern_up_to_n_5() {
    let mut rng = Rng::new(1);
    for n in 1..=5usize {
        let all = clique(&(0..n).collect::<Vec<_>>());
        for mask in 0..1usize << all.len() {
            let e: Edges = all.iter().enumerate().filter(|(k, _)| mask >> k & 1 == 1).map(|(_, &e)| e).collect();
            check_reliable("small", &dominant(n, &e, false, &mut rng), true, &mut rng);
            check_reliable("small", &gram(n, &e, 0.05, false, &mut rng), true, &mut rng);
            check_reliable("small", &dominant(n, &e, true, &mut rng), false, &mut rng);
            check_honest("small", &gram(n, &e, 0.05, true, &mut rng), &mut rng);
        }
    }
    report();
}

#[test]
fn every_elimination_order_of_every_pattern_with_n_4() {
    let mut rng = Rng::new(2);
    let all = clique(&[0, 1, 2, 3]);
    let orders: Vec<Vec<u32>> = (0..256u32)
        .map(|c| (0..4).map(|k| c >> (2 * k) & 3).collect::<Vec<_>>())
        .filter(|p| (0..4).all(|v| p.contains(&v)))
        .collect();
    assert_eq!(orders.len(), 24);
    for mask in 0..64usize {
        let e: Edges = all.iter().enumerate().filter(|(k, _)| mask >> k & 1 == 1).map(|(_, &e)| e).collect();
        let m = gram(4, &e, 0.05, false, &mut rng);
        let (a, want) = (m.sym(), Oracle::new(&m));
        for p in &orders {
            for relax in [Relax::none(), Relax::default()] {
                for method in [Method::Cholesky, Method::Ldlt] {
                    let o = Options { ordering: Ordering::Given(p.clone()), relax, method, ..Default::default() };
                    let z = selected_inverse(&a, &o).unwrap();
                    assert!(want.error(&z, &a, Judge::Tight) <= 1.0);
                    check_pattern(&z, &m, relax.enabled);
                }
            }
        }
        tally(1);
    }
}

#[test]
fn diagonal() {
    for n in [1, 2, 7, 100] {
        family("diagonal", n, &[]);
    }
}

#[test]
fn banded() {
    for n in [2, 3, 9, 33, 90] {
        for b in [1, 2, 3, 4, 7, 12, 20, 40] {
            if b < n {
                family("band", n, &band(n, b));
            }
        }
    }
    // Only the outermost diagonal, so all fill is inside the band; and a gap in the band.
    family("far diagonal", 60, &(0..53).map(|i| (i, i + 7)).collect::<Vec<_>>());
    family("gapped band", 60, &(0..60).flat_map(|i| [(i, i + 1), (i, i + 9)]).filter(|e| e.1 < 60).collect::<Vec<_>>());
}

#[test]
fn block_tridiagonal() {
    for (blocks, w) in [(2, 1), (30, 2), (20, 3), (12, 7), (5, 20), (3, 33)] {
        for dense_coupling in [true, false] {
            let mut e = Vec::new();
            for b in 0..blocks {
                e.extend(clique(&(b * w..(b + 1) * w).collect::<Vec<_>>()));
                if b > 0 {
                    for i in 0..w {
                        for j in 0..w {
                            if dense_coupling || i == j {
                                e.push(((b - 1) * w + i, b * w + j));
                            }
                        }
                    }
                }
            }
            family("block tridiagonal", blocks * w, &e);
        }
    }
}

#[test]
fn arrow() {
    // A band plus a dense border placed first, in the middle, or last.
    for (n, b, border) in [(40, 0, 1), (60, 1, 2), (80, 2, 5), (70, 4, 15)] {
        for at in [0, (n - border) / 2, n - border] {
            let inside = |i: usize| (at..at + border).contains(&i);
            let mut e: Edges = band(n, b).into_iter().filter(|&(i, j)| !inside(i) && !inside(j)).collect();
            e.extend(clique(&(at..at + border).collect::<Vec<_>>()));
            e.extend((0..n).filter(|&i| !inside(i)).flat_map(|i| (at..at + border).map(move |j| (i, j))));
            family("arrow", n, &e);
        }
    }
}

#[test]
fn star() {
    for n in [2, 3, 20, 100] {
        for c in [0, n / 2, n - 1] {
            family("star", n, &(0..n).filter(|&i| i != c).map(|i| (i, c)).collect::<Vec<_>>());
        }
    }
    // Hubs joined in a chain.
    let e: Edges = (0..80).map(|i| if i % 10 != 0 { (i, i / 10 * 10) } else { (i, (i + 10) % 80) }).collect();
    family("star of stars", 80, &e);
}

#[test]
fn trees() {
    let mut rng = Rng::new(3);
    for n in [15, 63, 121] {
        for arity in [1, 2, 3, 7] {
            let e: Edges = (1..n).map(|i| (i, (i - 1) / arity)).collect();
            family("regular tree", n, &e);
            family("reversed tree", n, &relabel(&e, &(0..n).rev().collect::<Vec<_>>()));
            family("shuffled tree", n, &relabel(&e, &rng.perm(n)));
        }
        family("random tree", n, &(1..n).map(|i| (i, rng.below(i))).collect::<Vec<_>>());
        family("caterpillar", n, &(1..n).map(|i| (i, if i % 2 == 1 { i - 1 } else { i - 2 })).collect::<Vec<_>>());
    }
}

#[test]
fn cycles_and_ladders() {
    for n in [3, 4, 5, 20, 101] {
        family("cycle", n, &(0..n).map(|i| (i, (i + 1) % n)).collect::<Vec<_>>());
    }
    let ladder: Edges = (0..40).flat_map(|i| [(2 * i, 2 * i + 1), (2 * i, 2 * i + 2), (2 * i + 1, 2 * i + 3)]).filter(|e| e.1 < 80).collect();
    family("ladder", 80, &ladder);
}

#[test]
fn disconnected_components() {
    let mut rng = Rng::new(4);
    // Isolated nodes, a pair, a clique, a chain, a grid and a star, contiguous or interleaved.
    let parts: Vec<(usize, Edges)> = vec![
        (3, vec![]),
        (2, vec![(0, 1)]),
        (12, clique(&(0..12).collect::<Vec<_>>())),
        (20, band(20, 1)),
        (30, grid([6, 5, 1], FIVE, false)),
        (15, (1..15).map(|i| (0, i)).collect()),
        (4, vec![]),
    ];
    let (mut n, mut e) = (0, Vec::new());
    for (k, p) in &parts {
        e.extend(p.iter().map(|&(i, j)| (n + i, n + j)));
        n += k;
    }
    family("components", n, &e);
    for _ in 0..3 {
        family("interleaved components", n, &relabel(&e, &rng.perm(n)));
    }
    family("many pairs", 90, &(0..45).map(|i| (i, 89 - i)).collect::<Vec<_>>());
}

#[test]
fn grids_2d() {
    for d in [[2, 2, 1], [5, 4, 1], [12, 11, 1], [40, 3, 1], [1, 30, 1]] {
        family("5-point", d[0] * d[1], &grid(d, FIVE, false));
        family("9-point", d[0] * d[1], &grid(d, NINE, false));
    }
    // 13-point biharmonic stencil.
    let far: Vec<[i64; 3]> = NINE.iter().copied().chain([[2, 0, 0], [0, 2, 0]]).collect();
    family("13-point", 110, &grid([11, 10, 1], &far, false));
}

#[test]
fn grids_3d() {
    for d in [[2, 2, 2], [4, 3, 5], [6, 5, 4]] {
        family("7-point", d.iter().product(), &grid(d, SEVEN, false));
        family("27-point", d.iter().product(), &grid(d, &twenty_seven(), false));
    }
}

#[test]
fn vector_valued_grid() {
    // Three unknowns per node: identical columns, hence large supernodes.
    let node = grid([4, 3, 3], SEVEN, false);
    let mut e: Edges = (0..36).flat_map(|c| clique(&[3 * c, 3 * c + 1, 3 * c + 2])).collect();
    e.extend(node.iter().flat_map(|&(a, b)| (0..9).map(move |q| (3 * a + q / 3, 3 * b + q % 3))));
    family("3 unknowns per node", 108, &e);
}

#[test]
fn periodic_grids() {
    // Extents 1 and 2 give self-loops (dropped) and duplicate edges (summed).
    for d in [[2, 2, 1], [3, 3, 1], [2, 7, 1], [10, 9, 1]] {
        family("periodic 5-point", d[0] * d[1], &grid(d, FIVE, true));
        family("periodic 9-point", d[0] * d[1], &grid(d, NINE, true));
    }
    for d in [[3, 3, 3], [5, 4, 5]] {
        family("periodic 7-point", d.iter().product(), &grid(d, SEVEN, true));
        family("periodic 27-point", d.iter().product(), &grid(d, &twenty_seven(), true));
    }
    // A cylinder.
    let mut e = grid([10, 9, 1], FIVE, false);
    e.extend((0..9).map(|y| (10 * y, 10 * y + 9)));
    family("cylinder", 90, &e);
}

#[test]
fn anisotropic_grids() {
    let mut rng = Rng::new(5);
    for weak in [1e-2, 1e-5, 1e-8] {
        for (d, stencil) in [([12, 10, 1], FIVE), ([5, 5, 5], SEVEN)] {
            let n = d.iter().product();
            let mut m = Mat::new(n);
            for (i, j) in grid(d, stencil, false) {
                let w = if i.abs_diff(j) == 1 { 1.0 } else { weak };
                m.add(i, i, w);
                m.add(j, j, w);
                m.add(i, j, -w);
            }
            for i in 0..n {
                m.add(i, i, 1e-3 * weak);
            }
            check_reliable("anisotropic", &m, true, &mut rng);
        }
    }
    // Coefficients jumping by six orders of magnitude between cells.
    let mut m = Mat::new(120);
    let c: Vec<f64> = (0..120).map(|_| 10f64.powi(rng.below(7) as i32 - 3)).collect();
    for (i, j) in grid([12, 10, 1], FIVE, false) {
        let w = 2.0 * c[i] * c[j] / (c[i] + c[j]);
        m.add(i, i, w);
        m.add(j, j, w);
        m.add(i, j, -w);
    }
    (0..120).for_each(|i| m.add(i, i, 1e-3));
    check_reliable("jumping coefficients", &m, true, &mut rng);
}

#[test]
fn random_graphs() {
    let mut rng = Rng::new(6);
    for n in [8, 25, 60, 110] {
        for degree in [0.5, 1.0, 2.0, 3.0, 5.0, 10.0] {
            let e: Edges = (0..(n as f64 * degree / 2.0) as usize)
                .map(|_| (rng.below(n), rng.below(n)))
                .filter(|e| e.0 != e.1)
                .collect();
            family("random", n, &e);
        }
    }
    // Small world: a ring with some links rewired.
    let e: Edges = (0..100).flat_map(|i| [(i, i + 1), (i, i + 2)]).map(|(i, j)| (i, if rng.chance(0.1) { rng.below(100) } else { j % 100 })).filter(|e| e.0 != e.1).collect();
    family("small world", 100, &e);
}

#[test]
fn power_law_graphs() {
    let mut rng = Rng::new(7);
    for (n, k) in [(50, 1), (100, 2), (120, 4)] {
        // Preferential attachment: pick an endpoint of an existing edge.
        let mut e: Edges = vec![(0, 1)];
        for i in 2..n {
            for _ in 0..k {
                let (a, b) = e[rng.below(e.len())];
                let t = if rng.chance(0.5) { a } else { b };
                if t != i {
                    e.push((i, t));
                }
            }
        }
        family("power law", n, &e);
        family("shuffled power law", n, &relabel(&e, &rng.perm(n)));
    }
}

#[test]
fn dense_and_nearly_dense() {
    let mut rng = Rng::new(8);
    for n in [2, 3, 8, 31, 64, 100] {
        let all = clique(&(0..n).collect::<Vec<_>>());
        family("dense", n, &all);
        for missing in [1, 5, n] {
            let gone: Vec<usize> = (0..missing).map(|_| rng.below(all.len())).collect();
            let e: Edges = all.iter().enumerate().filter(|(k, _)| !gone.contains(k)).map(|(_, &e)| e).collect();
            family("nearly dense", n, &e);
        }
    }
    let half: Edges = clique(&(0..70).collect::<Vec<_>>()).into_iter().filter(|_| rng.chance(0.5)).collect();
    family("half dense", 70, &half);
}

#[test]
fn dense_rows() {
    let mut rng = Rng::new(9);
    for rows in [1, 3, 8] {
        let mut e = grid([10, 9, 1], FIVE, false);
        for _ in 0..rows {
            let r = rng.below(90);
            e.extend((0..90).filter(|&i| i != r && (rows < 8 || rng.chance(0.6))).map(|i| (r, i)));
        }
        family("dense rows", 90, &e);
    }
}

#[test]
fn cliques_bipartite_and_hypercube() {
    // Overlapping cliques (chordal, no fill), complete bipartite (dense fill), hypercube.
    let e: Edges = (0..12).flat_map(|b| clique(&(6 * b..6 * b + 9).collect::<Vec<_>>())).collect();
    family("overlapping cliques", 75, &e);
    for (p, q) in [(1, 9), (5, 5), (30, 8), (8, 30)] {
        family("bipartite", p + q, &(0..p).flat_map(|i| (0..q).map(move |j| (i, p + j))).collect::<Vec<_>>());
    }
    family("hypercube", 64, &(0..64).flat_map(|i| (0..6).map(move |b| (i, i ^ (1 << b)))).filter(|e| e.0 < e.1).collect::<Vec<_>>());
}

#[test]
fn mixed_model() {
    // Henderson's equations: fixed effects and two crossed random effects.
    let mut rng = Rng::new(10);
    let (fixed, g1, g2) = (3, 40, 25);
    let n = fixed + g1 + g2;
    for variance_ratio in [0.01, 1.0, 100.0] {
        let mut m = Mat::new(n);
        for _ in 0..300 {
            let mut x = vec![(0, 1.0)];
            x.extend((1..fixed).map(|k| (k, rng.range(-1.0, 1.0))));
            x.push((fixed + rng.below(g1), 1.0));
            x.push((fixed + g1 + rng.below(g2), 1.0));
            for (a, &(i, u)) in x.iter().enumerate() {
                for &(j, v) in &x[..=a] {
                    m.add(i, j, u * v);
                }
            }
        }
        (fixed..n).for_each(|i| m.add(i, i, variance_ratio));
        check_reliable("mixed model", &m, true, &mut rng);
    }
}

#[test]
fn periodic_grids_closed_form() {
    // Circulant: inv(A)[c, c + o] = mean over frequencies k of cos(2 pi k.o) / lambda_k.
    for (d, stencil, shift) in [([150, 1, 1], &FIVE[..1], 0.1), ([48, 36, 1], FIVE, 0.02), ([40, 30, 1], NINE, 0.3), ([14, 12, 13], SEVEN, 0.05)] {
        let n: usize = d.iter().product();
        let mut m = Mat::new(n);
        grid(d, stencil, true).iter().for_each(|&(i, j)| m.add(i, j, -1.0));
        (0..n).for_each(|i| m.add(i, i, 2.0 * stencil.len() as f64 + shift));
        let angle = |c: usize, o: &[i64; 3]| {
            let k = [c % d[0], c / d[0] % d[1], c / d[0] / d[1]];
            2.0 * PI * (0..3).map(|q| k[q] as f64 * o[q] as f64 / d[q] as f64).sum::<f64>()
        };
        let mean = |o: &[i64; 3]| {
            let term = |c| angle(c, o).cos() / (shift + stencil.iter().map(|s| 2.0 - 2.0 * angle(c, s).cos()).sum::<f64>());
            (0..n).map(term).sum::<f64>() / n as f64
        };
        let (diag, near) = (mean(&[0; 3]), mean(&stencil[0]));
        for threads in [1, 4] {
            let z = selected_inverse(&m.sym(), &Options { threads, ..Default::default() }).unwrap();
            assert!(z.diag().iter().all(|v| (v - diag).abs() < 1e-11 * diag));
            for y in 0..n / d[0] {
                for x in 0..d[0] {
                    let v = z.get(y * d[0] + x, y * d[0] + (x + 1) % d[0]).unwrap();
                    assert!((v - near).abs() < 1e-11 * diag, "{v} {near}");
                }
            }
        }
        tally(1);
    }
    report();
}

#[test]
fn dirichlet_grid_closed_form() {
    // Eigenvectors are products of sines.
    let (nx, ny, shift) = (45, 38, 1e-3);
    let m = {
        let mut m = Mat::new(nx * ny);
        grid([nx, ny, 1], FIVE, false).iter().for_each(|&(i, j)| m.add(i, j, -1.0));
        (0..nx * ny).for_each(|i| m.add(i, i, 4.0 + shift));
        m
    };
    let table = |n: usize| -> Vec<Vec<f64>> {
        (1..=n).map(|k| (1..=n).map(|x| (2.0 / (n + 1) as f64).sqrt() * ((k * x) as f64 * PI / (n + 1) as f64).sin()).collect()).collect()
    };
    let (sx, sy) = (table(nx), table(ny));
    let ev = |k: usize, n: usize| 2.0 - 2.0 * ((k + 1) as f64 * PI / (n + 1) as f64).cos();
    let z = selected_inverse(&m.sym(), &Options::default()).unwrap();
    for (c, got) in z.diag().iter().enumerate() {
        let mut want = 0.0;
        for p in 0..nx {
            for q in 0..ny {
                want += (sx[p][c % nx] * sy[q][c / nx]).powi(2) / (ev(p, nx) + ev(q, ny) + shift);
            }
        }
        assert!((got - want).abs() < 1e-11 * want, "{c}: {got} {want}");
    }
    let want: f64 = (0..nx).flat_map(|p| (0..ny).map(move |q| (p, q))).map(|(p, q)| (ev(p, nx) + ev(q, ny) + shift).ln()).sum();
    assert!((z.log_abs_det() - want).abs() < 1e-10 * want.abs());
    tally(1);
}
