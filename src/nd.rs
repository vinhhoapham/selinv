//! Nested dissection ordering by multilevel vertex separators.
//!
//! A small set of vertices S that splits the graph into halves A and B is ordered last;
//! A and B are then ordered recursively, and small pieces by minimum degree. Separators are
//! found on a coarsened graph and improved while it is refined back (the approach of
//! METIS, by Karypis & Kumar). For 3D problems this gives much less fill than minimum
//! degree, and the halves can be processed in parallel.

use crate::gen::Rng;
use std::collections::BinaryHeap;

/// Undirected graph with vertex and edge weights.
struct Graph {
    ptr: Vec<usize>,
    adj: Vec<u32>,
    edge: Vec<u32>,
    weight: Vec<u32>,
}

impl Graph {
    fn n(&self) -> usize {
        self.weight.len()
    }
    fn neighbours(&self, v: usize) -> &[u32] {
        &self.adj[self.ptr[v]..self.ptr[v + 1]]
    }
    fn total(&self) -> u64 {
        self.weight.iter().map(|&w| w as u64).sum()
    }
}

/// Pieces up to this many vertices are not dissected further.
const LEAF: usize = 200;
/// No side of a separator may hold more than this share of the weight.
const BALANCE: f64 = 0.6;
const SEPARATOR: u8 = 2;

/// Order the matrix with this lower-triangular pattern: `result[k]` is eliminated k-th.
/// `order_leaf` orders a small graph given as a lower-triangular pattern. The result does
/// not depend on `threads`.
pub(crate) fn nested_dissection(n: usize, colptr: &[usize], rowidx: &[u32], threads: usize, order_leaf: &(dyn Fn(usize, &[usize], &[u32]) -> Vec<u32> + Sync)) -> Vec<u32> {
    let (graph, members) = compress(full_graph(n, colptr, rowidx));
    let names: Vec<u32> = (0..graph.n() as u32).collect();
    let mut order = vec![0u32; graph.n()];
    dissect(graph, names, &mut order, 4, threads, order_leaf);
    order.iter().flat_map(|&v| members[v as usize].iter().copied()).collect()
}

/// Write the ordering of `g`, whose vertices are called `names`, to `order`.
fn dissect(g: Graph, names: Vec<u32>, order: &mut [u32], seed: u64, threads: usize, order_leaf: &(dyn Fn(usize, &[usize], &[u32]) -> Vec<u32> + Sync)) {
    if g.n() > LEAF {
        let side = bisect(&g, &mut Rng::new(seed));
        let count = |s: u8| side.iter().filter(|&&x| x == s).count();
        let (a, b) = (count(0), count(1));
        if a > 0 && b > 0 {
            let (first, rest) = order.split_at_mut(a);
            let (second, last) = rest.split_at_mut(b);
            let separator = side.iter().zip(&names).filter(|(&s, _)| s == SEPARATOR).map(|(_, &v)| v);
            last.iter_mut().zip(separator).for_each(|(o, v)| *o = v);
            let (ga, na) = subgraph(&g, &names, &side, 0);
            let (gb, nb) = subgraph(&g, &names, &side, 1);
            drop((g, names, side));
            if threads > 1 && a + b > 4 * LEAF {
                std::thread::scope(|t| {
                    t.spawn(move || dissect(ga, na, first, 2 * seed, threads.div_ceil(2), order_leaf));
                    dissect(gb, nb, second, 2 * seed + 1, threads / 2, order_leaf);
                });
            } else {
                dissect(ga, na, first, 2 * seed, 1, order_leaf);
                dissect(gb, nb, second, 2 * seed + 1, 1, order_leaf);
            }
            return;
        }
    }
    // Leaf (or a graph without a useful separator).
    let (mut p, mut i) = (vec![0usize], Vec::with_capacity(g.adj.len() / 2));
    for v in 0..g.n() {
        i.push(v as u32); // AMD's debug assertions expect a full diagonal
        i.extend(g.neighbours(v).iter().filter(|&&u| u as usize > v));
        p.push(i.len());
    }
    for (o, v) in order.iter_mut().zip(order_leaf(g.n(), &p, &i)) {
        *o = names[v as usize];
    }
}

fn full_graph(n: usize, colptr: &[usize], rowidx: &[u32]) -> Graph {
    let mut ptr = vec![0usize; n + 1];
    let entries = || (0..n).flat_map(|j| rowidx[colptr[j]..colptr[j + 1]].iter().map(move |&i| (i as usize, j))).filter(|(i, j)| i != j);
    for (i, j) in entries() {
        ptr[i + 1] += 1;
        ptr[j + 1] += 1;
    }
    for v in 0..n {
        ptr[v + 1] += ptr[v];
    }
    let mut next = ptr.clone();
    let mut adj = vec![0u32; ptr[n]];
    for (i, j) in entries() {
        adj[next[i]] = j as u32;
        adj[next[j]] = i as u32;
        next[i] += 1;
        next[j] += 1;
    }
    Graph { edge: vec![1; adj.len()], weight: vec![1; n], ptr, adj }
}

/// Merge vertices with identical closed neighbourhoods (several unknowns per mesh node).
/// Returns the compressed graph and the original vertices behind each of its vertices.
fn compress(g: Graph) -> (Graph, Vec<Vec<u32>>) {
    let n = g.n();
    let hash = |v: usize| g.neighbours(v).iter().chain([&(v as u32)]).fold(0u64, |h, &x| h.wrapping_add((x as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
    let hashes: Vec<u64> = (0..n).map(hash).collect();
    let mut leader: Vec<u32> = vec![u32::MAX; n];
    let mut mark = vec![u32::MAX; n];
    let mut members: Vec<Vec<u32>> = Vec::new();
    for v in 0..n {
        if leader[v] != u32::MAX {
            continue;
        }
        let id = members.len() as u32;
        leader[v] = id;
        members.push(vec![v as u32]);
        let mut marked = false;
        for &u in g.neighbours(v) {
            let u = u as usize;
            if u > v && leader[u] == u32::MAX && hashes[u] == hashes[v] && g.neighbours(u).len() == g.neighbours(v).len() {
                if !marked {
                    mark[v] = v as u32;
                    g.neighbours(v).iter().for_each(|&x| mark[x as usize] = v as u32);
                    marked = true;
                }
                if g.neighbours(u).iter().all(|&x| mark[x as usize] == v as u32) {
                    leader[u] = id;
                    members[id as usize].push(u as u32);
                }
            }
        }
    }
    if members.len() as f64 > 0.85 * n as f64 {
        return (g, (0..n as u32).map(|v| vec![v]).collect());
    }
    let small = contract(&g, &leader, members.len());
    (small, members)
}

/// Graph whose vertices are the groups `group[v]`; weights add up, inner edges vanish.
fn contract(g: &Graph, group: &[u32], count: usize) -> Graph {
    let mut first = vec![0usize; count + 1];
    group.iter().for_each(|&c| first[c as usize + 1] += 1);
    for c in 0..count {
        first[c + 1] += first[c];
    }
    let mut next = first.clone();
    let mut list = vec![0u32; g.n()];
    for (v, &c) in group.iter().enumerate() {
        list[next[c as usize]] = v as u32;
        next[c as usize] += 1;
    }
    let mut out = Graph { ptr: vec![0], adj: Vec::with_capacity(g.adj.len() / 2), edge: Vec::with_capacity(g.adj.len() / 2), weight: Vec::with_capacity(count) };
    let mut slot = vec![usize::MAX; count];
    for c in 0..count {
        let begin = out.adj.len();
        let mut weight = 0;
        for &v in &list[first[c]..first[c + 1]] {
            weight += g.weight[v as usize];
            for q in g.ptr[v as usize]..g.ptr[v as usize + 1] {
                let d = group[g.adj[q] as usize] as usize;
                if d == c {
                    continue;
                }
                if slot[d] == usize::MAX || slot[d] < begin {
                    slot[d] = out.adj.len();
                    out.adj.push(d as u32);
                    out.edge.push(0);
                }
                out.edge[slot[d]] += g.edge[q];
            }
        }
        out.weight.push(weight);
        out.ptr.push(out.adj.len());
    }
    out
}

fn subgraph(g: &Graph, names: &[u32], side: &[u8], which: u8) -> (Graph, Vec<u32>) {
    let mut local = vec![u32::MAX; g.n()];
    let mut kept = Vec::new();
    for v in 0..g.n() {
        if side[v] == which {
            local[v] = kept.len() as u32;
            kept.push(v);
        }
    }
    let mut out = Graph { ptr: vec![0], adj: Vec::new(), edge: Vec::new(), weight: Vec::with_capacity(kept.len()) };
    for &v in &kept {
        for q in g.ptr[v]..g.ptr[v + 1] {
            let u = local[g.adj[q] as usize];
            if u != u32::MAX {
                out.adj.push(u);
                out.edge.push(g.edge[q]);
            }
        }
        out.ptr.push(out.adj.len());
        out.weight.push(g.weight[v]);
    }
    let names = kept.iter().map(|&v| names[v]).collect();
    (out, names)
}

/// Split the vertices into sides 0 and 1 without edges between them, and a SEPARATOR.
fn bisect(g: &Graph, rng: &mut Rng) -> Vec<u8> {
    // Coarsen by matching along heavy edges.
    let mut levels: Vec<(Graph, Vec<u32>)> = Vec::new(); // coarse graph, group of each finer vertex
    loop {
        let fine = levels.last().map_or(g, |l| &l.0);
        if fine.n() <= 100 {
            break;
        }
        let (group, count) = heavy_edge_matching(fine, rng);
        if count as f64 > 0.95 * fine.n() as f64 {
            break;
        }
        let coarse = contract(fine, &group, count);
        levels.push((coarse, group));
    }
    let coarsest = levels.last().map_or(g, |l| &l.0);
    let mut best: Option<(f64, Vec<u8>)> = None;
    for _ in 0..if coarsest.n() > 1000 { 3 } else { 10 } {
        let mut side = grow(coarsest, rng);
        refine(coarsest, &mut side, 6);
        let q = quality(coarsest, &side);
        if best.as_ref().map_or(true, |b| q < b.0) {
            best = Some((q, side));
        }
    }
    let mut side = best.unwrap().1;
    for k in (0..levels.len()).rev() {
        let fine = if k == 0 { g } else { &levels[k - 1].0 };
        side = levels[k].1.iter().map(|&c| side[c as usize]).collect();
        refine(fine, &mut side, 4);
    }
    side
}

/// Smaller is better: separator weight, with a penalty for lack of balance.
fn quality(g: &Graph, side: &[u8]) -> f64 {
    let mut w = [0u64; 3];
    side.iter().zip(&g.weight).for_each(|(&s, &x)| w[s as usize] += x as u64);
    let total = (w[0] + w[1] + w[2]) as f64;
    let excess = (w[0].max(w[1]) as f64 / total - BALANCE).max(0.0);
    w[2] as f64 * (1.0 + 20.0 * excess) + if w[0] == 0 || w[1] == 0 { total } else { 0.0 }
}

fn heavy_edge_matching(g: &Graph, rng: &mut Rng) -> (Vec<u32>, usize) {
    let n = g.n();
    let mut order: Vec<u32> = (0..n as u32).collect();
    for k in (1..n).rev() {
        order.swap(k, rng.below(k + 1));
    }
    // Low degrees first, so that they are not left over.
    order.sort_by_key(|&v| g.neighbours(v as usize).len().min(64));
    let limit = (3 * g.total() / (2 * 60)).max(2) as u32; // no vertex may dominate the coarsest graph
    let mut group = vec![u32::MAX; n];
    let mut count = 0;
    for v in order {
        let v = v as usize;
        if group[v] != u32::MAX {
            continue;
        }
        group[v] = count;
        let candidates = (g.ptr[v]..g.ptr[v + 1]).filter(|&q| group[g.adj[q] as usize] == u32::MAX && g.weight[v] + g.weight[g.adj[q] as usize] <= limit);
        if let Some(q) = candidates.max_by_key(|&q| (g.edge[q], u32::MAX - g.weight[g.adj[q] as usize])) {
            group[g.adj[q] as usize] = count;
        }
        count += 1;
    }
    (group, count as usize)
}

/// Grow side 0 from a random vertex, breadth first, until it holds half of the weight; the
/// first layer beyond it becomes the separator.
fn grow(g: &Graph, rng: &mut Rng) -> Vec<u8> {
    let n = g.n();
    let half = g.total() / 2;
    let mut side = vec![1u8; n];
    let mut seen = vec![false; n];
    let mut queue = std::collections::VecDeque::new();
    let mut taken = 0u64;
    let mut scan = rng.below(n);
    while taken < half {
        let v = match queue.pop_front() {
            Some(v) => v,
            None => {
                // Next component.
                while seen[scan] {
                    scan = (scan + 1) % n;
                }
                seen[scan] = true;
                scan
            }
        };
        side[v] = 0;
        taken += g.weight[v] as u64;
        for &u in g.neighbours(v) {
            if !std::mem::replace(&mut seen[u as usize], true) {
                queue.push_back(u as usize);
            }
        }
    }
    for v in 0..n {
        if side[v] == 1 && g.neighbours(v).iter().any(|&u| side[u as usize] == 0) {
            side[v] = SEPARATOR;
        }
    }
    side
}

/// Fiduccia-Mattheyses refinement of a vertex separator. Moving separator vertex v to side
/// s pulls its neighbours on the other side into the separator. In every pass each
/// vertex moves at most once, uphill moves included; the best state seen is kept.
fn refine(g: &Graph, side: &mut [u8], passes: usize) {
    let total = g.total();
    let cap = (BALANCE * total as f64) as u64;
    let mut pull = vec![[0u32; 2]; g.n()]; // weight of the neighbours on sides 0 and 1
    let mut locked = vec![u32::MAX; g.n()];
    let mut heaps = [BinaryHeap::<(i64, u32)>::new(), BinaryHeap::new()];
    for pass in 0..passes as u32 {
        let mut w = [0u64; 3];
        side.iter().zip(&g.weight).for_each(|(&s, &x)| w[s as usize] += x as u64);
        let measure = |g: &Graph, v: usize, side: &[u8]| {
            let mut p = [0u32; 2];
            for &u in g.neighbours(v) {
                if side[u as usize] < SEPARATOR {
                    p[side[u as usize] as usize] += g.weight[u as usize];
                }
            }
            p
        };
        let gain = |v: usize, to: usize, pull: &[[u32; 2]]| g.weight[v] as i64 - pull[v][1 - to] as i64;
        heaps.iter_mut().for_each(|h| h.clear());
        for v in 0..g.n() {
            if side[v] == SEPARATOR {
                pull[v] = measure(g, v, side);
                (0..2).for_each(|to| heaps[to].push((gain(v, to, &pull), v as u32)));
            }
        }
        // Balance counts only when separators are equally small, or beyond the cap.
        let score = |w: &[u64; 3]| (w[0].max(w[1]).saturating_sub(cap), w[2], w[0].abs_diff(w[1]));
        let start = score(&w);
        let mut best = (start, 0usize);
        let mut log: Vec<(u32, u8, u32)> = Vec::new(); // vertex, new side, number of vertices pulled in
        let mut pulled: Vec<u32> = Vec::new();
        let (mut kept_pulled, mut idle) = (0, 0);
        let patience = 50 + (g.n() / 50).min(400);
        while idle < patience {
            // The better valid candidate of the two directions.
            let mut pick: Option<(i64, usize, usize)> = None;
            for to in 0..2 {
                while let Some(&(key, v)) = heaps[to].peek() {
                    let v = v as usize;
                    if side[v] != SEPARATOR || locked[v] == pass || key != gain(v, to, &pull) {
                        heaps[to].pop();
                        continue;
                    }
                    let fits = w[to] + g.weight[v] as u64 <= cap || w[to] < w[1 - to];
                    if !fits {
                        break;
                    }
                    let better = pick.map_or(true, |(k, _, t)| key > k || (key == k && w[to] < w[t]));
                    if better {
                        pick = Some((key, v, to));
                    }
                    break;
                }
            }
            let Some((_, v, to)) = pick else { break };
            heaps[to].pop();
            locked[v] = pass;
            side[v] = to as u8;
            w[2] -= g.weight[v] as u64;
            w[to] += g.weight[v] as u64;
            let before = pulled.len();
            for &u in g.neighbours(v) {
                let u = u as usize;
                if side[u] == SEPARATOR {
                    pull[u][to] += g.weight[v];
                    if locked[u] != pass {
                        (0..2).for_each(|t| heaps[t].push((gain(u, t, &pull), u as u32)));
                    }
                } else if side[u] as usize == 1 - to {
                    side[u] = SEPARATOR;
                    w[1 - to] -= g.weight[u] as u64;
                    w[2] += g.weight[u] as u64;
                    pulled.push(u as u32);
                    pull[u] = measure(g, u, side);
                    if locked[u] != pass {
                        (0..2).for_each(|t| heaps[t].push((gain(u, t, &pull), u as u32)));
                    }
                    for &x in g.neighbours(u) {
                        let x = x as usize;
                        if side[x] == SEPARATOR && x != u {
                            pull[x][1 - to] -= g.weight[u];
                            if locked[x] != pass {
                                (0..2).for_each(|t| heaps[t].push((gain(x, t, &pull), x as u32)));
                            }
                        }
                    }
                }
            }
            log.push((v as u32, to as u8, (pulled.len() - before) as u32));
            if score(&w) < best.0 {
                best = (score(&w), log.len());
                kept_pulled = pulled.len();
                idle = 0;
            } else {
                idle += 1;
            }
        }
        // Undo everything after the best state.
        for &(v, to, count) in log[best.1..].iter().rev() {
            for _ in 0..count {
                side[pulled.pop().unwrap() as usize] = 1 - to;
            }
            side[v as usize] = SEPARATOR;
        }
        debug_assert_eq!(pulled.len(), kept_pulled);
        if best.0 >= start {
            break;
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::{gen, Ordering, Relax, Symbolic};

    #[test]
    fn valid_and_better_than_amd_in_3d() {
        for (name, a, limit) in [
            ("2D", gen::laplace2d(150, 150, 0.1), 1.3),
            ("3D", gen::laplace3d(30, 30, 30, 0.1), 0.75),
            ("3D, 3 unknowns", gen::fem3d(12, 12, 12, 3, 1), 1.1),
            ("chain", gen::tree(20_000, 1), 3.0),
            ("tree", gen::tree(20_000, 3), 3.0),
            ("random", gen::random(4000, 3.0, 1.1, false, 1), 1.6),
            ("forest", gen::random(3000, 0.7, 1.1, false, 1), 3.0),
            ("dense", gen::random(400, 900.0, 1.1, false, 1), 1.1),
            // (Bad ideas: dissecting trees, where minimum degree has no fill, and random graphs,
            // which have no small separators.)
        ] {
            let flops = |o: Ordering| Symbolic::analyze(&a, &o, Relax::none()).unwrap().factor_flops();
            let t = std::time::Instant::now();
            let nd = flops(Ordering::NestedDissection);
            let (t_nd, t) = (t.elapsed(), std::time::Instant::now());
            let ratio = nd / flops(Ordering::Amd);
            println!("{name}: flops ND / AMD = {ratio:.2}, analysis {t_nd:.1?} and {:.1?}", t.elapsed());
            assert!(ratio < limit, "{name}");
            let order = |threads| super::nested_dissection(a.n(), a.colptr(), a.rowidx(), threads, &|n, _, _| (0..n as u32).collect());
            let t = std::time::Instant::now();
            let one = order(1);
            let (t1, t) = (t.elapsed(), std::time::Instant::now());
            let many = order(8);
            println!("    ordering alone: 1 thread {t1:.1?}, 8 threads {:.1?}", t.elapsed());
            assert!(one == many, "depends on the number of threads");
            let mut seen = vec![false; a.n()];
            one.iter().for_each(|&k| assert!(!std::mem::replace(&mut seen[k as usize], true)));
        }
    }
}
