//! Multiple minimum degree ordering (Liu 1985), the ordering used by the SelInv paper.
//!
//! Works on a quotient graph: eliminated vertices are represented by *elements*, whose
//! boundary lists the vertices they connect. In every stage all vertices of minimum
//! external degree that do not touch each other are eliminated together ("multiple"
//! elimination), and only then are the degrees of their neighbours recomputed.
//! Vertices that have become indistinguishable are merged and eliminated as one.

/// Pattern of a symmetric matrix as adjacency lists without the diagonal.
fn adjacency(n: usize, colptr: &[usize], rowidx: &[u32]) -> Vec<Vec<u32>> {
    let mut degree = vec![0usize; n];
    for j in 0..n {
        for &i in &rowidx[colptr[j]..colptr[j + 1]] {
            if i as usize != j {
                degree[i as usize] += 1;
                degree[j] += 1;
            }
        }
    }
    let mut adj: Vec<Vec<u32>> = degree.iter().map(|&d| Vec::with_capacity(d)).collect();
    for j in 0..n {
        for &i in &rowidx[colptr[j]..colptr[j + 1]] {
            if i as usize != j {
                adj[i as usize].push(j as u32);
                adj[j].push(i);
            }
        }
    }
    adj
}

/// Vertices bucketed by degree, as doubly linked lists.
struct Buckets {
    head: Vec<u32>,
    next: Vec<u32>,
    prev: Vec<u32>,
    degree: Vec<u32>,
    min: usize,
}
const NIL: u32 = u32::MAX;

impl Buckets {
    fn new(n: usize) -> Self {
        Buckets { head: vec![NIL; n + 1], next: vec![NIL; n], prev: vec![NIL; n], degree: vec![NIL; n], min: 0 }
    }
    fn insert(&mut self, v: usize, d: usize) {
        self.degree[v] = d as u32;
        self.prev[v] = NIL;
        self.next[v] = self.head[d];
        if self.head[d] != NIL {
            self.prev[self.head[d] as usize] = v as u32;
        }
        self.head[d] = v as u32;
        self.min = self.min.min(d);
    }
    fn remove(&mut self, v: usize) {
        if self.degree[v] == NIL {
            return;
        }
        match self.prev[v] {
            NIL => self.head[self.degree[v] as usize] = self.next[v],
            p => self.next[p as usize] = self.next[v],
        }
        if self.next[v] != NIL {
            self.prev[self.next[v] as usize] = self.prev[v];
        }
        self.degree[v] = NIL;
    }
}

/// Minimum degree, with nearly dense rows ordered last, as AMD does. (Not part of the original
/// method, which rescans such a row in every step and so takes time proportional to n^2.)
pub(crate) fn mmd(n: usize, colptr: &[usize], rowidx: &[u32], delta: usize) -> Vec<u32> {
    let mut degree = vec![0usize; n];
    for j in 0..n {
        for &i in rowidx[colptr[j]..colptr[j + 1]].iter().filter(|&&i| i as usize != j) {
            degree[i as usize] += 1;
            degree[j] += 1;
        }
    }
    let limit = (10.0 * (n as f64).sqrt()).max(16.0) as usize;
    if degree.iter().all(|&d| d <= limit) {
        return minimum_degree(n, colptr, rowidx, delta);
    }
    let (sparse, mut dense): (Vec<u32>, Vec<u32>) = (0..n as u32).partition(|&v| degree[v as usize] <= limit);
    let mut name = vec![NIL; n];
    sparse.iter().enumerate().for_each(|(k, &v)| name[v as usize] = k as u32);
    let (mut p, mut i) = (vec![0usize], Vec::new());
    for &v in &sparse {
        let v = v as usize;
        i.extend(rowidx[colptr[v]..colptr[v + 1]].iter().map(|&r| name[r as usize]).filter(|&r| r != NIL));
        p.push(i.len());
    }
    let mut order: Vec<u32> = minimum_degree(sparse.len(), &p, &i, delta).into_iter().map(|k| sparse[k as usize]).collect();
    dense.sort_by_key(|&v| degree[v as usize]);
    order.extend(dense);
    order
}

/// Order the matrix with the given lower-triangular pattern; `result[k]` is the vertex
/// eliminated k-th. Vertices of degree up to `min + delta` are eliminated in one stage.
fn minimum_degree(n: usize, colptr: &[usize], rowidx: &[u32], delta: usize) -> Vec<u32> {
    // For a live vertex: neighbouring vertices and neighbouring elements. For an element
    // (named after the vertex whose elimination created it): its boundary.
    let mut vars = adjacency(n, colptr, rowidx);
    let mut elems: Vec<Vec<u32>> = vec![Vec::new(); n];
    let mut weight = vec![1u32; n]; // vertices merged into this one; 0 = no longer live
    let mut members: Vec<Vec<u32>> = vec![Vec::new(); n];
    let mut absorbed = vec![false; n]; // elements swallowed by a newer one
    let mut mark = vec![0u32; n];
    let mut tag = 0u32;
    let mut touched_in = vec![0u32; n];
    let mut stage = 0u32;
    let mut buckets = Buckets::new(n);
    for v in 0..n {
        buckets.insert(v, vars[v].len());
    }
    let mut order = Vec::with_capacity(n);
    let emit = |v: usize, members: &mut Vec<Vec<u32>>, order: &mut Vec<u32>| {
        // Everything merged into v, directly or through others.
        let mut stack = vec![v as u32];
        while let Some(u) = stack.pop() {
            order.push(u);
            stack.append(&mut members[u as usize]);
        }
    };
    let mut touched: Vec<u32> = Vec::new();
    let mut groups: Vec<(u64, u32)> = Vec::new();
    let hash = |v: &[u32]| v.iter().fold(0u64, |h, &x| h.wrapping_add((x as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15)));

    while order.len() < n {
        while buckets.head[buckets.min] == NIL {
            buckets.min += 1;
        }
        stage += 1;
        touched.clear();
        let limit = (buckets.min + delta).min(n);
        let mut d = buckets.min;
        while d <= limit {
            let v = buckets.head[d];
            if v == NIL {
                d += 1;
                continue;
            }
            let v = v as usize;
            buckets.remove(v);
            // --- eliminate v: its boundary is everything reachable through it
            tag += 1;
            mark[v] = tag;
            let mut boundary: Vec<u32> = Vec::new();
            for u in std::mem::take(&mut vars[v]) {
                if weight[u as usize] > 0 && mark[u as usize] != tag {
                    mark[u as usize] = tag;
                    boundary.push(u);
                }
            }
            for e in std::mem::take(&mut elems[v]) {
                if absorbed[e as usize] {
                    continue;
                }
                absorbed[e as usize] = true;
                for u in std::mem::take(&mut vars[e as usize]) {
                    if weight[u as usize] > 0 && mark[u as usize] != tag {
                        mark[u as usize] = tag;
                        boundary.push(u);
                    }
                }
            }
            weight[v] = 0;
            emit(v, &mut members, &mut order);
            // --- prune the neighbours: edges inside the boundary are now implied by v
            boundary.retain(|&u| {
                let u = u as usize;
                vars[u].retain(|&x| weight[x as usize] > 0 && mark[x as usize] != tag);
                elems[u].retain(|&e| !absorbed[e as usize]);
                buckets.remove(u); // its degree is unknown until the end of the stage
                if vars[u].is_empty() && elems[u].is_empty() {
                    // Only connected through v: can follow immediately without fill.
                    weight[u] = 0;
                    emit(u, &mut members, &mut order);
                    return false;
                }
                elems[u].push(v as u32);
                if touched_in[u] != stage {
                    touched_in[u] = stage;
                    touched.push(u as u32);
                }
                true
            });
            vars[v] = boundary;
        }

        // --- merge indistinguishable vertices, then recompute degrees
        // Touched vertices with the same elements are connected through them, so they are
        // indistinguishable exactly if both of their lists agree.
        touched.retain(|&u| weight[u as usize] > 0);
        groups.clear();
        for &u in &touched {
            let i = u as usize;
            vars[i].retain(|&x| weight[x as usize] > 0);
            vars[i].sort_unstable();
            elems[i].sort_unstable();
            groups.push((hash(&vars[i]).rotate_left(21) ^ hash(&elems[i]), u));
        }
        groups.sort_unstable();
        for a in 0..groups.len() {
            let (key, x) = (groups[a].0, groups[a].1 as usize);
            if weight[x] == 0 {
                continue;
            }
            for &(_, y) in groups[a + 1..].iter().take_while(|g| g.0 == key) {
                let y = y as usize;
                if weight[y] > 0 && vars[x] == vars[y] && elems[x] == elems[y] {
                    weight[x] += weight[y];
                    weight[y] = 0;
                    members[x].push(y as u32);
                }
            }
        }
        let mut lowest = n;
        for &u in &touched {
            let i = u as usize;
            if weight[i] == 0 {
                continue;
            }
            tag += 1;
            mark[i] = tag;
            let mut degree = 0usize;
            vars[i].retain(|&x| weight[x as usize] > 0);
            for &x in &vars[i] {
                mark[x as usize] = tag;
                degree += weight[x as usize] as usize;
            }
            for k in 0..elems[i].len() {
                let e = elems[i][k] as usize;
                vars[e].retain(|&x| weight[x as usize] > 0);
                for &x in &vars[e] {
                    if mark[x as usize] != tag {
                        mark[x as usize] = tag;
                        degree += weight[x as usize] as usize;
                    }
                }
            }
            buckets.insert(i, degree);
            lowest = lowest.min(degree);
        }
        buckets.min = buckets.min.min(lowest);
    }
    order
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{gen, Ordering, Relax, Symbolic};

    #[test]
    fn is_a_permutation_with_fill_close_to_amd() {
        for a in [
            gen::laplace2d(60, 60, 0.1),
            gen::laplace3d(14, 14, 14, 0.1),
            gen::tree(5000, 1),
            gen::tree(5000, 3),
            gen::random(3000, 3.0, 1.1, false, 1),
            gen::fem3d(6, 6, 6, 3, 1),
            gen::random(500, 0.0, 1.0, false, 1),
            gen::random(80, 200.0, 1.0, false, 1),
        ] {
            for delta in [0, 2] {
                let p = mmd(a.n(), a.colptr(), a.rowidx(), delta);
                let mut seen = vec![false; a.n()];
                p.iter().for_each(|&k| assert!(!std::mem::replace(&mut seen[k as usize], true)));
                assert_eq!(p.len(), a.n());
                let fill = |o: &Ordering| Symbolic::analyze(&a, o, Relax::none()).unwrap().nnz_l() as f64;
                let ratio = fill(&Ordering::Given(p)) / fill(&Ordering::Amd);
                println!("n = {}, delta = {delta}: nnz(L) mmd / amd = {ratio:.3}", a.n());
                // A tolerance trades fill for fewer stages; on a chain it eliminates neighbours.
                assert!(ratio < if delta == 0 { 1.1 } else { 1.6 });
            }
        }
    }
}
