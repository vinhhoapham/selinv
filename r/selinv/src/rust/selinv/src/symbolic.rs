//! Symbolic analysis: ordering, elimination tree, supernode partition and the
//! block structure used by both the factorization and the selected inversion.

use crate::{Error, SymCsc};

pub(crate) const NONE: u32 = u32::MAX;

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Ordering {
    /// Approximate minimum degree.
    Amd,
    /// Approximate minimum degree, then nested dissection as well if the factor turns out
    /// heavy; the one with fewer operations wins. (The rule is CHOLMOD's.)
    Auto,
    /// Multiple minimum degree (Liu 1985), as in the SelInv paper.
    Mmd,
    /// Nested dissection with minimum degree on small pieces.
    NestedDissection,
    /// Keep the input order (up to an equivalent postordering).
    Natural,
    /// `perm[k]` is the (0-based) original index eliminated k-th.
    Given(Vec<u32>),
}

/// Supernode amalgamation. Merging a child into its parent stores some explicit
/// zeros but yields larger dense blocks (suggested in Section 6 of the paper).
/// The rule has CHOLMOD's form, with thresholds tuned for selected inversion.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Relax {
    pub enabled: bool,
    /// Column-count breakpoints; at or below the first, always merge.
    pub cols: [usize; 3],
    /// Maximum fraction of zeros for each successive size class.
    pub zeros: [f64; 3],
}

impl Default for Relax {
    fn default() -> Self {
        Relax { enabled: true, cols: [1, 16, 64], zeros: [0.3, 0.1, 0.1] }
    }
}

impl Relax {
    /// Exact (maximal) supernodes, as in the paper.
    pub fn none() -> Self {
        Relax { enabled: false, ..Default::default() }
    }
}

/// A run of below-diagonal rows of one supernode that all lie in supernode
/// `snode`: positions `start..end` of the owner's row list.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Block {
    pub snode: u32,
    pub start: u32,
    pub end: u32,
}

#[derive(Debug, Clone)]
pub struct Symbolic {
    pub(crate) n: usize,
    /// new -> old and old -> new
    pub(crate) perm: Vec<u32>,
    pub(crate) iperm: Vec<u32>,
    /// Pattern of the input, to verify that later factorizations match it.
    in_colptr: Vec<usize>,
    in_rowidx: Vec<u32>,
    /// Lower triangle of P A P' (row indices within a column are unsorted) and the
    /// position in the input's value array each entry comes from.
    pub(crate) ap: Vec<usize>,
    pub(crate) ai: Vec<u32>,
    pub(crate) amap: Vec<usize>,
    /// Supernode s owns columns super_ptr[s]..super_ptr[s+1].
    pub(crate) super_ptr: Vec<u32>,
    pub(crate) snode_of: Vec<u32>,
    /// Sorted below-diagonal rows of supernode s: rows[row_ptr[s]..row_ptr[s+1]].
    pub(crate) row_ptr: Vec<usize>,
    pub(crate) rows: Vec<u32>,
    /// Offset of supernode s in the value array: a dense (w+m) x w block.
    pub(crate) val_ptr: Vec<usize>,
    pub(crate) block_ptr: Vec<usize>,
    pub(crate) blocks: Vec<Block>,
    /// For supernode j, the earlier supernodes that update it (snode = source).
    pub(crate) update_ptr: Vec<usize>,
    pub(crate) updates: Vec<Block>,
    pub(crate) sparent: Vec<u32>,
    /// Leftmost supernode of the subtree rooted at s (subtrees are contiguous).
    pub(crate) first_desc: Vec<u32>,
    nnz_l: usize,
}

impl Symbolic {
    pub fn analyze(a: &SymCsc, ordering: &Ordering, relax: Relax) -> Result<Self, Error> {
        Self::analyze_threaded(a, ordering, relax, 1)
    }

    /// Like `analyze`; only nested dissection makes use of the threads. The result does not
    /// depend on their number.
    pub fn analyze_threaded(a: &SymCsc, ordering: &Ordering, relax: Relax, threads: usize) -> Result<Self, Error> {
        let n = a.n();
        let threads = threads.clamp(1, std::thread::available_parallelism().map_or(1, |p| p.get()));
        if *ordering == Ordering::Auto {
            let amd = Self::analyze(a, &Ordering::Amd, relax)?;
            let (nnz_l, flops) = (amd.nnz_l() as f64, amd.factor_flops());
            // Factorization and inversion take about three times `flops`, of which dissection
            // may save a good third; computing it takes some microseconds per vertex.
            let cost = 4e-6 * n as f64 + 2e-7 * a.nnz_lower() as f64;
            let saving = flops * crate::blas::SECONDS_PER_FLOP;
            if flops < 500.0 * nnz_l || nnz_l < 5.0 * a.nnz_lower() as f64 || saving < cost {
                return Ok(amd);
            }
            let nd = Self::analyze_threaded(a, &Ordering::NestedDissection, relax, threads)?;
            return Ok(if nd.factor_flops() < flops { nd } else { amd });
        }
        let base = initial_order(a, ordering, threads)?;

        // Postorder the elimination tree so that subtrees (and supernodes) are contiguous.
        let (ap, ai, _) = permute_lower(a, &invert(&base));
        let parent0 = etree(n, &ap, &ai);
        let post = postorder(&parent0);
        let perm: Vec<u32> = post.iter().map(|&k| base[k as usize]).collect();
        let iperm = invert(&perm);
        let (ap, ai, amap) = permute_lower(a, &iperm);
        let mut parent = vec![NONE; n];
        let ipost = invert(&post);
        for (old, &p) in parent0.iter().enumerate() {
            if p != NONE {
                parent[ipost[old] as usize] = ipost[p as usize];
            }
        }
        let counts = col_counts(&parent, &ap, &ai);
        let nnz_l = counts.iter().map(|&c| c as usize).sum();

        let super_ptr = supernodes(&parent, &counts, relax);
        let ns = super_ptr.len() - 1;
        let mut snode_of = vec![0u32; n];
        for s in 0..ns {
            snode_of[super_ptr[s] as usize..super_ptr[s + 1] as usize].fill(s as u32);
        }

        // Row structure: rows of A in the supernode's columns, plus the children's rows.
        let mut row_ptr = Vec::with_capacity(ns + 1);
        row_ptr.push(0usize);
        let mut rows: Vec<u32> = Vec::new();
        let mut sparent = vec![NONE; ns];
        let (mut child_head, mut child_next) = (vec![NONE; ns], vec![NONE; ns]);
        let mut mark = vec![NONE; n];
        for s in 0..ns {
            let last = super_ptr[s + 1];
            let begin = rows.len();
            for j in super_ptr[s] as usize..last as usize {
                for &r in &ai[ap[j]..ap[j + 1]] {
                    if r >= last && mark[r as usize] != s as u32 {
                        mark[r as usize] = s as u32;
                        rows.push(r);
                    }
                }
            }
            let mut c = child_head[s];
            while c != NONE {
                for q in row_ptr[c as usize]..row_ptr[c as usize + 1] {
                    let r = rows[q];
                    if r >= last && mark[r as usize] != s as u32 {
                        mark[r as usize] = s as u32;
                        rows.push(r);
                    }
                }
                c = child_next[c as usize];
            }
            rows[begin..].sort_unstable();
            row_ptr.push(rows.len());
            if rows.len() > begin {
                let p = snode_of[rows[begin] as usize] as usize;
                sparent[s] = p as u32;
                child_next[s] = child_head[p];
                child_head[p] = s as u32;
            }
        }

        let mut val_ptr = Vec::with_capacity(ns + 1);
        val_ptr.push(0usize);
        for s in 0..ns {
            let w = (super_ptr[s + 1] - super_ptr[s]) as usize;
            let m = row_ptr[s + 1] - row_ptr[s];
            val_ptr.push(val_ptr[s] + w * (w + m));
        }

        // Split each row list by owning supernode, and build the reverse map.
        let mut block_ptr = Vec::with_capacity(ns + 1);
        block_ptr.push(0usize);
        let mut blocks: Vec<Block> = Vec::new();
        let mut update_ptr = vec![0usize; ns + 1];
        for s in 0..ns {
            let r = &rows[row_ptr[s]..row_ptr[s + 1]];
            let mut i = 0;
            while i < r.len() {
                let k = snode_of[r[i] as usize];
                let end = super_ptr[k as usize + 1];
                let start = i;
                while i < r.len() && r[i] < end {
                    i += 1;
                }
                blocks.push(Block { snode: k, start: start as u32, end: i as u32 });
                update_ptr[k as usize + 1] += 1;
            }
            block_ptr.push(blocks.len());
        }
        for s in 0..ns {
            update_ptr[s + 1] += update_ptr[s];
        }
        let mut next = update_ptr[..ns].to_vec();
        let mut updates = vec![Block { snode: 0, start: 0, end: 0 }; blocks.len()];
        for s in 0..ns {
            for b in &blocks[block_ptr[s]..block_ptr[s + 1]] {
                let q = &mut next[b.snode as usize];
                updates[*q] = Block { snode: s as u32, ..*b };
                *q += 1;
            }
        }

        let mut first_desc: Vec<u32> = (0..ns as u32).collect();
        for s in 0..ns {
            if sparent[s] != NONE {
                let p = sparent[s] as usize;
                first_desc[p] = first_desc[p].min(first_desc[s]);
            }
        }

        Ok(Symbolic {
            n,
            perm,
            iperm,
            in_colptr: a.colptr().to_vec(),
            in_rowidx: a.rowidx().to_vec(),
            ap,
            ai,
            amap,
            super_ptr,
            snode_of,
            row_ptr,
            rows,
            val_ptr,
            block_ptr,
            blocks,
            update_ptr,
            updates,
            sparent,
            first_desc,
            nnz_l,
        })
    }

    pub fn n(&self) -> usize {
        self.n
    }
    /// Structural nonzeros of L including the diagonal (without relaxation zeros).
    pub fn nnz_l(&self) -> usize {
        self.nnz_l
    }
    /// Lower-triangular entries actually stored, including relaxation zeros.
    pub fn nnz_stored(&self) -> usize {
        (0..self.num_supernodes()).map(|s| self.width(s) * (self.width(s) + 1) / 2 + self.width(s) * self.height(s)).sum()
    }
    pub fn num_supernodes(&self) -> usize {
        self.super_ptr.len() - 1
    }
    /// `perm()[k]` is the original index eliminated k-th.
    pub fn perm(&self) -> &[u32] {
        &self.perm
    }
    pub(crate) fn width(&self, s: usize) -> usize {
        (self.super_ptr[s + 1] - self.super_ptr[s]) as usize
    }
    pub(crate) fn height(&self, s: usize) -> usize {
        self.row_ptr[s + 1] - self.row_ptr[s]
    }
    pub(crate) fn rows_of(&self, s: usize) -> &[u32] {
        &self.rows[self.row_ptr[s]..self.row_ptr[s + 1]]
    }
    pub(crate) fn blocks_of(&self, s: usize) -> &[Block] {
        &self.blocks[self.block_ptr[s]..self.block_ptr[s + 1]]
    }
    pub(crate) fn updates_of(&self, s: usize) -> &[Block] {
        &self.updates[self.update_ptr[s]..self.update_ptr[s + 1]]
    }
    /// Where entry (i, j) (original indices) is stored, if it is in the pattern of L.
    pub(crate) fn position(&self, i: usize, j: usize) -> Option<usize> {
        let (a, b) = (self.iperm[i], self.iperm[j]);
        let (r, c) = (a.max(b), a.min(b));
        let s = self.snode_of[c as usize] as usize;
        let (first, w) = (self.super_ptr[s], self.width(s));
        let local = if r < self.super_ptr[s + 1] {
            (r - first) as usize
        } else {
            w + self.rows_of(s).binary_search(&r).ok()?
        };
        Some(self.val_ptr[s] + (c - first) as usize * (w + self.height(s)) + local)
    }
    pub(crate) fn matches(&self, a: &SymCsc) -> bool {
        self.in_colptr == a.colptr() && self.in_rowidx == a.rowidx()
    }

    /// Floating-point operations of a Cholesky factorization on the stored
    /// structure (so including operations on relaxation zeros).
    pub fn factor_flops(&self) -> f64 {
        (0..self.num_supernodes())
            .map(|s| {
                let (w, m) = (self.width(s), self.height(s));
                (0..w).map(|k| ((w - k + m) as f64).powi(2)).sum::<f64>()
            })
            .sum()
    }
    /// Floating-point operations of the selected inversion of a Cholesky factor, on
    /// the stored structure: 2 m^2 w for Y, 2 m w^2 for the diagonal update, and
    /// m w^2 + 2/3 w^3 to form L_SJ inv(L_JJ) and inv(D_JJ). In LDL' mode the last
    /// two terms belong to the factorization instead.
    pub fn inverse_flops(&self) -> f64 {
        (0..self.num_supernodes())
            .map(|s| {
                let (w, m) = (self.width(s) as f64, self.height(s) as f64);
                2.0 * m * m * w + 3.0 * m * w * w + 2.0 / 3.0 * w * w * w
            })
            .sum()
    }
}

fn initial_order(a: &SymCsc, ordering: &Ordering, threads: usize) -> Result<Vec<u32>, Error> {
    let n = a.n();
    match ordering {
        Ordering::Natural => Ok((0..n as u32).collect()),
        Ordering::Given(p) => {
            let mut seen = vec![false; n];
            if p.len() != n || p.iter().any(|&k| k as usize >= n || std::mem::replace(&mut seen[k as usize], true)) {
                return Err(Error::InvalidInput("ordering is not a permutation of 0..n".into()));
            }
            Ok(p.clone())
        }
        Ordering::Mmd => Ok(crate::mmd::mmd(n, a.colptr(), a.rowidx(), 0)),
        Ordering::Amd => amd_order(n, a.colptr(), a.rowidx()),
        Ordering::NestedDissection => Ok(crate::nd::nested_dissection(n, a.colptr(), a.rowidx(), threads, &|n, p, i| {
            amd_order(n, p, i).unwrap_or_else(|_| (0..n as u32).collect())
        })),
        Ordering::Auto => unreachable!("resolved in analyze_threaded"),
    }
}

fn amd_order(n: usize, colptr: &[usize], rowidx: &[u32]) -> Result<Vec<u32>, Error> {
    let ptr: Vec<i64> = colptr.iter().map(|&p| p as i64).collect();
    let idx: Vec<i64> = rowidx.iter().map(|&i| i as i64).collect();
    let (p, _, _) = amd::order(n as i64, &ptr, &idx, &amd::Control::default())
        .map_err(|s| Error::InvalidInput(format!("AMD ordering failed: {s:?}")))?;
    Ok(p.into_iter().map(|k| k as u32).collect())
}

fn invert(p: &[u32]) -> Vec<u32> {
    let mut q = vec![0; p.len()];
    for (k, &v) in p.iter().enumerate() {
        q[v as usize] = k as u32;
    }
    q
}

/// Lower triangle of P A P' with a map back into A's values.
fn permute_lower(a: &SymCsc, iperm: &[u32]) -> (Vec<usize>, Vec<u32>, Vec<usize>) {
    let n = a.n();
    let (cp, ri) = (a.colptr(), a.rowidx());
    let mut ptr = vec![0usize; n + 1];
    let target = |i: u32, j: usize| {
        let (x, y) = (iperm[i as usize], iperm[j]);
        (x.max(y), x.min(y))
    };
    for j in 0..n {
        for &i in &ri[cp[j]..cp[j + 1]] {
            ptr[target(i, j).1 as usize + 1] += 1;
        }
    }
    for j in 0..n {
        ptr[j + 1] += ptr[j];
    }
    let mut next = ptr[..n].to_vec();
    let mut idx = vec![0u32; ri.len()];
    let mut map = vec![0usize; ri.len()];
    for j in 0..n {
        for q in cp[j]..cp[j + 1] {
            let (r, c) = target(ri[q], j);
            let k = &mut next[c as usize];
            idx[*k] = r;
            map[*k] = q;
            *k += 1;
        }
    }
    (ptr, idx, map)
}

/// Elimination tree from the lower triangle (Liu's algorithm with path compression).
fn etree(n: usize, ap: &[usize], ai: &[u32]) -> Vec<u32> {
    // The algorithm visits A by rows; build the row lists (columns k < i of row i).
    let mut rp = vec![0usize; n + 1];
    for j in 0..n {
        for &i in &ai[ap[j]..ap[j + 1]] {
            if i as usize != j {
                rp[i as usize + 1] += 1;
            }
        }
    }
    for i in 0..n {
        rp[i + 1] += rp[i];
    }
    let mut next = rp[..n].to_vec();
    let mut rc = vec![0u32; rp[n]];
    for j in 0..n {
        for &i in &ai[ap[j]..ap[j + 1]] {
            if i as usize != j {
                rc[next[i as usize]] = j as u32;
                next[i as usize] += 1;
            }
        }
    }
    let mut parent = vec![NONE; n];
    let mut anc = vec![NONE; n];
    for i in 0..n {
        for &k in &rc[rp[i]..rp[i + 1]] {
            let mut k = k;
            while k != NONE && (k as usize) < i {
                let up = anc[k as usize];
                anc[k as usize] = i as u32;
                if up == NONE {
                    parent[k as usize] = i as u32;
                }
                k = up;
            }
        }
    }
    parent
}

/// Depth-first postorder (iterative; trees can be n deep). Children are visited
/// in increasing index order.
fn postorder(parent: &[u32]) -> Vec<u32> {
    let n = parent.len();
    let (mut head, mut next) = (vec![NONE; n], vec![NONE; n]);
    for j in (0..n).rev() {
        if parent[j] != NONE {
            let p = parent[j] as usize;
            next[j] = head[p];
            head[p] = j as u32;
        }
    }
    let mut post = Vec::with_capacity(n);
    let mut stack = Vec::new();
    for root in 0..n {
        if parent[root] != NONE {
            continue;
        }
        stack.push(root as u32);
        while let Some(&v) = stack.last() {
            let c = head[v as usize];
            if c == NONE {
                post.push(v);
                stack.pop();
            } else {
                head[v as usize] = next[c as usize];
                stack.push(c);
            }
        }
    }
    post
}

/// Column counts of L including the diagonal (Gilbert, Ng & Peyton 1994), for a
/// matrix whose elimination tree is already postordered.
fn col_counts(parent: &[u32], ap: &[usize], ai: &[u32]) -> Vec<u32> {
    let n = parent.len();
    let mut first = vec![NONE; n];
    let mut delta = vec![0i64; n];
    for k in 0..n {
        delta[k] = (first[k] == NONE) as i64;
        let mut j = k as u32;
        while j != NONE && first[j as usize] == NONE {
            first[j as usize] = k as u32;
            j = parent[j as usize];
        }
    }
    let mut max_first = vec![-1i64; n];
    let mut prev_leaf = vec![NONE; n];
    let mut anc: Vec<u32> = (0..n as u32).collect();
    for j in 0..n {
        if parent[j] != NONE {
            delta[parent[j] as usize] -= 1;
        }
        for &i in &ai[ap[j]..ap[j + 1]] {
            let i = i as usize;
            if i == j || first[j] as i64 <= max_first[i] {
                continue;
            }
            max_first[i] = first[j] as i64;
            let prev = std::mem::replace(&mut prev_leaf[i], j as u32);
            delta[j] += 1;
            if prev != NONE {
                // least common ancestor of prev and j
                let mut q = prev;
                while q != anc[q as usize] {
                    q = anc[q as usize];
                }
                let mut s = prev;
                while s != q {
                    s = std::mem::replace(&mut anc[s as usize], q);
                }
                delta[q as usize] -= 1;
            }
        }
        if parent[j] != NONE {
            anc[j] = parent[j];
        }
    }
    for j in 0..n {
        if parent[j] != NONE {
            delta[parent[j] as usize] += delta[j];
        }
    }
    delta.into_iter().map(|d| d as u32).collect()
}

/// Maximal supernodes, optionally relaxed. Returns column boundaries.
fn supernodes(parent: &[u32], counts: &[u32], relax: Relax) -> Vec<u32> {
    let n = parent.len();
    let mut first = Vec::new();
    for j in 0..n {
        if j == 0 || parent[j - 1] != j as u32 || counts[j - 1] != counts[j] + 1 {
            first.push(j as u32);
        }
    }
    let ns = first.len();
    first.push(n as u32);
    if !relax.enabled || ns < 2 {
        return first;
    }

    // Merge supernode s with s+1 when s+1 is its parent and few zeros result.
    let mut snode_of = vec![0u32; n];
    for s in 0..ns {
        snode_of[first[s] as usize..first[s + 1] as usize].fill(s as u32);
    }
    let mut ncol: Vec<usize> = (0..ns).map(|s| (first[s + 1] - first[s]) as usize).collect();
    let mut lead: Vec<usize> = (0..ns).map(|s| counts[first[s] as usize] as usize).collect();
    let mut zeros = vec![0usize; ns];
    // A merged supernode points at the one that absorbed it.
    let mut merged: Vec<u32> = (0..ns as u32).collect();
    for s in (0..ns - 1).rev() {
        let p = parent[first[s + 1] as usize - 1];
        if p == NONE {
            continue;
        }
        let mut root = snode_of[p as usize];
        while merged[root as usize] != root {
            merged[root as usize] = merged[merged[root as usize] as usize];
            root = merged[root as usize];
        }
        if root as usize != s + 1 {
            continue;
        }
        let (c0, c1) = (ncol[s], ncol[s + 1]);
        let total = c0 + c1;
        let new_zeros = c0 * (lead[s + 1] + c0 - lead[s]);
        let all_zeros = zeros[s] + zeros[s + 1] + new_zeros;
        let size = total * (total + 1) / 2 + total * (lead[s + 1] - c1);
        let frac = all_zeros as f64 / size as f64;
        let ok = total <= relax.cols[0]
            || new_zeros == 0
            || (total <= relax.cols[1] && frac < relax.zeros[0])
            || (total <= relax.cols[2] && frac < relax.zeros[1])
            || frac < relax.zeros[2];
        if ok {
            merged[s + 1] = s as u32;
            zeros[s] = all_zeros;
            lead[s] = c0 + lead[s + 1];
            ncol[s] = total;
        }
    }
    let mut out: Vec<u32> = (0..ns).filter(|&s| merged[s] as usize == s).map(|s| first[s]).collect();
    out.push(n as u32);
    out
}
