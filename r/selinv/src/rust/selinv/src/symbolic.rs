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
/// How many zeros are acceptable depends on the number of columns, an idea of CHOLMOD
/// (Chen, Davis, Hager & Rajamanickam 2008); the limits were tuned for selected inversion.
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
        let place = postorder(&parent0);
        let mut perm = vec![0u32; n];
        let mut parent = vec![NONE; n];
        for (old, &new) in place.iter().enumerate() {
            perm[new as usize] = base[old];
            if parent0[old] != NONE {
                parent[new as usize] = place[parent0[old] as usize];
            }
        }
        let iperm = invert(&perm);
        let (ap, ai, amap) = permute_lower(a, &iperm);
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

/// Disjoint sets of columns. Every set is a subtree of the elimination tree and is
/// represented by its topmost column so far.
struct Subtrees(Vec<u32>);

impl Subtrees {
    fn singletons(n: usize) -> Self {
        Subtrees((0..n as u32).collect())
    }
    /// Topmost column of v's set. Paths are halved on the way.
    fn top(&mut self, mut v: u32) -> u32 {
        loop {
            let up = self.0[v as usize];
            if up == v {
                return v;
            }
            let up2 = self.0[up as usize];
            self.0[v as usize] = up2;
            v = up2;
        }
    }
    /// Put the set whose top is `v` below `parent`.
    fn attach(&mut self, v: u32, parent: u32) {
        self.0[v as usize] = parent;
    }
}

/// Elimination tree of the lower triangle (Liu 1990): the parent of a subtree is the first
/// later row that has an entry in one of its columns.
fn etree(n: usize, ap: &[usize], ai: &[u32]) -> Vec<u32> {
    // Entries sorted by row: the columns of row i end up in cols[start[i]..start[i + 1]].
    let mut start = vec![0usize; n + 1];
    for &i in ai {
        start[i as usize] += 1;
    }
    let mut sum = 0;
    for s in &mut start {
        sum += *s;
        *s = sum; // the end of the row; filling from behind turns it into the start
    }
    let mut cols = vec![0u32; ai.len()];
    for j in (0..n).rev() {
        for &i in &ai[ap[j]..ap[j + 1]] {
            let end = &mut start[i as usize];
            *end -= 1;
            cols[*end] = j as u32;
        }
    }
    let mut parent = vec![NONE; n];
    let mut sets = Subtrees::singletons(n);
    for row in 0..n as u32 {
        for &j in &cols[start[row as usize]..start[row as usize + 1]] {
            let top = sets.top(j);
            if top != row {
                parent[top as usize] = row;
                sets.attach(top, row);
            }
        }
    }
    parent
}

/// Position of every column in a postorder of the tree, siblings in increasing order.
/// A subtree of k columns takes k consecutive positions with its root at the end, so two
/// passes over the subtree sizes are enough and no traversal is needed.
fn postorder(parent: &[u32]) -> Vec<u32> {
    let n = parent.len();
    let size = subtree_sizes(parent);
    let mut place = vec![0u32; n];
    // Positions not yet given away: below each column, `free` counts from the end.
    let mut free = vec![0u32; n];
    let mut free_roots = n as u32;
    // Parents have larger indices, so they are placed before their children.
    for j in (0..n).rev() {
        let end = match parent[j] {
            NONE => &mut free_roots,
            p => &mut free[p as usize],
        };
        let last = *end - 1;
        *end -= size[j];
        place[j] = last;
        free[j] = last;
    }
    place
}

/// Number of columns in the subtree below and including each column.
fn subtree_sizes(parent: &[u32]) -> Vec<u32> {
    let mut size = vec![1u32; parent.len()];
    for (j, &p) in parent.iter().enumerate() {
        if p != NONE {
            size[p as usize] += size[j];
        }
    }
    size
}

/// Column counts of L including the diagonal, for a postordered elimination tree.
///
/// L has an entry in row i of column j if j lies in the i-th *row subtree*: the paths from
/// the columns of row i of A up to i. Gilbert, Ng & Peyton (1994) count these subtrees all
/// at once. Each gets weights whose sum over the descendants of j is 1 if j belongs to it
/// and 0 otherwise: +1 at its leaves, -1 where the path from the next leaf joins, and -1 at
/// the parent of i, above which it ends. The counts are the sums of all weights.
fn col_counts(parent: &[u32], ap: &[usize], ai: &[u32]) -> Vec<u32> {
    let n = parent.len();
    let size = subtree_sizes(parent);
    let mut weight = vec![0i64; n];
    // The last column seen with an entry in row i. Column j is a new leaf of row i if that
    // one is not a descendant of j, that is, comes before the first descendant.
    let mut seen = vec![NONE; n];
    let mut sets = Subtrees::singletons(n);
    for j in 0..n {
        let first = j as u32 + 1 - size[j];
        let mut visit = |i: usize| {
            let before = std::mem::replace(&mut seen[i], j as u32);
            if before == NONE {
                weight[j] += 1;
            } else if before < first {
                weight[j] += 1;
                // All columns before j hang below their parents by now, so the top is the
                // first ancestor of `before` that is not before j: where the paths join.
                weight[sets.top(before) as usize] -= 1;
            }
        };
        visit(j); // the diagonal counts even if A does not store it
        for &i in &ai[ap[j]..ap[j + 1]] {
            if i as usize != j {
                visit(i as usize);
            }
        }
        if parent[j] != NONE {
            weight[parent[j] as usize] -= 1;
            sets.attach(j as u32, parent[j]);
        }
    }
    for j in 0..n {
        if parent[j] != NONE {
            weight[parent[j] as usize] += weight[j];
        }
    }
    weight.into_iter().map(|w| w as u32).collect()
}

/// Consecutive columns stored as one dense trapezoid.
#[derive(Clone, Copy)]
struct Group {
    begin: usize,
    end: usize,
    /// Rows below the last column.
    below: usize,
    /// Entries of L in these columns.
    nonzeros: usize,
}

impl Group {
    fn width(&self) -> usize {
        self.end - self.begin
    }
    fn stored(&self) -> usize {
        self.width() * (self.width() + 1) / 2 + self.width() * self.below
    }
    fn zeros(&self) -> usize {
        self.stored() - self.nonzeros
    }
}

impl Relax {
    /// Largest acceptable share of zeros in a group of `width` columns.
    fn limit(&self, width: usize) -> f64 {
        match self.cols.iter().position(|&c| width <= c) {
            Some(0) => f64::INFINITY,
            Some(k) => self.zeros[k - 1],
            None => self.zeros[2],
        }
    }
}

/// Maximal supernodes, optionally relaxed. Returns column boundaries.
fn supernodes(parent: &[u32], counts: &[u32], relax: Relax) -> Vec<u32> {
    let n = parent.len();
    // Column j continues the supernode of j - 1 if it is its parent and has the same rows.
    let continues = |j: usize| parent[j - 1] == j as u32 && counts[j - 1] == counts[j] + 1;
    let mut bounds = vec![n as u32]; // from the last to the first
    let mut right: Option<Group> = None; // the group that starts where the next one ends
    let (mut end, mut nonzeros) = (n, 0);
    for j in (0..n).rev() {
        nonzeros += counts[j] as usize;
        if j > 0 && continues(j) {
            continue;
        }
        let own = Group { begin: j, end, below: counts[end - 1] as usize - 1, nonzeros };
        (end, nonzeros) = (j, 0);
        // The rows of `own` lie in the group of its parent or below it. If that is the
        // group on the right, both fit into one trapezoid with the rows of the right one.
        let merged = right.filter(|r| relax.enabled && (parent[own.end - 1] as usize) < r.end).and_then(|r| {
            let both = Group { begin: own.begin, end: r.end, below: r.below, nonzeros: own.nonzeros + r.nonzeros };
            let free = both.zeros() == r.zeros();
            (free || (both.zeros() as f64) < relax.limit(both.width()) * both.stored() as f64).then_some(both)
        });
        if merged.is_some() {
            bounds.pop();
        }
        bounds.push(j as u32);
        right = Some(merged.unwrap_or(own));
    }
    bounds.reverse();
    bounds
}
