//! Entries of inv(A) at positions chosen by the caller.
//!
//! Positions in the pattern of L come out of the selected inversion for free. For the
//! others there are two routes, and the one with the lower estimated cost is taken:
//! add them to the pattern of A as explicit zeros (cheap for a few positions, but
//! each can cause fill), or solve for the columns of inv(A) that contain them.

use crate::numeric::physical_memory;
use crate::sched::check_interrupt;
use crate::{checked_inverse, Error, Options, Ordering, SelectedInverse, SymCsc, Symbolic};
use std::collections::HashMap;

/// How positions outside the pattern of L were obtained.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strategy {
    /// There were none.
    InPattern,
    /// Added to the pattern of A.
    Augment,
    /// Solved for this many columns.
    Solve(usize),
}

/// `inv(A)[i, j]` for every `(i, j)` in `at` (0-based, any order, duplicates and both
/// triangles allowed), in the same order. All positions are checked before any
/// numerical work. `strategy` overrides the automatic choice (for tests and
/// benchmarks); the number in `Solve` is ignored on input.
pub fn selected_entries(
    a: &SymCsc,
    at: &[(u32, u32)],
    opts: &Options,
    strategy: Option<Strategy>,
) -> Result<(Vec<f64>, SelectedInverse, Strategy), Error> {
    let n = a.n();
    if let Some(k) = at.iter().position(|&(i, j)| i.max(j) as usize >= n) {
        return Err(Error::InvalidInput(format!("requested position {} is outside the matrix", k + 1)));
    }
    let sym = Symbolic::analyze_threaded(a, &opts.ordering, opts.relax, opts.threads)?;
    let mut missing: Vec<(u32, u32)> =
        at.iter().map(|&(i, j)| (i.max(j), i.min(j))).filter(|&(i, j)| sym.position(i as usize, j as usize).is_none()).collect();
    missing.sort_unstable();
    missing.dedup();
    if missing.is_empty() {
        let z = checked_inverse(a, sym, opts, |_| Ok(()))?;
        let v = at.iter().map(|&(i, j)| z.get(i as usize, j as usize).unwrap()).collect();
        return Ok((v, z, Strategy::InPattern));
    }

    let columns = cover(&missing);
    let by_solving = columns.len() as f64 * solve_seconds(&sym);
    let analysis = 1.7e-7 * a.n() as f64; // of the second pattern
    let augmented = match strategy {
        Some(Strategy::Solve(_)) => None,
        Some(_) => Some(augment(a, &sym, at, opts)?),
        // Not even worth analyzing the alternative.
        None if by_solving < analysis => None,
        None => Some(augment(a, &sym, at, opts)?).filter(|(_, s)| {
            s.nnz_stored() < physical_memory() / 32 && seconds(s) + analysis < seconds(&sym) + by_solving
        }),
    };
    if let Some((b, sym)) = augmented {
        match checked_inverse(&b, sym, opts, |_| Ok(())) {
            Ok(z) => {
                let v = at.iter().map(|&(i, j)| z.get(i as usize, j as usize).unwrap()).collect();
                return Ok((v, z, Strategy::Augment));
            }
            // The larger pattern may meet a bad pivot (indefinite A) or not fit in memory
            // where A itself is fine; the outcome must not depend on the positions.
            Err(e) if strategy.is_some() || e == Error::Interrupted => return Err(e),
            Err(_) => {}
        }
    }

    // For each solved column, the places in the output it provides.
    let slot: HashMap<u32, usize> = columns.iter().enumerate().map(|(k, &c)| (c, k)).collect();
    let mut wanted: Vec<Vec<(u32, usize)>> = vec![Vec::new(); columns.len()];
    for (k, &(i, j)) in at.iter().enumerate() {
        if sym.position(i as usize, j as usize).is_none() {
            match slot.get(&j) {
                Some(&c) => wanted[c].push((i, k)),
                None => wanted[slot[&i]].push((j, k)),
            }
        }
    }
    let mut v = vec![0.0; at.len()];
    let z = checked_inverse(a, sym, opts, |f| {
        let threads = opts.threads.clamp(1, std::thread::available_parallelism().map_or(1, |p| p.get()));
        let jobs: Vec<_> = columns.iter().zip(&wanted).collect();
        for batch in jobs.chunks(threads) {
            check_interrupt()?;
            let solve = |&(&c, places): &(&u32, &Vec<(u32, usize)>)| -> Vec<(usize, f64)> {
                let x = f.inverse_column(a, c as usize);
                places.iter().map(|&(r, k)| (k, x[r as usize])).collect()
            };
            let results: Vec<Vec<(usize, f64)>> = if batch.len() == 1 {
                vec![solve(&batch[0])]
            } else {
                std::thread::scope(|t| {
                    let running: Vec<_> = batch.iter().map(|job| t.spawn(|| solve(job))).collect();
                    running.into_iter().map(|h| h.join().expect("solve failed")).collect()
                })
            };
            for (k, x) in results.into_iter().flatten() {
                v[k] = x;
            }
        }
        Ok(())
    })?;
    for (v, &(i, j)) in v.iter_mut().zip(at) {
        if let Some(q) = z.get(i as usize, j as usize) {
            *v = q;
        }
    }
    Ok((v, z, Strategy::Solve(columns.len())))
}

/// A small set of columns such that every pair has an index in it: each pair goes to
/// its more frequently requested index.
fn cover(pairs: &[(u32, u32)]) -> Vec<u32> {
    let mut count: HashMap<u32, u32> = HashMap::new();
    for &(i, j) in pairs {
        *count.entry(i).or_default() += 1;
        *count.entry(j).or_default() += 1;
    }
    let mut columns: Vec<u32> = pairs.iter().map(|&(i, j)| if count[&i] > count[&j] { i } else { j }).collect();
    columns.sort_unstable();
    columns.dedup();
    columns
}

/// A with all of `extra` in its pattern (not only the positions missing from L: under
/// a new ordering, others may drop out of L).
fn augment(a: &SymCsc, base: &Symbolic, extra: &[(u32, u32)], opts: &Options) -> Result<(SymCsc, Symbolic), Error> {
    let mut t: Vec<(u32, u32, f64)> = Vec::with_capacity(a.nnz_lower() + extra.len());
    for j in 0..a.n() {
        for q in a.colptr()[j]..a.colptr()[j + 1] {
            t.push((a.rowidx()[q], j as u32, a.values()[q]));
        }
    }
    t.extend(extra.iter().map(|&(i, j)| (i.max(j), i.min(j), 0.0)));
    let b = SymCsc::from_lower_triplets(a.n(), &t);
    // Ordering can cost more than everything else, so keep the one we have if it still fits.
    let mut sym = Symbolic::analyze(&b, &Ordering::Given(base.perm().to_vec()), opts.relax)?;
    if !matches!(opts.ordering, Ordering::Given(_) | Ordering::Natural) && seconds(&sym) > 1.5 * seconds(base) {
        let fresh = Symbolic::analyze_threaded(&b, &opts.ordering, opts.relax, opts.threads)?;
        if seconds(&fresh) < seconds(&sym) {
            sym = fresh;
        }
    }
    Ok((b, sym))
}

/// Rough costs, fitted to an Apple M5. Only their ratio matters, and only for speed.
fn seconds(s: &Symbolic) -> f64 {
    (s.factor_flops() + s.inverse_flops()) / 1.5e11 + s.nnz_stored() as f64 * 5e-9
}
fn solve_seconds(s: &Symbolic) -> f64 {
    s.nnz_stored() as f64 * 1.5e-9 + s.n() as f64 * 1e-8
}
