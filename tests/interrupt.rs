//! Separate test binary: the interrupt hook is process-wide.
use selinv::*;
use std::sync::atomic::{AtomicBool, Ordering::Relaxed};

static STOP: AtomicBool = AtomicBool::new(false);

#[test]
fn interrupt_hook_stops_long_runs() {
    assert!(set_interrupt_hook(|| STOP.load(Relaxed)));
    let a = gen::laplace3d(35, 35, 35, 0.01);
    // One dense block: must be stopped from within.
    let n = 4000u32;
    let t: Vec<_> = (0..n).flat_map(|j| (j..n).map(move |i| (i, j, if i == j { 2.0 * n as f64 } else { 1.0 }))).collect();
    let dense = SymCsc::from_lower_triplets(n as usize, &t);
    let small = gen::laplace2d(30, 30, 0.01);
    for threads in [1, 4] {
        let o = Options { threads, ..Default::default() };
        STOP.store(false, Relaxed);
        assert!(selected_inverse(&a, &o).is_ok());
        STOP.store(true, Relaxed);
        assert!(matches!(selected_inverse(&a, &o), Err(Error::Interrupted)));
        STOP.store(false, Relaxed);
        let o2 = Options { ordering: Ordering::Natural, ..o.clone() };
        let t0 = std::time::Instant::now();
        assert!(selected_inverse(&dense, &o2).is_ok());
        let full = t0.elapsed();
        STOP.store(true, Relaxed);
        let t0 = std::time::Instant::now();
        assert!(matches!(selected_inverse(&dense, &o2), Err(Error::Interrupted)));
        println!("dense block, {threads} threads: full {full:.2?}, stopped after {:.2?}", t0.elapsed());
        let o3 = Options { method: Method::Ldlt, ..o2.clone() };
        let t0 = std::time::Instant::now();
        assert!(matches!(selected_inverse(&dense, &o3), Err(Error::Interrupted)));
        println!("same block, LDL': stopped after {:.2?}", t0.elapsed());
        // The left-looking variant has its own scheduler.
        let o4 = Options { kernel: Kernel::LeftLooking, ..o.clone() };
        assert!(matches!(selected_inverse(&a, &o4), Err(Error::Interrupted)));
        STOP.store(false, Relaxed);
        for _ in 0..5 {
            assert!(selected_inverse(&a, &o4).is_ok()); // large enough to split products
        }
        assert!(selected_inverse(&small, &o).is_ok());
    }
}
