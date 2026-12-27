//! How the interrupt hook is used. A separate test binary: the hook is process-wide.
use selinv::*;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering::SeqCst};
use std::sync::Mutex;
use std::time::{Duration, Instant};

static CALLS: AtomicU64 = AtomicU64::new(0);
/// When the user presses Ctrl-C; taken by the first call after that.
static FIRE_AT: Mutex<Option<Instant>> = Mutex::new(None);
static NESTED: AtomicBool = AtomicBool::new(false);

fn hook() -> bool {
    if NESTED.swap(false, SeqCst) {
        // A host may run event handlers here, and these may use this crate.
        assert!(selected_inverse(&gen::laplace3d(12, 12, 12, 0.1), &Options::default()).is_ok());
        NESTED.store(true, SeqCst);
    }
    // Like R, reports an interrupt once only.
    CALLS.fetch_add(1, SeqCst);
    FIRE_AT.lock().unwrap().take_if(|t| *t <= Instant::now()).is_some()
}

#[test]
fn hook_may_reenter_and_fires_once() {
    assert!(set_interrupt_hook(hook));

    NESTED.store(true, SeqCst);
    let a = gen::laplace3d(35, 35, 35, 0.1);
    for threads in [1, 4] {
        CALLS.store(0, SeqCst);
        for _ in 0..3 {
            assert!(selected_inverse(&a, &Options { threads, ..Default::default() }).is_ok());
        }
        assert!(CALLS.load(SeqCst) > 0);
    }
    NESTED.store(false, SeqCst);

    // The first block is not positive definite, which is found while the second one is
    // still being factorized. An interrupt in between must not get lost.
    let mut t = Vec::new();
    let mut start = 0u32;
    for n in [1500u32, 3500] {
        for j in 0..n {
            for i in j..n {
                let diagonal = if n == 1500 && j == n - 1 { -1.0 } else { 2.0 * n as f64 };
                t.push((start + i, start + j, if i == j { diagonal } else { 1.0 }));
            }
        }
        start += n;
    }
    let a = SymCsc::from_lower_triplets(start as usize, &t);
    for threads in [1, 4] {
        for ms in (20..=140).step_by(10) {
            *FIRE_AT.lock().unwrap() = Some(Instant::now() + Duration::from_millis(ms));
            let r = selected_inverse(&a, &Options { threads, ordering: Ordering::Natural, ..Default::default() });
            let delivered = FIRE_AT.lock().unwrap().take().is_none();
            assert!(!delivered || matches!(r, Err(Error::Interrupted)), "interrupt after {ms} ms lost, {threads} threads");
        }
    }
}
