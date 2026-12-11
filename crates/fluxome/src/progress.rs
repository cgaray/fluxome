//! How far the running analysis has come, for a progress display: [`get`]
//! gives the steps done and the total of its current stage, such as the
//! LPs of a deletion scan or the samples of a sampler.
//!
//! One count serves the whole process: while one stage runs, stages that
//! start inside it or beside it (on another thread) are not counted.

use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering::Relaxed};

static RUNNING: AtomicBool = AtomicBool::new(false);
static DONE: AtomicUsize = AtomicUsize::new(0);
static TOTAL: AtomicUsize = AtomicUsize::new(0);

/// Steps done and the total of the stage running now, or `None` between
/// stages.
pub fn get() -> Option<(usize, usize)> {
    if !RUNNING.load(Relaxed) {
        return None;
    }
    let total = TOTAL.load(Relaxed);
    Some((DONE.load(Relaxed).min(total), total))
}

/// A stage of `total` steps, counted if no other stage is.
pub(crate) struct Stage {
    counted: bool,
}

pub(crate) fn stage(total: usize) -> Stage {
    let counted = RUNNING.compare_exchange(false, true, Relaxed, Relaxed).is_ok();
    if counted {
        DONE.store(0, Relaxed);
        TOTAL.store(total, Relaxed);
    }
    Stage { counted }
}

impl Stage {
    pub(crate) fn step(&self) {
        if self.counted {
            DONE.fetch_add(1, Relaxed);
        }
    }
}

impl Drop for Stage {
    fn drop(&mut self) {
        if self.counted {
            RUNNING.store(false, Relaxed);
        }
    }
}
