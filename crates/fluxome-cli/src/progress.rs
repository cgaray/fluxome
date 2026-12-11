//! A line on stderr, in a terminal, showing how far a long analysis has
//! come: from a second into the run until the first output is written.

use std::io::Write;
use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use crate::style::Style;

const CLEAR: &str = "\r\x1b[2K";

pub struct Progress {
    /// Whether the line is on screen; held while drawing or clearing it.
    shown: Mutex<bool>,
    stopped: AtomicBool,
}

impl Progress {
    pub fn start(style: Style) -> Arc<Progress> {
        let p = Arc::new(Progress { shown: Mutex::new(false), stopped: AtomicBool::new(false) });
        let q = Arc::clone(&p);
        let started = Instant::now();
        std::thread::spawn(move || {
            while !q.stopped.load(Relaxed) {
                std::thread::sleep(Duration::from_millis(100));
                if started.elapsed() < Duration::from_secs(1) {
                    continue;
                }
                let line = match fluxome::progress::get() {
                    Some((done, total)) if total > 0 => {
                        Some(style.dim(&format!("  {done} of {total} ({}%)", 100 * done / total)))
                    }
                    _ => None,
                };
                let mut shown = q.shown.lock().unwrap_or_else(|e| e.into_inner());
                if q.stopped.load(Relaxed) {
                    break;
                }
                match &line {
                    Some(line) => eprint!("{CLEAR}{line}"),
                    None if *shown => eprint!("{CLEAR}"),
                    None => continue,
                }
                let _ = std::io::stderr().flush();
                *shown = line.is_some();
            }
        });
        p
    }

    /// Clears the line for good.
    pub fn stop(&self) {
        let mut shown = self.shown.lock().unwrap_or_else(|e| e.into_inner());
        self.stopped.store(true, Relaxed);
        if *shown {
            eprint!("{CLEAR}");
            *shown = false;
        }
    }
}

/// A writer that stops the progress line before its first write.
pub struct Quiet<W> {
    pub w: W,
    pub progress: Option<Arc<Progress>>,
}

impl<W: Write> Write for Quiet<W> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        if let Some(p) = self.progress.take() {
            p.stop();
        }
        self.w.write(buf)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.w.flush()
    }
}
