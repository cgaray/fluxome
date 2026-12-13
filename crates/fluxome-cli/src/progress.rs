//! Show progress on a terminal until the first output or the end of the command.
use std::io::{IsTerminal, Write};
use std::sync::mpsc::{self, RecvTimeoutError};
use std::thread::{self, JoinHandle};
use std::time::Duration;

use indicatif::{ProgressBar, ProgressStyle};

use crate::style::Style;

pub struct Quiet<W> {
    w: W,
    worker: Option<(mpsc::Sender<()>, JoinHandle<()>)>,
}

impl<W> Quiet<W> {
    pub fn new(w: W, style: Style) -> Self {
        let worker = std::io::stderr().is_terminal().then(|| {
            let (stop, rx) = mpsc::channel();
            let handle = thread::spawn(move || {
                let mut delay = Duration::from_secs(1);
                let mut bar: Option<ProgressBar> = None;
                while rx.recv_timeout(delay) == Err(RecvTimeoutError::Timeout) {
                    delay = Duration::from_millis(100);
                    if let Some((done, total)) = fluxome::progress::get().filter(|&(_, total)| total > 0) {
                        let p = bar.get_or_insert_with(|| {
                            ProgressBar::new_spinner().with_style(ProgressStyle::with_template("{msg}").unwrap())
                        });
                        p.set_message(style.dim(&format!("  {done} of {total} ({}%)", 100 * done / total)));
                    } else {
                        // Indicatif clears the line when the last handle drops.
                        bar = None;
                    }
                }
            });
            (stop, handle)
        });
        Self { w, worker }
    }

    pub fn stop(&mut self) {
        if let Some((stop, handle)) = self.worker.take() {
            drop(stop);
            let _ = handle.join();
        }
    }
}

impl<W: Write> Write for Quiet<W> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.stop();
        self.w.write(buf)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.w.flush()
    }
}
