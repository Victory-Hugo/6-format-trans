use super::{Terminal, Ui};
use std::io::{self, Write};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{mpsc, Arc};
use std::thread;
use std::time::{Duration, Instant};

const INTERVAL: Duration = Duration::from_millis(125);
const CLEAR: &str = "\r\x1b[2K";

#[derive(Clone, Copy)]
pub(super) enum Stage {
    Read,
    Copy,
    Write(&'static str),
}

#[derive(Clone)]
struct Meter {
    stage: Stage,
    total: Option<u64>,
    count: Arc<AtomicU64>,
    start: Instant,
    term: Terminal,
}

pub struct Progress {
    meter: Meter,
    ticker: Option<(mpsc::Sender<()>, thread::JoinHandle<()>)>,
    quiet: bool,
}

impl Progress {
    pub(super) fn new(ui: &Ui, stage: Stage, total: Option<u64>) -> Self {
        let meter = Meter {
            stage,
            total,
            count: Arc::new(AtomicU64::new(0)),
            start: Instant::now(),
            term: ui.term,
        };
        let ticker = if ui.term.interactive && !ui.quiet {
            let live = meter.clone();
            let (tx, rx) = mpsc::channel();
            let handle = thread::spawn(move || loop {
                let line = live.line(columns().saturating_sub(1), false);
                let _ = write!(io::stderr().lock(), "{CLEAR}{line}");
                if rx.recv_timeout(INTERVAL) != Err(mpsc::RecvTimeoutError::Timeout) {
                    break;
                }
            });
            Some((tx, handle))
        } else {
            None
        };
        Self {
            meter,
            ticker,
            quiet: ui.quiet,
        }
    }

    /// Producers publish counts only. They never render or wait for the terminal.
    pub fn counter(&self) -> Arc<AtomicU64> {
        self.meter.count.clone()
    }

    fn stop(&mut self) {
        if let Some((tx, handle)) = self.ticker.take() {
            let _ = tx.send(());
            let _ = handle.join();
            let _ = write!(io::stderr().lock(), "{CLEAR}");
        }
    }

    /// Called only after parsing and validation, or after the writer has flushed.
    pub fn finish(mut self) {
        self.stop();
        if !self.quiet {
            let width = if self.meter.term.interactive {
                columns().saturating_sub(1)
            } else {
                120
            };
            let _ = writeln!(io::stderr().lock(), "{}", self.meter.line(width, true));
        }
    }
}

impl Drop for Progress {
    fn drop(&mut self) {
        // On errors, clear the transient line without printing a successful completion.
        self.stop();
    }
}

fn columns() -> usize {
    #[cfg(unix)]
    if let Ok(size) = rustix::termios::tcgetwinsize(io::stderr()) {
        if size.ws_col > 0 {
            return size.ws_col as usize;
        }
    }
    std::env::var("COLUMNS")
        .ok()
        .and_then(|n| n.parse().ok())
        .filter(|&n| n > 0)
        .unwrap_or(80)
}

fn clock(seconds: u64) -> String {
    if seconds >= 3600 {
        format!(
            "{:02}:{:02}:{:02}",
            seconds / 3600,
            seconds / 60 % 60,
            seconds % 60
        )
    } else {
        format!("{:02}:{:02}", seconds / 60, seconds % 60)
    }
}

fn bytes(mut size: f64) -> String {
    if size < 1024.0 {
        return format!("{size:.0} B");
    }
    for unit in ["KiB", "MiB", "GiB", "TiB", "PiB"] {
        size /= 1024.0;
        if size < 1024.0 {
            return format!("{size:.1} {unit}");
        }
    }
    format!("{:.1} EiB", size / 1024.0)
}

impl Meter {
    fn line(&self, width: usize, finished: bool) -> String {
        let done = self.count.load(Ordering::Relaxed);
        let elapsed = self.start.elapsed();
        let sec = elapsed.as_secs_f64();
        let total = self.total.filter(|&n| n >= done);
        let (label, waiting) = match self.stage {
            Stage::Read => ("1/2 READ", "check"),
            Stage::Write(_) => ("2/2 WRITE", "flush"),
            Stage::Copy => ("1/1 COPY", "flush"),
        };
        let value = |n: u64| match self.stage {
            Stage::Read | Stage::Copy => bytes(n as f64),
            Stage::Write(_) => n.to_string(),
        };
        let mut quantity = value(done);
        if let Some(n) = total {
            quantity.push_str(&format!("/{}", value(n)));
        }
        if let Stage::Write(unit) = self.stage {
            quantity.push(' ');
            quantity.push_str(unit);
        }
        let percent = match total {
            Some(n) if done == n && !finished => waiting.to_owned(),
            Some(0) => "empty".to_owned(),
            Some(n) => format!("{:>3}%", done as u128 * 100 / n as u128),
            None if finished => "done".to_owned(),
            None => {
                let frame = (elapsed.as_millis() / INTERVAL.as_millis()) as usize;
                let frames = if self.term.unicode {
                    "⠋⠙⠹⠸⠼⠴⠦⠧⠇⠏"
                } else {
                    "|/-\\"
                };
                frames
                    .chars()
                    .nth(frame % frames.chars().count())
                    .unwrap()
                    .to_string()
            }
        };
        let mut rate = String::new();
        let mut eta = String::new();
        if done > 0 && sec > 0.0 && (finished || sec >= 0.1) {
            let speed = done as f64 / sec;
            rate = match self.stage {
                Stage::Read | Stage::Copy => format!("  {}/s", bytes(speed)),
                Stage::Write(unit) => format!("  {speed:.1} {unit}/s"),
            };
            if let Some(n) = total.filter(|&n| n > done && !finished) {
                eta = format!("  ETA {}", clock(((n - done) as f64 / speed).ceil() as u64));
            }
        }
        let mut time = if finished && elapsed.as_secs() == 0 {
            format!("  {:.1} ms", sec * 1000.0)
        } else {
            format!("  {}", clock(elapsed.as_secs()))
        };
        let term = self.term;
        let fixed = 11 + percent.chars().count();
        let mut qty = format!("  {quantity}");
        let budget = width.saturating_sub(fixed + 8);
        // Keep a compact bar at smaller widths. All detail fields are ASCII.
        for field in 0..4 {
            if qty.len() + time.len() + rate.len() + eta.len() <= budget {
                break;
            }
            match field {
                0 => rate.clear(),
                1 => eta.clear(),
                2 => time.clear(),
                _ => qty.clear(),
            }
        }
        if width < fixed {
            return percent.chars().take(width).collect();
        }
        let base = fixed + qty.len() + time.len() + rate.len() + eta.len();
        let mut bar = String::new();
        if term.interactive && width >= base + 7 {
            if let Some(n) = total.filter(|&n| n > 0) {
                // Reserve room for rate and ETA so the bar stays steady as work advances.
                let reserve = match self.stage {
                    Stage::Read | Stage::Copy => 65,
                    Stage::Write(_) => 62 + 2 * n.to_string().len(),
                };
                let len = (width - base - 2).min(width.saturating_sub(reserve).clamp(10, 32));
                let full = (done as u128 * len as u128 / n as u128) as usize;
                let (left, right) = match (term.unicode, term.color) {
                    (true, true) => ("━", "━"),
                    (true, false) => ("━", "─"),
                    _ => ("=", "-"),
                };
                let blue = if term.truecolor {
                    "38;2;40;165;253"
                } else {
                    "38;5;39"
                };
                bar = format!(
                    "  {}{}",
                    term.paint(blue, left.repeat(full)),
                    term.paint("90", right.repeat(len - full))
                );
            }
        }
        let label = term.paint("1;36", format_args!("{label:>9}"));
        let pct = term.paint(if finished { "1;32" } else { "1;35" }, percent);
        format!(
            "{label}{bar}  {pct}{qty}{}{}{}",
            term.paint("36", rate),
            term.paint("90", time),
            term.paint("33", eta)
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn test_meter(done: u64, total: Option<u64>) -> Meter {
        Meter {
            stage: Stage::Read,
            total,
            count: Arc::new(AtomicU64::new(done)),
            start: Instant::now() - Duration::from_secs(2),
            term: Terminal {
                interactive: true,
                color: false,
                unicode: true,
                truecolor: false,
            },
        }
    }

    #[test]
    fn measured_progress_fits_resized_terminals() {
        let mut meter = test_meter(1024, Some(4096));
        for width in 0..140 {
            assert!(meter.line(width, false).chars().count() <= width);
        }
        let line = meter.line(110, false);
        for part in ["━", "─", "25%", "1.0 KiB/4.0 KiB", "B/s", "ETA"] {
            assert!(line.contains(part), "{line}");
        }
        meter.term.unicode = false;
        assert!(meter.line(110, false).is_ascii());
        meter.term.truecolor = true;
        meter.term.color = true;
        assert!(meter.line(110, false).contains("38;2;40;165;253"));
    }

    #[test]
    fn unknown_total_and_zero_speed_have_no_eta() {
        for meter in [
            test_meter(12, None),
            test_meter(0, Some(200)),
            test_meter(0, Some(0)),
        ] {
            let line = meter.line(120, false);
            assert!(!line.contains("ETA"));
            assert!(!line.contains("100%"));
        }
        assert!(test_meter(0, Some(0)).line(100, true).contains("empty"));
    }

    #[test]
    fn completion_waits_for_validation_and_flush() {
        let mut meter = test_meter(23, Some(23));
        assert!(meter.line(100, false).contains("check"));
        meter.stage = Stage::Write("samples");
        assert!(meter.line(100, false).contains("flush"));
        let line = meter.line(100, true);
        assert!(line.contains("100%") && line.contains("23/23 samples"));
        assert!(!line.contains("ETA"));
    }
}
