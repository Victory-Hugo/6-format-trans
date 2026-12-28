//! Shared command-line presentation. Only the renderer writes during a live stage.

mod progress;
pub use progress::Progress;

use clap::builder::styling::{AnsiColor, Styles};
use clap::ColorChoice;
use std::env;
use std::fmt::Display;
use std::io::{self, IsTerminal, Write};
use std::path::Path;
use std::time::Duration;

pub const fn styles() -> Styles {
    use AnsiColor::*;
    Styles::styled()
        .usage(Yellow.on_default().bold())
        .header(Cyan.on_default().bold())
        .literal(Green.on_default())
        .placeholder(Magenta.on_default())
        .context_value(Cyan.on_default())
        .error(Red.on_default().bold())
}

pub fn color_choice() -> ColorChoice {
    if env::var("TERM").as_deref() == Ok("dumb")
        || env::var_os("NO_COLOR").is_some_and(|s| !s.is_empty())
    {
        ColorChoice::Never
    } else {
        ColorChoice::Auto
    }
}

fn utf8() -> bool {
    ["LC_ALL", "LC_CTYPE", "LANG"]
        .iter()
        .find_map(|key| env::var(key).ok().filter(|s| !s.is_empty()))
        .is_some_and(|s| s.to_ascii_lowercase().replace('-', "").contains("utf8"))
}

pub fn heading(tool: &str, version: &str, description: &str) -> String {
    let styles = styles();
    let title = styles.get_header();
    let version_color = styles.get_placeholder();
    format!("{title}{tool}{title:#} {version_color}v{version}{version_color:#}\n{description}")
}

pub fn usage(tool: &str) -> String {
    let styles = styles();
    let literal = styles.get_literal();
    let value = styles.get_placeholder();
    format!(
        "{literal}{tool}{literal:#} [选项] {literal}--input{literal:#} {value}<FILE>{value:#} {literal}--output{literal:#} {value}<FILE>{value:#}"
    )
}

/// The clap default template with a Chinese usage heading.
pub fn help_template() -> String {
    let styles = styles();
    let title = styles.get_usage();
    format!("{{about-with-newline}}\n{title}用法:{title:#} {{usage}}\n\n{{all-args}}{{after-help}}")
}

pub fn examples(tool: &str, examples: &[(&str, &[&str])]) -> String {
    let styles = styles();
    let header = styles.get_header();
    let literal = styles.get_literal();
    let mut result = format!("{header}常用示例{header:#}");
    let group = styles.get_usage();
    for &(title, commands) in examples {
        result.push_str(&format!("\n\n  {group}{title}{group:#}"));
        for args in commands {
            result.push_str(&format!("\n    {literal}{tool}{literal:#} {args}"));
        }
    }
    result
}

#[derive(Clone, Copy)]
struct Terminal {
    interactive: bool,
    color: bool,
    unicode: bool,
    truecolor: bool,
}

impl Terminal {
    fn stderr() -> Self {
        let interactive = io::stderr().is_terminal() && env::var("TERM").as_deref() != Ok("dumb");
        Self {
            interactive,
            color: interactive && color_choice() != ColorChoice::Never,
            unicode: utf8(),
            truecolor: matches!(env::var("COLORTERM").as_deref(), Ok("truecolor" | "24bit")),
        }
    }

    fn paint(self, code: &str, value: impl Display) -> String {
        let value = value.to_string();
        if self.color && !value.is_empty() {
            return format!("\x1b[{code}m{value}\x1b[0m");
        }
        value
    }

    fn log(self, code: &str, tag: &str, msg: impl Display) {
        let _ = writeln!(
            io::stderr().lock(),
            "{}  {msg}",
            self.paint(code, format_args!("{tag:>6}"))
        );
    }
}

pub fn error(err: impl Display) {
    Terminal::stderr().log("1;31", "ERROR", err);
}

pub struct Ui {
    term: Terminal,
    quiet: bool,
}

impl Ui {
    pub fn new(quiet: bool) -> Self {
        let term = Terminal::stderr();
        if term.interactive && !quiet {
            handle_interrupt();
        }
        Self { term, quiet }
    }

    pub fn title(&self, tool: &str, version: &str, details: impl Display) {
        if !self.quiet {
            let _ = writeln!(
                io::stderr().lock(),
                "{} {}  {}  {details}",
                self.term.paint("1;36", tool),
                self.term.paint("35", format_args!("v{version}")),
                self.term
                    .paint("90", if self.term.unicode { "│" } else { "|" })
            );
        }
    }

    pub fn info(&self, msg: impl Display) {
        if !self.quiet {
            self.term.log("32", "INFO", msg);
        }
    }

    pub fn warn(&self, msg: impl Display) {
        if !self.quiet {
            self.term.log("1;33", "WARN", msg);
        }
    }

    pub fn read(&self, path: &Path) -> Progress {
        self.input(path, progress::Stage::Read)
    }

    pub fn copy(&self, path: &Path) -> Progress {
        self.input(path, progress::Stage::Copy)
    }

    fn input(&self, path: &Path, stage: progress::Stage) -> Progress {
        let size = path
            .metadata()
            .ok()
            .filter(|m| m.is_file() && m.len() > 0)
            .map(|m| m.len());
        self.info(format_args!("Input  {}", path.display()));
        Progress::new(self, stage, size)
    }

    pub fn write(&self, samples: usize) -> Progress {
        Progress::new(
            self,
            progress::Stage::Write("samples"),
            Some(samples as u64),
        )
    }

    pub fn write_rows(&self, rows: usize) -> Progress {
        Progress::new(self, progress::Stage::Write("rows"), Some(rows as u64))
    }

    pub fn done(&self, path: &Path, elapsed: Duration) {
        if !self.quiet {
            self.term.log(
                "1;32",
                "DONE",
                format_args!(
                    "Output {}  ({:.2} s)",
                    path.display(),
                    elapsed.as_secs_f64()
                ),
            );
        }
    }
}

// A normal thread can safely clear the live line and restore the default SIGINT exit.
#[cfg(unix)]
fn handle_interrupt() {
    use signal_hook::{consts::SIGINT, iterator::Signals, low_level};
    if let Ok(mut signals) = Signals::new([SIGINT]) {
        std::thread::spawn(move || {
            if let Some(sig) = signals.forever().next() {
                let mut stderr = io::stderr().lock();
                let _ = writeln!(stderr, "\r\x1b[2K  STOP  Interrupted");
                let _ = low_level::emulate_default_handler(sig);
                std::process::exit(128 + sig);
            }
        });
    }
}

#[cfg(not(unix))]
fn handle_interrupt() {}
