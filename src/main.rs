mod cli;
mod common;
mod modes;
mod reader;
mod ui;
mod writer;

use anyhow::Result;
use clap::Parser;
use cli::{Cli, Mode};
use std::time::Instant;
use ui::Ui;

// Rust crate names cannot include the DNA emoji.
const APP_NAME: &str = concat!("🧬", env!("CARGO_PKG_NAME"));

fn main() {
    // Keep the Linux process name consistent even when run directly via Cargo.
    #[cfg(target_os = "linux")]
    {
        const _: () = assert!(APP_NAME.len() <= 15);
        if let Ok(name) = std::ffi::CString::new(APP_NAME) {
            let _ = rustix::thread::set_name(&name);
        }
    }
    if let Err(err) = run() {
        ui::error(format_args!("{err:#}"));
        std::process::exit(1);
    }
}

fn run() -> Result<()> {
    let mut cli = Cli::parse();
    cli.validate()?;
    if cli.threads > 0 {
        rayon::ThreadPoolBuilder::new()
            .num_threads(cli.threads)
            .build_global()?;
    }

    let start = Instant::now();
    let ui = Ui::new(cli.quiet);
    let filter = if cli.snps_only { " + SNPs" } else { "" };
    let format = match cli.mode {
        Mode::Rdf => "RDF",
        Mode::Arp => "ARP",
        Mode::Nex => "NEX",
        _ => "FASTA",
    };
    let compression = if writer::is_gzip(&cli.output) {
        ".gz"
    } else {
        ""
    };
    ui.title(
        APP_NAME,
        env!("CARGO_PKG_VERSION"),
        format_args!(
            "{}{filter}  |  {format}{compression}  |  Threads {}",
            cli.mode.label(),
            rayon::current_num_threads()
        ),
    );
    match cli.mode {
        Mode::Mtdna => modes::mtdna::run(&cli, &ui)?,
        Mode::Arp | Mode::Nex | Mode::Mtphyl => modes::fasta::run(&cli, &ui)?,
        Mode::Plink | Mode::Vcf | Mode::Microarray | Mode::Rdf => modes::run(&cli, &ui)?,
    }
    if let Some(path) = cli.mapping_out.as_ref().or(cli.fasta_out.as_ref()) {
        ui.info(format_args!(
            "{}  {}",
            if cli.mapping_out.is_some() {
                "Mapping"
            } else {
                "FASTA"
            },
            path.display()
        ));
    }
    ui.done(&cli.output, start.elapsed());
    Ok(())
}
