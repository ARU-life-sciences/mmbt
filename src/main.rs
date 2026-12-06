//! The mmbt command.

use anyhow::Result;
use clap::{Parser, Subcommand};
use mmbt::Chroms;
use mmbt::parse::bed::{BedOpts, read_bed};
use std::io::Write;
use std::path::PathBuf;

#[derive(Parser)]
#[command(name = "mmbt", version, about = "A minimal, fast interval toolkit with bedtools-identical output")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Parse BED files and print what was read (a check, and the parsing
    /// benchmark): file, records, chromosomes, columns, lines with leading
    /// zeros, total bases
    #[command(hide = true)]
    Parse {
        /// BED files (- for stdin)
        #[arg(required = true)]
        files: Vec<PathBuf>,
        /// Parse column 6 as the strand too
        #[arg(short, long)]
        strand: bool,
        /// Threads [default: $LSB_DJOB_NUMPROC, else up to 8]
        #[arg(short = 'j', long)]
        threads: Option<usize>,
    },
}

fn run() -> Result<()> {
    let cli = Cli::parse();
    match cli.cmd {
        Cmd::Parse { files, strand, threads } => {
            let threads = threads.unwrap_or_else(mmbt::default_threads).max(1);
            let mut out = std::io::BufWriter::new(std::io::stdout().lock());
            for f in &files {
                let mut chroms = Chroms::new();
                let bed = read_bed(Some(f), &mut chroms, BedOpts { strand }, threads)?;
                let renumbered = bed.recs.iter().filter(|r| r.renumber()).count();
                let bases: u64 = bed.recs.iter().map(|r| r.bases()).sum();
                writeln!(
                    out,
                    "{}\t{}\t{}\t{}\t{}\t{}",
                    bed.name,
                    bed.recs.len(),
                    chroms.len(),
                    bed.ncols,
                    renumbered,
                    bases
                )?;
            }
            out.flush()?;
        }
    }
    Ok(())
}

fn main() {
    if let Err(e) = run() {
        // a closed pipe (`| head`) ends the output quietly
        if e
            .chain()
            .any(|c| c.downcast_ref::<std::io::Error>().is_some_and(|io| io.kind() == std::io::ErrorKind::BrokenPipe))
        {
            std::process::exit(0);
        }
        eprintln!("mmbt: {e:#}");
        std::process::exit(1);
    }
}
