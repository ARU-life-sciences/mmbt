//! The mmbt command.

use anyhow::{Context, Result, bail};
use clap::{Parser, Subcommand};
use mmbt::Chroms;
use mmbt::ops::colops::ColOps;
use mmbt::ops::merge::{MergeOpts, StrandMode, merge};
use mmbt::ops::sort::{SortOpts, sort};
use mmbt::parse::bed::{BedOpts, read_bed};
use mmft::io::output::Out;
use std::io::Write;
use std::path::PathBuf;

#[derive(Parser)]
#[command(name = "mmbt", version, about = "A minimal, fast interval toolkit with bedtools-identical output")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

/// Input file, output file and threads, shared by every command.
#[derive(clap::Args)]
struct Io {
    /// Input BED: plain, gzip, BGZF or zstd; `-` or nothing for stdin
    file: Option<PathBuf>,
    /// Write to this file instead of stdout (`.gz` writes BGZF)
    #[arg(long, value_name = "FILE")]
    output: Option<PathBuf>,
    /// Threads [default: $LSB_DJOB_NUMPROC, else up to 8]
    #[arg(short = 'j', long)]
    threads: Option<usize>,
}

impl Io {
    fn threads(&self) -> usize {
        self.threads.unwrap_or_else(mmbt::default_threads).max(1)
    }

    fn input(&self) -> Option<&std::path::Path> {
        self.file.as_deref().filter(|p| p.as_os_str() != "-")
    }

    fn out(&self) -> Result<Out> {
        // mmft writes to stdout for `-`
        Out::open(self.output.as_deref().unwrap_or(std::path::Path::new("-")), self.threads())
    }
}

#[derive(Subcommand)]
enum Cmd {
    /// Sort by chromosome, then start
    ///
    /// Prints what `bedtools sort -i FILE [-g GENOME] [-header]` prints,
    /// byte for byte, including the order of records with equal starts.
    Sort {
        #[command(flatten)]
        io: Io,
        /// Order chromosomes as this genome file lists them (a `.fai`, a
        /// names or `name<TAB>length` file, or a FASTA with a `.fai`)
        /// rather than by name
        #[arg(short, long, value_name = "GENOME")]
        genome: Option<PathBuf>,
        /// Print the header lines first
        #[arg(long)]
        header: bool,
    },
    /// Merge overlapping and book-ended intervals
    ///
    /// Prints what `bedtools merge -i FILE` prints with the same options,
    /// byte for byte. The input must be sorted by chromosome, then start.
    ///
    /// Examples: `mmbt merge x.bed -d 100`; `mmbt merge x.bed -c 4,5 -o
    /// collapse,mean`; `mmbt merge x.bed -s -c 6 -o distinct`.
    Merge {
        #[command(flatten)]
        io: Io,
        /// Merge intervals at most this far apart; negative: overlapping
        /// by at least this much (sizes such as 1k allowed)
        #[arg(short, long, default_value = "0", allow_hyphen_values = true, value_parser = parse_distance)]
        distance: i32,
        /// Merge each strand (column 6) on its own
        #[arg(short = 's', long, conflicts_with = "only_strand")]
        strand: bool,
        /// Merge only this strand (+ or -)
        #[arg(short = 'S', long, value_name = "+|-", allow_hyphen_values = true, value_parser = ["+", "-"])]
        only_strand: Option<String>,
        /// Columns to summarise per merged interval (comma-separated,
        /// 1-based), with -o
        #[arg(short, long, requires = "ops", value_name = "COLS")]
        columns: Option<String>,
        /// Operations on those columns: sum, mean, median, mode, antimode,
        /// min, max, absmin, absmax, stdev, sstdev, count, count_distinct,
        /// collapse, distinct, distinct_only, distinct_sort_num,
        /// distinct_sort_num_desc, concat, freqasc, freqdesc, first, last
        #[arg(short = 'o', long, requires = "columns", value_name = "OPS")]
        ops: Option<String>,
        /// Separator for list operations
        #[arg(long, default_value = ",")]
        delim: String,
        /// Significant digits for numeric results
        #[arg(long, default_value_t = 10)]
        prec: usize,
        /// Print the header lines first
        #[arg(long)]
        header: bool,
    },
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

/// A distance: an integer, optionally negative, with an optional k, m or
/// g suffix (thousands, millions, billions), within ±2^31.
fn parse_distance(s: &str) -> Result<i32, String> {
    let (neg, t) = match s.strip_prefix('-') {
        Some(t) => (true, t),
        None => (false, s),
    };
    let (digits, mult) = match t.as_bytes().last() {
        Some(b'k' | b'K') => (&t[..t.len() - 1], 1_000i64),
        Some(b'm' | b'M') => (&t[..t.len() - 1], 1_000_000),
        Some(b'g' | b'G') => (&t[..t.len() - 1], 1_000_000_000),
        _ => (t, 1),
    };
    let v: i64 = digits.parse().map_err(|_| format!("{s:?} is not a whole number (such as 100 or 1k)"))?;
    let v = v.checked_mul(mult).map(|v| if neg { -v } else { v });
    v.and_then(|v| i32::try_from(v).ok()).ok_or_else(|| format!("{s} is out of range (bedtools keeps -d in 32 bits)"))
}

fn run() -> Result<()> {
    let cli = Cli::parse();
    match cli.cmd {
        Cmd::Sort { io, genome, header } => {
            let mut out = io.out()?;
            sort(io.input(), &mut out, &SortOpts { genome, header, threads: io.threads() })?;
            out.finish().context("writing the output")?;
        }
        Cmd::Merge { io, distance, strand, only_strand, columns, ops, delim, prec, header } => {
            let strand = match (strand, only_strand.as_deref()) {
                (true, _) => StrandMode::Each,
                (false, Some("+")) => StrandMode::Plus,
                (false, Some("-")) => StrandMode::Minus,
                (false, Some(s)) => bail!("-S takes + or -, not {s}"),
                (false, None) => StrandMode::Any,
            };
            let ops = match (columns, ops) {
                (Some(c), Some(o)) => Some(ColOps::parse(&c, &o, &delim, prec)?),
                _ => None,
            };
            let mut out = io.out()?;
            merge(io.input(), &mut out, &MergeOpts { distance, strand, ops, header, threads: io.threads() })?;
            out.finish().context("writing the output")?;
        }
        Cmd::Parse { files, strand, threads } => {
            let threads = threads.unwrap_or_else(mmbt::default_threads).max(1);
            let mut out = std::io::BufWriter::new(std::io::stdout().lock());
            for f in &files {
                let mut chroms = Chroms::new();
                let bed = read_bed(Some(f), &mut chroms, BedOpts { strand, ..BedOpts::default() }, threads)?;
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
