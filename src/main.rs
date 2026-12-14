//! The mmbt command.

mod bedtools_args;

use anyhow::{Context, Result, bail};
use clap::{Parser, Subcommand};
use mmbt::Chroms;
use mmbt::{BedOpts, ColOps, IntersectOpts, MergeOpts, Mode, Out, SortOpts, StrandMode, StrandRule, intersect, merge, read_bed, sort};
use mmio::log::{fmt, step};
use std::io::Write;
use std::path::PathBuf;

/// What `mmbt --help` adds below the commands: the conventions, and
/// bedtools' command lines beside mmbt's.
const AFTER_HELP: &str = "\
Inputs are BED files (0-based, half-open), plain, gzip, BGZF or zstd; `-` reads stdin. Output goes
to stdout, or to --output FILE (`.gz` writes BGZF). Exit status: 0 done, 1 an error (part of the
output may already be out, as with bedtools: use it only after a 0), 2 a wrong command line.

stderr says what mmbt is doing: a start line (command, threads, inputs), progress on runs of more
than 2 s, and a summary (time, CPU, peak memory: the number to size an LSF job's memory from).
Errors come last, as `mmbt: error: FILE:LINE: what is wrong`, with what to change. -q keeps
stderr to warnings and errors, --verbose adds details, --log FILE writes everything to FILE;
MM_LOG=quiet|normal|verbose|debug sets the level for a pipeline. stdout carries only the data.

Each command prints what this bedtools 2.31.1 command line prints, byte for byte:
  bedtools sort -i F [-g G]               mmbt sort F [-g G]
  bedtools merge -i F [-d N -c C -o OPS]  mmbt merge F [-d N -c C -o OPS]
  bedtools intersect -a A -b B            mmbt intersect A B
    ... -wa                               mmbt intersect A B --whole
    ... -wa -wb                           mmbt join A B
    ... -wb                               mmbt join A B --part
    ... -wo                               mmbt join A B --bp
    ... -loj                              mmbt join A B --keep-unmatched
    ... -wao                              mmbt join A B --keep-unmatched --bp
    ... -u                                mmbt filter A B
    ... -v                                mmbt filter A B --invert
    ... -c                                mmbt count A B
    -sorted, -sortout, -header            --sorted, --sort-hits, --header
    -f, -F, -r, -e, -s, -S, -g            the same
A bedtools command line given to mmbt is answered with its mmbt form.";

#[derive(Parser)]
#[command(
    name = "mmbt",
    version,
    long_version = concat!(env!("CARGO_PKG_VERSION"), " (output matches bedtools 2.31.1)"),
    about = "A minimal, fast interval toolkit with bedtools-identical output",
    after_help = AFTER_HELP
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
    #[command(flatten)]
    log: Log,
}

/// The run log on stderr, as in every mm* tool (mmio). mmbt has no `-v`
/// for it: `filter -v` is `--invert`, as bedtools' `-v` is.
#[derive(clap::Args)]
struct Log {
    /// More on stderr: details (inputs read, records, index); twice for
    /// debug lines
    #[arg(long, action = clap::ArgAction::Count, global = true)]
    verbose: u8,
    /// Only warnings and errors on stderr (and the summary of a run that
    /// fails)
    #[arg(short = 'q', long, global = true, conflicts_with = "verbose")]
    quiet: bool,
    /// Also write the whole run log, details and debug lines included, to
    /// FILE
    // its own id: `file` is also the input's (`Io::file`), and a shared id
    // made the input the log file
    #[arg(id = "log_file", long = "log", value_name = "FILE", global = true)]
    file: Option<PathBuf>,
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

    /// The input: `-` (stdin) when none is given.
    fn input(&self) -> &std::path::Path {
        self.file.as_deref().unwrap_or(std::path::Path::new("-"))
    }

    fn out(&self) -> Result<Out> {
        // mmft writes to stdout for `-`
        Out::open(self.output.as_deref().unwrap_or(std::path::Path::new("-")), self.threads())
    }

    fn finish(&self, out: Out) -> Result<()> {
        finish(out, self.output.as_deref())
    }
}

/// The two inputs of the overlap commands, output file and threads.
#[derive(clap::Args)]
struct Pair {
    /// Query BED (A): what is printed, in its order; `-` for stdin
    a: PathBuf,
    /// Database BED (B): what A is tested against, held in memory (streamed
    /// with --sorted); `-` for stdin (not both)
    b: PathBuf,
    /// Write to this file instead of stdout (`.gz` writes BGZF)
    #[arg(long, value_name = "FILE")]
    output: Option<PathBuf>,
    /// Threads [default: $LSB_DJOB_NUMPROC, else up to 8]
    #[arg(short = 'j', long)]
    threads: Option<usize>,
}

impl Pair {
    fn threads(&self) -> usize {
        self.threads.unwrap_or_else(mmbt::default_threads).max(1)
    }

    fn out(&self) -> Result<Out> {
        Out::open(self.output.as_deref().unwrap_or(std::path::Path::new("-")), self.threads())
    }

    fn finish(&self, out: Out) -> Result<()> {
        finish(out, self.output.as_deref())
    }
}

/// Flushes the output; a file written is a step of the run log.
fn finish(out: Out, path: Option<&std::path::Path>) -> Result<()> {
    out.finish().context("writing the output")?;
    if let Some(p) = path.filter(|p| p.as_os_str() != "-") {
        let size = std::fs::metadata(p).map(|m| fmt::bytes(m.len())).unwrap_or_default();
        step!("wrote {} ({size})", p.display());
    }
    Ok(())
}

/// When an A and a B record count as overlapping, shared by the overlap
/// commands. Without these, any shared base will do (a zero-length
/// record overlaps what touches it).
#[derive(clap::Args)]
struct Overlap {
    /// At least this fraction of A must overlap, in (0, 1]
    #[arg(short = 'f', long, value_name = "FRAC", value_parser = parse_fraction)]
    frac_a: Option<f32>,
    /// At least this fraction of B must overlap, in (0, 1]
    #[arg(short = 'F', long, value_name = "FRAC", value_parser = parse_fraction)]
    frac_b: Option<f32>,
    /// -f applies to B too
    #[arg(short = 'r', long, requires = "frac_a", conflicts_with = "frac_b")]
    reciprocal: bool,
    /// Either fraction is enough (-f and -F)
    #[arg(short = 'e', long, requires = "frac_a")]
    either: bool,
    /// Only on the same strand (column 6; unknown strands never match)
    #[arg(short = 's', long, conflicts_with = "opposite_strand")]
    same_strand: bool,
    /// Only on opposite strands
    #[arg(short = 'S', long)]
    opposite_strand: bool,
    /// Print A's header lines first
    #[arg(long)]
    header: bool,
    /// Both files are sorted by chromosome, then start: stream through
    /// them together, in little memory, as bedtools' -sorted does (hits
    /// then come in B's order, and bedtools' sweep misses some hits of
    /// zero-length records, which mmbt reproduces)
    #[arg(long)]
    sorted: bool,
    /// A genome file (a `.fai`, a `name<TAB>length` file, or a FASTA with a
    /// `.fai`): every chromosome must be in it, and with --sorted it gives
    /// the order of both files (without one the order is worked out from
    /// the files, as bedtools does)
    #[arg(short = 'g', long, value_name = "GENOME")]
    genome: Option<PathBuf>,
}

impl Overlap {
    fn opts(&self, mode: Mode, sort_hits: bool, threads: usize) -> IntersectOpts {
        let mut o = IntersectOpts::new(mode);
        o.frac_a = self.frac_a;
        o.frac_b = self.frac_b;
        o.reciprocal = self.reciprocal;
        o.either = self.either;
        o.strand = match (self.same_strand, self.opposite_strand) {
            (true, _) => StrandRule::Same,
            (_, true) => StrandRule::Opposite,
            _ => StrandRule::Any,
        };
        o.header = self.header;
        o.sort_hits = sort_hits;
        o.sorted = self.sorted;
        o.genome = self.genome.clone();
        o.threads = threads;
        o
    }
}

#[derive(Subcommand)]
enum Cmd {
    /// Sort by chromosome, then start
    ///
    /// Prints what `bedtools sort -i FILE [-g GENOME] [-header]` prints,
    /// byte for byte, including the order of records with equal starts.
    ///
    /// Examples: `mmbt sort x.bed > x.sorted.bed`; `mmbt sort x.bed -g
    /// genome.fa.fai --output x.sorted.bed.gz`.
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
    /// Print the part of each A record that overlaps each B record
    ///
    /// Prints what `bedtools intersect -a A -b B` prints, byte for byte:
    /// one line per overlapping pair, in A's order, the hits of one A
    /// record in bedtools' order (see --sort-hits). Neither file needs to
    /// be sorted; B is held in memory (with --sorted both are streamed).
    ///
    /// Examples: `mmbt intersect genes.bed repeats.bed`; `mmbt intersect
    /// a.bed b.bed --whole -f 0.5 -r`.
    Intersect {
        #[command(flatten)]
        io: Pair,
        #[command(flatten)]
        overlap: Overlap,
        /// Print the whole A record per hit, not the overlapping part (-wa)
        #[arg(short = 'w', long)]
        whole: bool,
        /// Order each A record's hits by B's start, then end, as
        /// `-sortout`; by default they come in bedtools' bin order (in B's
        /// order with --sorted)
        #[arg(long)]
        sort_hits: bool,
    },
    /// Print each A record beside each B record it overlaps
    ///
    /// Prints what `bedtools intersect -a A -b B -wa -wb` prints, byte for
    /// byte; with --bp, `-wo`; with --keep-unmatched, `-loj` (or `-wao`
    /// with --bp); with --part, `-wb`.
    ///
    /// Examples: `mmbt join genes.bed peaks.bed --bp`; `mmbt join a.bed
    /// b.bed --keep-unmatched -s`.
    Join {
        #[command(flatten)]
        io: Pair,
        #[command(flatten)]
        overlap: Overlap,
        /// Add the number of bases the two share (-wo)
        #[arg(short = 'b', long)]
        bp: bool,
        /// Also print A records without a hit, beside an empty B record
        /// (-loj; -wao with --bp)
        #[arg(short = 'k', long)]
        keep_unmatched: bool,
        /// Print only the overlapping part of A, then B (-wb)
        #[arg(short = 'p', long, conflicts_with_all = ["bp", "keep_unmatched"])]
        part: bool,
        /// Order each A record's hits by B's start, then end, as
        /// `-sortout`; by default they come in bedtools' bin order (in B's
        /// order with --sorted)
        #[arg(long)]
        sort_hits: bool,
    },
    /// Print the A records that overlap B (or, with --invert, that don't)
    ///
    /// Prints what `bedtools intersect -a A -b B -u` (`-v`) prints, byte
    /// for byte: each A record once, in A's order.
    ///
    /// Examples: `mmbt filter calls.bed blacklist.bed --invert`; `mmbt
    /// filter a.bed b.bed -f 1.0`.
    Filter {
        #[command(flatten)]
        io: Pair,
        #[command(flatten)]
        overlap: Overlap,
        /// Print the A records without a hit instead (-v)
        #[arg(short = 'v', long)]
        invert: bool,
    },
    /// Print each A record with the number of B records it overlaps
    ///
    /// Prints what `bedtools intersect -a A -b B -c` prints, byte for
    /// byte: A's line, a tab, and the count.
    ///
    /// Examples: `mmbt count windows.bed reads.bed`; `mmbt count
    /// windows.bed reads.bed --sorted -g genome.fa.fai`.
    Count {
        #[command(flatten)]
        io: Pair,
        #[command(flatten)]
        overlap: Overlap,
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

/// A fraction as bedtools reads `-f`: a double, kept as a float.
fn parse_fraction(s: &str) -> Result<f32, String> {
    let v: f64 = s.parse().map_err(|_| format!("{s:?} is not a number"))?;
    let v = v as f32;
    if v > 0.0 && v <= 1.0 { Ok(v) } else { Err(format!("{s} is not in (0, 1]")) }
}

/// Runs one of the overlap commands.
fn overlap(io: Pair, overlap: Overlap, mode: Mode, sort_hits: bool) -> Result<()> {
    let opts = overlap.opts(mode, sort_hits, io.threads());
    let mut out = io.out()?;
    intersect(&io.a, &io.b, &mut out, &opts)?;
    io.finish(out)
}

impl Cmd {
    /// The output file, if not stdout.
    fn output(&self) -> Option<&std::path::Path> {
        match self {
            Cmd::Sort { io, .. } | Cmd::Merge { io, .. } => io.output.as_deref(),
            Cmd::Intersect { io, .. } | Cmd::Join { io, .. } | Cmd::Filter { io, .. } | Cmd::Count { io, .. } => {
                io.output.as_deref()
            }
            Cmd::Parse { .. } => None,
        }
    }

    /// For the start line: the command's name, its threads, its inputs, and
    /// whether the data goes to stdout.
    fn describe(&self) -> (&'static str, usize, Vec<PathBuf>, bool) {
        let one = |io: &Io| vec![io.input().to_path_buf()];
        let two = |io: &Pair| vec![io.a.clone(), io.b.clone()];
        match self {
            Cmd::Sort { io, .. } => ("sort", io.threads(), one(io), io.output.is_none()),
            Cmd::Merge { io, .. } => ("merge", io.threads(), one(io), io.output.is_none()),
            Cmd::Intersect { io, .. } => ("intersect", io.threads(), two(io), io.output.is_none()),
            Cmd::Join { io, .. } => ("join", io.threads(), two(io), io.output.is_none()),
            Cmd::Filter { io, .. } => ("filter", io.threads(), two(io), io.output.is_none()),
            Cmd::Count { io, .. } => ("count", io.threads(), two(io), io.output.is_none()),
            Cmd::Parse { files, threads, .. } => {
                ("parse", threads.unwrap_or_else(mmbt::default_threads).max(1), files.clone(), true)
            }
        }
    }
}

fn run(cmd: Cmd) -> Result<()> {
    match cmd {
        Cmd::Sort { io, genome, header } => {
            let mut out = io.out()?;
            let mut o = SortOpts::default();
            (o.genome, o.header, o.threads) = (genome, header, io.threads());
            sort(io.input(), &mut out, &o)?;
            io.finish(out)?;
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
            let mut o = MergeOpts::default();
            (o.distance, o.strand, o.ops, o.header, o.threads) = (distance, strand, ops, header, io.threads());
            merge(io.input(), &mut out, &o)?;
            io.finish(out)?;
        }
        Cmd::Intersect { io, overlap: o, whole, sort_hits } => {
            overlap(io, o, if whole { Mode::Whole } else { Mode::Part }, sort_hits)?;
        }
        Cmd::Join { io, overlap: o, bp, keep_unmatched, part, sort_hits } => {
            let mode = match (part, bp, keep_unmatched) {
                (true, _, _) => Mode::JoinPart,
                (_, false, false) => Mode::Join,
                (_, true, false) => Mode::JoinBp,
                (_, false, true) => Mode::LeftJoin,
                (_, true, true) => Mode::LeftJoinBp,
            };
            overlap(io, o, mode, sort_hits)?;
        }
        Cmd::Filter { io, overlap: o, invert } => {
            overlap(io, o, if invert { Mode::NoHit } else { Mode::Any }, false)?;
        }
        Cmd::Count { io, overlap: o } => overlap(io, o, Mode::Count, false)?,
        Cmd::Parse { files, strand, threads } => {
            let threads = threads.unwrap_or_else(mmbt::default_threads).max(1);
            let mut out = std::io::BufWriter::new(std::io::stdout().lock());
            for f in &files {
                let mut chroms = Chroms::new();
                let bed = read_bed(f, &mut chroms, BedOpts { strand, ..BedOpts::default() }, threads)?;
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

/// Whether `a` and `b` name the same file (or the same path, if neither
/// exists yet).
fn same_file(a: &std::path::Path, b: &std::path::Path) -> bool {
    if a.as_os_str() == "-" || b.as_os_str() == "-" {
        return false;
    }
    match (std::fs::canonicalize(a), std::fs::canonicalize(b)) {
        (Ok(x), Ok(y)) => x == y,
        (Err(_), Err(_)) => a == b,
        _ => false,
    }
}

fn main() {
    // bedtools' syntax, typed by habit: answer with mmbt's form rather than
    // let clap misread it (`-header` would print the help and exit 0)
    let args: Vec<std::ffi::OsString> = std::env::args_os().skip(1).collect();
    if let Some(m) = bedtools_args::hint(&args) {
        eprintln!("mmbt: {m}");
        std::process::exit(2);
    }
    let cli = Cli::parse();
    let (command, threads, inputs, to_stdout) = cli.cmd.describe();
    // the log file is created first, so it must not be an input (or the
    // output): it would be emptied before it is read
    if let Some(log) = &cli.log.file {
        let what = if inputs.iter().any(|f| same_file(log, f)) {
            Some("an input")
        } else if cli.cmd.output().is_some_and(|f| same_file(log, f)) {
            Some("the output")
        } else {
            None
        };
        if let Some(what) = what {
            eprintln!("mmbt: error: --log {} is {what}: give the run log a file of its own", log.display());
            std::process::exit(2);
        }
    }
    let run_log = mmio::log::init(
        mmio::log::config!()
            .command(command)
            .level(mmio::log::Level::from_flags(cli.log.verbose, cli.log.quiet))
            .log_file(cli.log.file.as_deref())
            .threads(threads)
            .data_to_stdout(to_stdout)
            .inputs(&inputs),
    );
    let run_log = match run_log {
        Ok(r) => r,
        Err(e) => {
            let file = cli.log.file.as_deref().map(|p| p.display().to_string()).unwrap_or_default();
            eprintln!("mmbt: error: cannot write the run log {file}: {e}");
            std::process::exit(1);
        }
    };
    match run(cli.cmd) {
        // the summary is printed as the guard goes
        Ok(()) => drop(run_log),
        // a closed pipe (`| head`) ends the output quietly
        Err(e)
            if e.chain().any(|c| {
                c.downcast_ref::<std::io::Error>().is_some_and(|io| io.kind() == std::io::ErrorKind::BrokenPipe)
            }) =>
        {
            run_log.exit(0)
        }
        Err(e) => run_log.fail(e),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::CommandFactory;

    #[test]
    fn the_command_line_is_consistent() {
        // clap's own checks: unique ids and short flags, valid relations
        Cli::command().debug_assert();
    }

    #[test]
    fn the_log_file_is_not_the_input() {
        let cli = Cli::try_parse_from(["mmbt", "sort", "x.bed", "--log", "run.log"]).expect("parses");
        assert_eq!(cli.log.file.as_deref(), Some(std::path::Path::new("run.log")));
        let Cmd::Sort { io, .. } = &cli.cmd else { panic!("sort") };
        assert_eq!(io.file.as_deref(), Some(std::path::Path::new("x.bed")));
        let cli = Cli::try_parse_from(["mmbt", "sort", "x.bed"]).expect("parses");
        assert_eq!(cli.log.file, None);
    }
}
