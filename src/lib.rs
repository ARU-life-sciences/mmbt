//! A minimal, fast interval toolkit: bedtools' operations with
//! byte-identical output, and its parsers as a library.
//!
//! The `mmbt` command is built with the default `cli` feature. For the
//! library alone, depend on it with `default-features = false`.
//!
//! Inputs are plain, gzip, BGZF or zstd (sniffed from the bytes, not the
//! name), from a file or `-` for stdin: every path argument takes
//! anything path-like (`"a.bed"`, a `&Path`, a `PathBuf`). Plain files are memory-mapped, and
//! a [`Rec`] holds only its interval, chromosome id and where its line is,
//! so nothing is copied.
//!
//! Each command is a function that reads its inputs and writes what the
//! matching bedtools 2.31.1 command line prints, byte for byte: [`sort`],
//! [`merge`] and [`intersect`] (all ten of its output modes, see
//! [`Mode`]). They write to an [`Out`]: stdout (`-`), a file, or BGZF for
//! a name ending in `.gz`.
//!
//! ```no_run
//! use mmbt::{IntersectOpts, Mode, Out, intersect};
//!
//! // bedtools intersect -a a.bed -b b.bed -wa -wb -sorted > hits.bed
//! let mut opts = IntersectOpts::new(Mode::Join);
//! opts.sorted = true;
//! let mut out = Out::open("hits.bed", 4)?;
//! intersect("a.bed", "b.bed", &mut out, &opts)?;
//! out.finish()?;
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! The parser on its own:
//!
//! ```
//! use mmbt::{Chroms, parse::bed::{parse_bed, BedOpts}};
//!
//! let text = b"chr1\t10\t20\tgene1\nchr2\t5\t8\tgene2\n";
//! let mut chroms = Chroms::new();
//! let p = parse_bed(text, &mut chroms, BedOpts::default(), 1)?;
//! assert_eq!(p.recs.len(), 2);
//! assert_eq!((p.recs[0].start, p.recs[0].end), (10, 20));
//! assert_eq!(chroms.name(p.recs[1].chrom), b"chr2");
//! assert_eq!(p.recs[1].line(text), b"chr2\t5\t8\tgene2");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

#![warn(missing_docs)]

pub mod chrom;
pub mod genome;
pub mod ops;
pub mod parse;
pub mod rec;
pub mod text;

// building blocks, public for the benchmarks and fuzzers, not a stable API
#[doc(hidden)]
pub mod fmt;
#[doc(hidden)]
pub mod index;
#[doc(hidden)]
pub mod num;
#[doc(hidden)]
pub mod par;
mod pipe;
mod scan;
#[doc(hidden)]
pub mod sort;
mod stream;
pub mod tabix;

pub use chrom::{ChromId, Chroms};
pub use genome::read_genome;
pub use mmft::io::output::Out;
pub use ops::colops::ColOps;
pub use ops::intersect::{IntersectOpts, Mode, StrandRule, intersect};
pub use ops::merge::{MergeOpts, StrandMode, merge};
pub use ops::sort::{SortOpts, sort};
pub use parse::bed::{Bed, BedOpts, read_bed};
pub use rec::{Rec, Strand};
pub use text::Text;

/// Threads to use by default: `$LSB_DJOB_NUMPROC` (an LSF job's slots),
/// else the machine's, at most 8.
pub fn default_threads() -> usize {
    mmft::default_threads()
}
