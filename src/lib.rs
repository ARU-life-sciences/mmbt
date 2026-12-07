//! A minimal, fast interval toolkit: bedtools' operations with
//! byte-identical output, and its parsers as a library.
//!
//! The `mmbt` command is built with the default `cli` feature. For the
//! library alone, depend on it with `default-features = false`.
//!
//! Inputs are plain, gzip, BGZF or zstd (sniffed from the bytes, not the
//! name), from a file or `-` for stdin. Plain files are memory-mapped, and
//! a [`Rec`] holds only its interval, chromosome id and where its line is,
//! so nothing is copied.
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
pub mod fmt;
pub mod genome;
pub mod index;
pub mod num;
pub mod ops;
pub mod par;
pub mod parse;
pub mod rec;
mod scan;
pub mod sort;
pub mod text;

pub use chrom::{ChromId, Chroms};
pub use genome::read_genome;
pub use rec::{Rec, Strand};
pub use text::Text;

/// Threads to use by default: `$LSB_DJOB_NUMPROC` (an LSF job's slots),
/// else the machine's, at most 8.
pub fn default_threads() -> usize {
    mmft::default_threads()
}
