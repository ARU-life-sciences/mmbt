//! The commands, as library functions: each reads its inputs, computes,
//! and writes what the matching bedtools 2.31.1 invocation prints.

pub mod colops;
pub mod intersect;
pub mod merge;
pub mod sort;
pub mod sweep;

use crate::ops::colops::is_numeric;
use crate::parse::bed::Bed;
use crate::rec::Rec;
use memchr::memchr;

/// The `col`th column (1-based) of a line, which must have it.
#[inline]
pub(crate) fn field(line: &[u8], col: usize) -> &[u8] {
    let mut a = 0;
    for _ in 1..col {
        a += memchr(b'\t', &line[a..]).expect("the column was checked") + 1;
    }
    &line[a..memchr(b'\t', &line[a..]).map_or(line.len(), |i| a + i)]
}

/// The record type bedtools' type checker gives a BED file, from its
/// column count and first record. It decides whether records have a
/// strand and what an empty record looks like (`-loj`, `-wao`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BedType {
    /// 3 columns (also an empty file)
    Bed3,
    /// 4 columns, the fourth not numeric
    Bed4,
    /// 4 columns, the fourth numeric
    BedGraph,
    /// 5 columns, the fifth numeric
    Bed5,
    /// 6 columns, the sixth `+`, `-`, `.` or `*`
    Bed6,
    /// 12 columns as BED12 (strand, numeric 7, 8 and 10)
    Bed12,
    /// 6 or more columns with a strand in the sixth, otherwise
    Bed6Plus,
    /// anything else
    BedPlus,
}

impl BedType {
    /// The type of `bed` (`bedtools`' `FileRecordTypeChecker`).
    pub fn of(bed: &Bed) -> BedType {
        BedType::of_line(bed.recs.iter().next().map(|r| r.line(&bed.text)), bed.ncols)
    }

    /// The type of a file whose first record is `first` (`None` if it has
    /// none) and whose lines have `ncols` columns.
    pub fn of_line(first: Option<&[u8]>, ncols: usize) -> BedType {
        let Some(line) = first else { return BedType::Bed3 };
        let f = |c| field(line, c);
        let strand = |c| matches!(f(c), b"+" | b"-" | b"." | b"*");
        match ncols {
            3 => BedType::Bed3,
            4 if is_numeric(f(4)) => BedType::BedGraph,
            4 => BedType::Bed4,
            5 if is_numeric(f(5)) => BedType::Bed5,
            6 if strand(6) => BedType::Bed6,
            12 if strand(6) && is_numeric(f(7)) && is_numeric(f(8)) && is_numeric(f(10)) => BedType::Bed12,
            n if n >= 6 && strand(6) => BedType::Bed6Plus,
            _ => BedType::BedPlus,
        }
    }

    /// Whether records of this type carry a strand (column 6).
    pub fn has_strand(self) -> bool {
        matches!(self, BedType::Bed6 | BedType::Bed12 | BedType::Bed6Plus)
    }

    /// Whether bedtools allows `-s`/`-S` on a file of this type. Its
    /// check (`recordTypeHasStrand`) asks whether the type is in a table,
    /// not what the table says, so only BED5 and bedGraph files are
    /// refused; BED3 and BED4 pass and match nothing.
    pub fn strand_allowed(self) -> bool {
        !matches!(self, BedType::Bed5 | BedType::BedGraph)
    }

    /// Appends the empty record bedtools prints for a file of this type
    /// with `ncols` columns.
    pub fn put_null(self, buf: &mut Vec<u8>, ncols: usize) {
        buf.extend_from_slice(b".\t-1\t-1");
        let dots = |buf: &mut Vec<u8>, n: usize| (0..n).for_each(|_| buf.extend_from_slice(b"\t."));
        match self {
            BedType::Bed3 => {}
            BedType::Bed4 | BedType::BedGraph => buf.extend_from_slice(b"\t."),
            BedType::Bed5 => buf.extend_from_slice(b"\t.\t-1"),
            BedType::Bed6 => buf.extend_from_slice(b"\t.\t-1\t."),
            BedType::Bed12 => {
                buf.extend_from_slice(b"\t.\t-1\t.");
                dots(buf, 6);
            }
            BedType::Bed6Plus | BedType::BedPlus => dots(buf, ncols.saturating_sub(3)),
        }
    }
}

/// The line number of the byte at `off` (for messages).
pub(crate) fn line_of(text: &[u8], off: u64) -> usize {
    memchr::memchr_iter(b'\n', &text[..off as usize]).count() + 1
}

/// bedtools reads columns 7, 8 and 10 (thickStart, thickEnd,
/// blockCount) of every record of a file it types as BED12 with
/// `str2chrPos`, and stops at one that is not a number. mmbt makes the
/// same check, so that both refuse the same files.
pub fn check_bed12(bed: &Bed) -> anyhow::Result<()> {
    if BedType::of(bed) != BedType::Bed12 {
        return Ok(());
    }
    for r in bed.recs.iter() {
        if let Some((c, v)) = bed12_fault(r.line(&bed.text)) {
            anyhow::bail!("{}:{}: {}", bed.name, line_of(&bed.text, r.off()), bed12_message(c, v));
        }
    }
    Ok(())
}

/// The first of columns 7, 8 and 10 of a BED12 line that bedtools cannot
/// read as a number, and its text.
pub(crate) fn bed12_fault(line: &[u8]) -> Option<(usize, &[u8])> {
    [7, 8, 10].into_iter().map(|c| (c, field(line, c))).find(|(_, v)| !crate::num::str2chrpos_reads(v))
}

/// What is wrong with a BED12 line, given [`bed12_fault`].
pub(crate) fn bed12_message(c: usize, v: &[u8]) -> String {
    format!("column {c} is {:?}, not a number, in a BED12 file (bedtools also refuses this)", String::from_utf8_lossy(v))
}

/// Appends a record's line with its start and end replaced by `s` and
/// `e` (bedtools printing a record with other coordinates), without a
/// newline.
#[inline]
pub(crate) fn put_with_coords(buf: &mut Vec<u8>, text: &[u8], r: &Rec, s: i64, e: i64) {
    let line = r.line(text);
    let t1 = memchr(b'\t', line).expect("a record has three columns");
    let t2 = t1 + 1 + memchr(b'\t', &line[t1 + 1..]).expect("a record has three columns");
    let t3 = memchr(b'\t', &line[t2 + 1..]).map_or(line.len(), |i| t2 + 1 + i);
    let mut b = itoa::Buffer::new();
    buf.extend_from_slice(&line[..=t1]);
    buf.extend_from_slice(b.format(s).as_bytes());
    buf.push(b'\t');
    buf.extend_from_slice(b.format(e).as_bytes());
    buf.extend_from_slice(&line[t3..]);
}

/// Appends a record's line as bedtools prints the record (see
/// [`put_line`]), without a newline.
#[inline(always)]
pub(crate) fn put_rec(buf: &mut Vec<u8>, text: &[u8], r: &Rec) {
    if r.renumber() {
        put_renumbered(buf, r.line(text), r);
    } else {
        buf.extend_from_slice(r.line(text));
    }
}

/// Appends a record's line and a newline, as bedtools prints the record:
/// the line itself, or, when the text writes a coordinate in a form
/// bedtools prints differently (`01`, `1e3`), the line with its start and
/// end printed again.
#[inline(always)]
pub(crate) fn put_line(buf: &mut Vec<u8>, text: &[u8], r: &Rec) {
    put_rec(buf, text, r);
    buf.push(b'\n');
}

#[cold]
fn put_renumbered(buf: &mut Vec<u8>, line: &[u8], r: &Rec) {
    let t1 = memchr(b'\t', line).expect("a record has three columns");
    let t2 = t1 + 1 + memchr(b'\t', &line[t1 + 1..]).expect("a record has three columns");
    let t3 = memchr(b'\t', &line[t2 + 1..]).map_or(line.len(), |i| t2 + 1 + i);
    let mut b = itoa::Buffer::new();
    buf.extend_from_slice(&line[..=t1]);
    buf.extend_from_slice(b.format(r.start).as_bytes());
    buf.push(b'\t');
    buf.extend_from_slice(b.format(r.end).as_bytes());
    buf.extend_from_slice(&line[t3..]);
}

/// Appends header lines (byte ranges of `text`), each with a newline.
pub(crate) fn put_header(buf: &mut Vec<u8>, text: &[u8], header: &[(usize, usize)]) {
    for &(a, b) in header {
        buf.extend_from_slice(&text[a..b]);
        buf.push(b'\n');
    }
}

/// Splits `0..n` into pieces of about `size` (for output in parallel).
pub(crate) fn pieces(n: usize, size: usize) -> Vec<(usize, usize)> {
    let size = size.max(1);
    (0..n.div_ceil(size)).map(|i| (i * size, ((i + 1) * size).min(n))).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chrom::Chroms;
    use crate::parse::bed::{BedOpts, parse_bed};

    #[test]
    fn lines_print_as_bedtools_prints_them() {
        let text = b"c\t01\t0020\tx\ty\nc\t1e3\t2E3\nc\t5\t9\r\nc\t-0\t7\tz\n";
        let mut c = Chroms::new();
        let p = parse_bed(text, &mut c, BedOpts::default(), 1);
        // column counts differ: parse line by line instead
        assert!(p.is_err());
        let mut out = Vec::new();
        for l in [&b"c\t01\t0020\tx\ty\n"[..], b"c\t1e3\t2E3\n", b"c\t5\t9\r\n", b"c\t-0\t7\tz\n"] {
            let p = parse_bed(l, &mut c, BedOpts::default(), 1).unwrap();
            put_line(&mut out, l, &p.recs[0]);
        }
        assert_eq!(out, b"c\t1\t20\tx\ty\nc\t1000\t2000\nc\t5\t9\nc\t0\t7\tz\n");
    }

    #[test]
    fn pieces_cover() {
        assert_eq!(pieces(10, 4), [(0, 4), (4, 8), (8, 10)]);
        assert!(pieces(0, 4).is_empty());
    }
}
