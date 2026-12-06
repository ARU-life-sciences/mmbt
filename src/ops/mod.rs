//! The commands, as library functions: each reads its inputs, computes,
//! and writes what the matching bedtools 2.31.1 invocation prints.

pub mod colops;
pub mod merge;
pub mod sort;

use crate::rec::Rec;
use memchr::memchr;

/// Appends a record's line and a newline, as bedtools prints the record:
/// the line itself, or, when the text writes a coordinate in a form
/// bedtools prints differently (`01`, `1e3`), the line with its start and
/// end printed again.
#[inline(always)]
pub(crate) fn put_line(buf: &mut Vec<u8>, text: &[u8], r: &Rec) {
    let line = r.line(text);
    if r.renumber() {
        put_renumbered(buf, line, r);
    } else {
        buf.extend_from_slice(line);
    }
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
