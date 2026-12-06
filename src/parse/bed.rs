//! BED: BED3 to BED12 with any extra columns (bedGraph is BED4), read the
//! way bedtools 2.31.1 reads it.
//!
//! Rules, each checked against bedtools 2.31.1 (`merge`, `intersect`,
//! `sort`) on 2026-12-06:
//! - Columns are separated by single tabs. Spaces inside a column are
//!   part of it.
//! - Empty lines, and header lines (bedtools' `isHeaderLine`: `#`, `>`,
//!   `!`, `track`, `browser`, and `chrom`/`chr` + whitespace + non-digit)
//!   are skipped anywhere in the file. Those before the first record are
//!   kept for `--header`.
//! - A `\r` before the line end is dropped (it is not part of the line).
//! - Errors: fewer than 3 columns; a different number of columns from the
//!   first record; an empty column (two tabs in a row, or a tab at either
//!   end of the line); a start or end that is not all digits (`+1`, `-1`,
//!   ` 1`); an end before the start; a coordinate above `i64::MAX`.
//! - Leading zeros are accepted, and bedtools prints the number without
//!   them, so such a line is flagged [`Rec::renumber`].
//!
//! Parsing runs on several threads: the text is cut at line ends into a
//! part per thread, each part is parsed with its own chromosome table, and
//! the parts are joined in order, so ids, records and the line numbers in
//! errors are the same whatever the number of threads.

use crate::chrom::{ChromId, Chroms, NameMap};
use crate::num::parse_coord_in;
use crate::rec::{Rec, Recs, Strand};
use crate::text::{Text, display_name};
use crate::scan::tab_nl_masks;
use memchr::memchr;
use std::fmt;
use std::path::Path;

/// What to parse beyond the coordinates.
#[derive(Clone, Copy, Debug, Default)]
pub struct BedOpts {
    /// parse column 6 as the strand
    pub strand: bool,
}

/// What is wrong with a line.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ErrorKind {
    /// fewer than three columns
    TooFewColumns(usize),
    /// not as many columns as the first record
    ColumnCount {
        /// the first record's
        expected: usize,
        /// this line's
        found: usize,
    },
    /// an empty column (1-based)
    EmptyField(usize),
    /// column 2 is not a coordinate
    BadStart,
    /// column 3 is not a coordinate
    BadEnd,
    /// end < start
    EndBeforeStart {
        /// column 2
        start: u64,
        /// column 3
        end: u64,
    },
    /// a line of 4 GiB or more
    LineTooLong,
}

impl fmt::Display for ErrorKind {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        match self {
            ErrorKind::TooFewColumns(n) => write!(
                f,
                "BED needs at least 3 tab-separated columns, this line has {n}"
            ),
            ErrorKind::ColumnCount { expected, found } => write!(
                f,
                "{found} columns, where the first record has {expected} (every line must have as many)"
            ),
            ErrorKind::EmptyField(c) => write!(
                f,
                "column {c} is empty (two tabs in a row, or a tab at the start or end of the line)"
            ),
            ErrorKind::BadStart => write!(f, "the start (column 2) is not a whole number from 0 to 2^63-1"),
            ErrorKind::BadEnd => write!(f, "the end (column 3) is not a whole number from 0 to 2^63-1"),
            ErrorKind::EndBeforeStart { start, end } => {
                write!(f, "the end ({end}) is before the start ({start})")
            }
            ErrorKind::LineTooLong => write!(f, "the line is 4 GiB or longer"),
        }
    }
}

/// A malformed line: its 1-based number in the text, and what is wrong.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ParseError {
    /// 1-based line number
    pub line: u64,
    /// what is wrong
    pub kind: ErrorKind,
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "line {}: {}", self.line, self.kind)
    }
}

impl std::error::Error for ParseError {}

/// C's `isspace` in the "C" locale.
#[inline]
fn c_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// bedtools' `isHeaderLine` (`src/utils/general/ParseTools.cpp`): a line
/// starting with `>`, `!` or `#`; or, ignoring case, with `browser` or
/// `track`; or with `chrom` or `chr` followed by whitespace and then not a
/// digit (a column-name line such as `chrom<TAB>start<TAB>end`). Bytes
/// past the end read as C's terminating NUL.
pub fn is_header(line: &[u8]) -> bool {
    let Some(&c) = line.first() else {
        return false;
    };
    let at = |i: usize| line.get(i).copied().unwrap_or(0);
    let starts = |p: &[u8]| line.len() >= p.len() && line[..p.len()].eq_ignore_ascii_case(p);
    match c {
        b'>' | b'!' | b'#' => true,
        b'c' | b'C' => {
            // "chr" + whitespace, or "chrom" + whitespace, then no digit
            starts(b"chr")
                && ((c_space(at(3)) && !at(4).is_ascii_digit())
                    || (starts(b"chrom") && c_space(at(5)) && !at(6).is_ascii_digit()))
        }
        b'b' | b'B' => starts(b"browser"),
        b't' | b'T' => starts(b"track"),
        _ => false,
    }
}

/// One part of the text, parsed with its own chromosome table.
struct Part {
    /// records, with ids into `names`
    recs: Vec<Rec>,
    /// local id -> where its name first appears (absolute offsets)
    names: Vec<(usize, usize)>,
    /// lines in the part (up to and including an error's line)
    lines: u64,
    /// the first record's line (local) and column count
    first: Option<(u64, usize)>,
    /// header lines before the first record (absolute offsets)
    header: Vec<(usize, usize)>,
    /// the first error, with a local line number
    err: Option<ParseError>,
}

/// The state of a line being split.
struct Fields {
    /// the first six tabs
    tabs: [usize; 6],
    ntabs: usize,
    last_tab: usize,
    /// first empty column (1-based), 0 for none so far
    empty: usize,
}

/// `a == b` for short names, with word compares instead of a call to
/// `memcmp` (chromosome names are compared once per line).
#[inline(always)]
fn same(a: &[u8], b: &[u8]) -> bool {
    let n = a.len();
    if n != b.len() {
        return false;
    }
    let w = |x: &[u8], i: usize| u64::from_le_bytes(x[i..i + 8].try_into().expect("eight bytes"));
    let h = |x: &[u8], i: usize| u32::from_le_bytes(x[i..i + 4].try_into().expect("four bytes"));
    if n >= 8 {
        let mut i = 0;
        while i + 8 < n {
            if w(a, i) != w(b, i) {
                return false;
            }
            i += 8;
        }
        // the last eight bytes (overlapping the words above)
        w(a, n - 8) == w(b, n - 8)
    } else if n >= 4 {
        h(a, 0) == h(b, 0) && h(a, n - 4) == h(b, n - 4)
    } else {
        a == b
    }
}

struct PartParser<'a> {
    text: &'a [u8],
    /// where the part starts in `text`
    lo: usize,
    opts: BedOpts,
    part: Part,
    local: NameMap<u32>,
    /// the previous record's chromosome: its name's span and local id
    last: Option<(usize, usize, u32)>,
}

impl PartParser<'_> {
    /// One line, `[ls, le_raw)` relative to the part, without its `\n`.
    #[inline(always)]
    fn line(&mut self, ls: usize, le_raw: usize, f: &Fields, line_no: u64) -> Result<(), ErrorKind> {
        let s = &self.text[self.lo..];
        let le = if le_raw > ls && s[le_raw - 1] == b'\r' { le_raw - 1 } else { le_raw };
        let line = &s[ls..le];
        if line.is_empty() {
            return Ok(());
        }
        if is_header(line) {
            if self.part.first.is_none() {
                self.part.header.push((self.lo + ls, self.lo + le));
            }
            return Ok(());
        }
        let ncols = f.ntabs + 1;
        match self.part.first {
            None => self.part.first = Some((line_no, ncols)),
            Some((_, n)) if n != ncols => {
                return Err(ErrorKind::ColumnCount { expected: n, found: ncols });
            }
            Some(_) => {}
        }
        if ncols < 3 {
            return Err(ErrorKind::TooFewColumns(ncols));
        }
        if f.empty != 0 {
            return Err(ErrorKind::EmptyField(f.empty));
        }
        // the last column, after the last tab (a dropped '\r' can leave it empty)
        if le == f.last_tab + 1 {
            return Err(ErrorKind::EmptyField(ncols));
        }
        let t = &f.tabs;
        let (sa, sb) = (t[0] + 1, t[1]);
        let (ea, eb) = (t[1] + 1, if f.ntabs >= 3 { t[2] } else { le });
        let lo = self.lo;
        let start = parse_coord_in(self.text, lo + sa, lo + sb).ok_or(ErrorKind::BadStart)?;
        let end = parse_coord_in(self.text, lo + ea, lo + eb).ok_or(ErrorKind::BadEnd)?;
        let (sf, ef) = (&s[sa..sb], &s[ea..eb]);
        if end < start {
            return Err(ErrorKind::EndBeforeStart { start, end });
        }
        let renumber = (sf.len() > 1 && sf[0] == b'0') || (ef.len() > 1 && ef[0] == b'0');
        let strand = if self.opts.strand && ncols >= 6 {
            match &s[t[4] + 1..if f.ntabs >= 6 { t[5] } else { le }] {
                b"+" => Strand::Plus,
                b"-" => Strand::Minus,
                _ => Strand::Unknown,
            }
        } else {
            Strand::Unknown
        };
        let len = u32::try_from(le - ls).map_err(|_| ErrorKind::LineTooLong)?;
        let (cs, ce) = (ls, t[0]);
        let id = match self.last {
            Some((a, b, id)) if same(&s[a..b], &s[cs..ce]) => id,
            _ => {
                let id = self.local_id(cs, ce);
                self.last = Some((cs, ce, id));
                id
            }
        };
        self.part
            .recs
            .push(Rec::new(ChromId(id), start, end, (self.lo + ls) as u64, len, strand, renumber));
        Ok(())
    }

    /// The local id of the name at `[cs, ce)` of the part.
    #[cold]
    fn local_id(&mut self, cs: usize, ce: usize) -> u32 {
        let name = &self.text[self.lo + cs..self.lo + ce];
        if let Some(&i) = self.local.get(name) {
            return i;
        }
        let i = self.part.names.len() as u32;
        self.local.insert(name.into(), i);
        self.part.names.push((self.lo + cs, self.lo + ce));
        i
    }
}

/// Parses `text[lo..hi]`, which starts at a line start and ends at a line
/// end (or the end of the text).
fn parse_part(text: &[u8], lo: usize, hi: usize, opts: BedOpts) -> Part {
    let s = &text[lo..hi];
    let recs = Vec::with_capacity(s.len() / 24 + 1);
    let mut pp = PartParser {
        text,
        lo,
        opts,
        part: Part {
            recs,
            names: Vec::new(),
            lines: 0,
            first: None,
            header: Vec::new(),
            err: None,
        },
        local: NameMap::default(),
        last: None,
    };
    let mut f = Fields { tabs: [0; 6], ntabs: 0, last_tab: usize::MAX, empty: 0 };
    let mut ls = 0usize;
    let mut line_no = 0u64;
    let n = s.len();
    let mut base = 0usize;
    while base < n {
        let end = (base + 64).min(n);
        let (tm, nm) = tab_nl_masks(&s[base..end]);
        let mut m = tm | nm;
        while m != 0 {
            let bit = m.trailing_zeros() as usize;
            m &= m - 1;
            let q = base + bit;
            if nm >> bit & 1 == 0 {
                if f.empty == 0 && (q == ls || (f.ntabs > 0 && q == f.last_tab + 1)) {
                    f.empty = f.ntabs + 1;
                }
                if f.ntabs < 6 {
                    f.tabs[f.ntabs] = q;
                }
                f.last_tab = q;
                f.ntabs += 1;
            } else {
                line_no += 1;
                if let Err(kind) = pp.line(ls, q, &f, line_no) {
                    pp.part.err = Some(ParseError { line: line_no, kind });
                    pp.part.lines = line_no;
                    return pp.part;
                }
                ls = q + 1;
                f.ntabs = 0;
                f.empty = 0;
                f.last_tab = usize::MAX;
            }
        }
        base = end;
    }
    if ls < s.len() {
        line_no += 1;
        if let Err(kind) = pp.line(ls, s.len(), &f, line_no) {
            pp.part.err = Some(ParseError { line: line_no, kind });
        }
    }
    pp.part.lines = line_no;
    pp.part
}

/// Cuts `text` into about `k` parts at line ends: the part boundaries.
fn split_at_lines(text: &[u8], k: usize) -> Vec<usize> {
    let n = text.len();
    let mut b = vec![0];
    for i in 1..k {
        let t = (n / k * i).max(*b.last().expect("not empty"));
        if let Some(j) = memchr(b'\n', &text[t..]) {
            let cut = t + j + 1;
            if cut < n && cut > *b.last().expect("not empty") {
                b.push(cut);
            }
        }
    }
    b.push(n);
    b
}

/// Parts below this size aren't worth a thread.
const MIN_PART: usize = 1 << 20;

/// Records parsed from a BED text.
#[derive(Debug)]
pub struct Parsed {
    /// records in file order, with ids into the table given
    pub recs: Recs,
    /// columns per line (0 if there are no records)
    pub ncols: usize,
    /// header lines before the first record, as byte ranges of the text
    pub header: Vec<(usize, usize)>,
}

/// Parses BED `text` on up to `threads` threads. New chromosome names are
/// added to `chroms` in the order they first appear.
pub fn parse_bed(
    text: &[u8],
    chroms: &mut Chroms,
    opts: BedOpts,
    threads: usize,
) -> Result<Parsed, ParseError> {
    parse_in_parts(text, chroms, opts, threads.max(1).min(text.len() / MIN_PART + 1))
}

/// [`parse_bed`] with the text cut into `k` parts (fewer if it has fewer
/// lines), each on its own thread, however small: for tests and fuzzing.
#[doc(hidden)]
pub fn parse_in_parts(text: &[u8], chroms: &mut Chroms, opts: BedOpts, k: usize) -> Result<Parsed, ParseError> {
    let bounds = split_at_lines(text, k);
    let parts: Vec<Part> = if bounds.len() == 2 {
        vec![parse_part(text, 0, text.len(), opts)]
    } else {
        std::thread::scope(|sc| {
            let hs: Vec<_> = bounds
                .windows(2)
                .map(|w| {
                    let (lo, hi) = (w[0], w[1]);
                    sc.spawn(move || parse_part(text, lo, hi, opts))
                })
                .collect();
            hs.into_iter()
                .map(|h| h.join().unwrap_or_else(|e| std::panic::resume_unwind(e)))
                .collect()
        })
    };
    join_parts(text, parts, chroms)
}

/// Joins parsed parts in order: the first error (with its line number in
/// the whole text), column counts checked across parts, local chromosome
/// ids replaced by ids in `chroms`.
fn join_parts(text: &[u8], parts: Vec<Part>, chroms: &mut Chroms) -> Result<Parsed, ParseError> {
    let mut before = 0u64;
    let mut ncols: Option<usize> = None;
    let mut header = Vec::new();
    for p in &parts {
        if ncols.is_none() {
            header.extend_from_slice(&p.header);
        }
        if let Some((l, nc)) = p.first {
            match ncols {
                None => ncols = Some(nc),
                Some(n) if n != nc => {
                    return Err(ParseError {
                        line: before + l,
                        kind: ErrorKind::ColumnCount { expected: n, found: nc },
                    });
                }
                Some(_) => {}
            }
        }
        if let Some(e) = &p.err {
            return Err(ParseError { line: before + e.line, kind: e.kind.clone() });
        }
        before += p.lines;
    }
    let maps: Vec<Vec<ChromId>> = parts
        .iter()
        .map(|p| p.names.iter().map(|&(a, b)| chroms.intern(&text[a..b])).collect())
        .collect();
    let mut segs: Vec<Vec<Rec>> = parts.into_iter().map(|p| p.recs).collect();
    let remap = |seg: &mut Vec<Rec>, map: &[ChromId]| {
        if map.iter().enumerate().any(|(i, c)| c.idx() != i) {
            for r in seg.iter_mut() {
                r.chrom = map[r.chrom.idx()];
            }
        }
    };
    if segs.len() == 1 {
        remap(&mut segs[0], &maps[0]);
    } else {
        std::thread::scope(|sc| {
            for (seg, map) in segs.iter_mut().zip(&maps) {
                sc.spawn(move || remap(seg, map));
            }
        });
    }
    Ok(Parsed { recs: Recs::from_segs(segs), ncols: ncols.unwrap_or(0), header })
}

/// A BED file read whole: its text and its records.
pub struct Bed {
    /// the text, which the records' lines are in
    pub text: Text,
    /// how the input is named in messages
    pub name: String,
    /// records in file order
    pub recs: Recs,
    /// columns per line
    pub ncols: usize,
    /// header lines before the first record, as byte ranges of `text`
    pub header: Vec<(usize, usize)>,
}

/// Reads a BED file (`None` or `-` for stdin; plain, gzip, BGZF or zstd)
/// on `threads` threads, adding new chromosome names to `chroms`. Errors
/// name the file and line.
pub fn read_bed(
    path: Option<&Path>,
    chroms: &mut Chroms,
    opts: BedOpts,
    threads: usize,
) -> anyhow::Result<Bed> {
    let text = Text::load(path, threads)?;
    let name = display_name(path);
    let p = parse_bed(&text, chroms, opts, threads)
        .map_err(|e| anyhow::anyhow!("{name}:{}: {}", e.line, e.kind))?;
    Ok(Bed { text, name, recs: p.recs, ncols: p.ncols, header: p.header })
}

#[cfg(test)]
mod tests {
    use super::*;

    type Ivs = Vec<(String, u64, u64)>;

    fn parse(s: &str) -> Result<(Ivs, Parsed), ParseError> {
        parse_with(s.as_bytes(), BedOpts::default(), 1)
    }

    fn parse_with(
        s: &[u8],
        opts: BedOpts,
        threads: usize,
    ) -> Result<(Ivs, Parsed), ParseError> {
        let mut c = Chroms::new();
        let p = parse_bed(s, &mut c, opts, threads)?;
        let v = p
            .recs
            .iter()
            .map(|r| (String::from_utf8_lossy(c.name(r.chrom)).into_owned(), r.start, r.end))
            .collect();
        Ok((v, p))
    }

    fn err(s: &str) -> ParseError {
        parse(s).expect_err(s)
    }

    fn iv(c: &str, s: u64, e: u64) -> (String, u64, u64) {
        (c.to_string(), s, e)
    }

    // the cases below are the lines probed with bedtools 2.31.1 on
    // 2026-12-06 (merge, intersect -wa, sort)

    #[test]
    fn skips_headers_and_empty_lines_anywhere() {
        let (v, p) = parse("#c\ntrack x\nchr1\t1\t15\n#x\nchr1\t12\t18\n\nbrowser y\nchr2\t0\t5\n").unwrap();
        assert_eq!(v, [iv("chr1", 1, 15), iv("chr1", 12, 18), iv("chr2", 0, 5)]);
        assert_eq!(p.header, [(0, 2), (3, 10)]);
        assert_eq!(p.ncols, 3);
    }

    #[test]
    fn crlf_is_not_part_of_the_line() {
        let text = "chr1\t1\t15\r\nchr1\t12\t18\tn\r\n";
        // column counts differ, so use one with equal counts
        assert!(parse(text).is_err());
        let text = "chr1\t1\t15\r\nchr1\t12\t18\r\n";
        let mut c = Chroms::new();
        let p = parse_bed(text.as_bytes(), &mut c, BedOpts::default(), 1).unwrap();
        assert_eq!(p.recs[0].line(text.as_bytes()), b"chr1\t1\t15");
        assert_eq!(p.recs[1].line(text.as_bytes()), b"chr1\t12\t18");
        assert!(!p.recs[0].renumber());
    }

    #[test]
    fn leading_zeros_parse_and_flag() {
        let mut c = Chroms::new();
        let p = parse_bed(b"chr1\t01\t015\nchr1\t0\t18\n", &mut c, BedOpts::default(), 1).unwrap();
        assert_eq!((p.recs[0].start, p.recs[0].end, p.recs[0].renumber()), (1, 15, true));
        assert!(!p.recs[1].renumber(), "a lone 0 is not a leading zero");
    }

    #[test]
    fn rejects_what_bedtools_rejects() {
        assert_eq!(err("chr1\t+1\t15\n").kind, ErrorKind::BadStart);
        assert_eq!(err("chr1\t-1\t15\n").kind, ErrorKind::BadStart);
        assert_eq!(err("chr1\t 1\t15\n").kind, ErrorKind::BadStart);
        assert_eq!(err("chr1\t1\t1x\n").kind, ErrorKind::BadEnd);
        assert_eq!(err("chr1\t1\t15\t\tx\n").kind, ErrorKind::EmptyField(4));
        assert_eq!(err("chr1\t1\t15\t\n").kind, ErrorKind::EmptyField(4));
        assert_eq!(err("chr1\t1\t15\t\r\n").kind, ErrorKind::EmptyField(4));
        assert_eq!(err("\t1\t15\n").kind, ErrorKind::EmptyField(1));
        assert_eq!(err("chr1\t15\t1\n").kind, ErrorKind::EndBeforeStart { start: 15, end: 1 });
        assert_eq!(err("chr1\t1\n").kind, ErrorKind::TooFewColumns(2));
        assert_eq!(err("chr1 1 15\n").kind, ErrorKind::TooFewColumns(1));
        // a comment indented by spaces is not a header
        assert_eq!(err("  #x\nchr1\t1\t15\n").kind, ErrorKind::TooFewColumns(1));
        let e = err("chr1\t1\t15\nchr1\t12\t18\tn\n");
        assert_eq!((e.line, e.kind), (2, ErrorKind::ColumnCount { expected: 3, found: 4 }));
        let e = err("chr1\t1\t15\tn\nchr1\t12\t18\n");
        assert_eq!(e.kind, ErrorKind::ColumnCount { expected: 4, found: 3 });
        assert_eq!(err("c\t1\t9223372036854775808\n").kind, ErrorKind::BadEnd);
    }

    #[test]
    fn accepts_what_bedtools_accepts() {
        let (v, _) = parse("chr1\t1\t15").unwrap();
        assert_eq!(v, [iv("chr1", 1, 15)]);
        let (v, p) = parse("chr1\t5\t5\n").unwrap();
        assert_eq!(v, [iv("chr1", 5, 5)]);
        assert!(p.recs[0].zero_len());
        let (v, _) = parse("chr1\t5000000000\t5000000010\n").unwrap();
        assert_eq!(v, [iv("chr1", 5_000_000_000, 5_000_000_010)]);
        let (v, _) = parse("chr1\t1\t15\ta b\nchr1\t12\t18\tc d\n").unwrap();
        assert_eq!(v.len(), 2);
        // a space in the name: bedtools sort keeps it (merge and intersect
        // drop it, which is left for later)
        let (v, _) = parse("chr 1\t1\t15\n").unwrap();
        assert_eq!(v, [iv("chr 1", 1, 15)]);
        let (v, _) = parse("").unwrap();
        assert!(v.is_empty());
        let (v, p) = parse("#only a header\n").unwrap();
        assert!(v.is_empty() && p.ncols == 0);
    }

    #[test]
    fn same_is_eq() {
        let names: Vec<Vec<u8>> = (0..40)
            .flat_map(|n| {
                let base: Vec<u8> = (0..n).map(|i| b'a' + (i % 26) as u8).collect();
                let mut v = vec![base.clone()];
                for i in 0..n {
                    let mut x = base.clone();
                    x[i] ^= 1;
                    v.push(x);
                }
                v
            })
            .collect();
        for a in &names {
            for b in &names {
                assert_eq!(same(a, b), a == b, "{a:?} {b:?}");
            }
        }
    }

    #[test]
    fn header_rule_is_bedtools() {
        for h in [
            "#x", ">x", "!x", "track", "TRACK name=a", "trackhub", "browser position",
            "chrom\tstart\tend", "CHROM start", "chrom ", "chr\tstart\tend", "Chr x", "chrom\t",
        ] {
            assert!(is_header(h.as_bytes()), "{h:?}");
        }
        for d in ["chrom\t1\t2", "chr\t1\t2", "chr1\t1\t2", "chromosome\t1\t2", "scaffold\t1\t2", " #x", ""] {
            assert!(!is_header(d.as_bytes()), "{d:?}");
        }
    }

    #[test]
    fn strand_when_asked() {
        let opts = BedOpts { strand: true };
        let t = b"c\t1\t2\tn\t0\t+\nc\t1\t2\tn\t0\t-\nc\t1\t2\tn\t0\t.\nc\t1\t2\tn\t0\tx\n";
        let (_, p) = parse_with(t, opts, 1).unwrap();
        let s: Vec<Strand> = p.recs.iter().map(|r| r.strand()).collect();
        assert_eq!(s, [Strand::Plus, Strand::Minus, Strand::Unknown, Strand::Unknown]);
        let (_, p) = parse_with(b"c\t1\t2\tn\t0\t-\tmore\n", opts, 1).unwrap();
        assert_eq!(p.recs[0].strand(), Strand::Minus);
        let (_, p) = parse_with(b"c\t1\t2\tn\t0\t-\r\n", opts, 1).unwrap();
        assert_eq!(p.recs[0].strand(), Strand::Minus);
        let (_, p) = parse_with(b"c\t1\t2\tn\t0\t-\n", BedOpts::default(), 1).unwrap();
        assert_eq!(p.recs[0].strand(), Strand::Unknown);
    }

    // ---- threads: the same records, ids and errors whatever the count

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        }
        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }
    }

    /// A random BED6 text of about `lines` lines, with comments, CRLF and
    /// many chromosomes in runs.
    fn random_bed(seed: u64, lines: usize) -> Vec<u8> {
        let mut r = Rng(seed);
        let mut t = Vec::new();
        let mut chrom = 0;
        for _ in 0..lines {
            if r.below(50) == 0 {
                chrom = r.below(3000);
            }
            match r.below(200) {
                0 => t.extend_from_slice(b"# comment\n"),
                1 => t.push(b'\n'),
                _ => {}
            }
            let s = r.below(1 << 40);
            let e = s + r.below(5000);
            let st = ["+", "-", "."][r.below(3) as usize];
            let eol = if r.below(100) == 0 { "\r\n" } else { "\n" };
            t.extend_from_slice(format!("scaf_{chrom}\t{s}\t{e}\tf{s}\t0\t{st}{eol}").as_bytes());
        }
        t
    }

    /// Records with their names, the number of chromosomes, header lines.
    type Summary = (Vec<(Vec<u8>, Rec)>, usize, usize);

    fn summary(text: &[u8], threads: usize, opts: BedOpts) -> Result<Summary, ParseError> {
        let mut c = Chroms::new();
        let p = parse_bed(text, &mut c, opts, threads)?;
        let v = p.recs.iter().map(|r| (c.name(r.chrom).to_vec(), *r)).collect();
        Ok((v, c.len(), p.header.len()))
    }

    #[test]
    fn threads_agree() {
        // big enough for several parts (MIN_PART is 1 MiB)
        for seed in 1..4 {
            let text = random_bed(seed, 120_000);
            assert!(text.len() > 4 * MIN_PART);
            let opts = BedOpts { strand: true };
            let one = summary(&text, 1, opts).unwrap();
            for threads in [2, 3, 5, 8] {
                assert_eq!(summary(&text, threads, opts).unwrap(), one, "seed {seed} threads {threads}");
            }
        }
    }

    #[test]
    fn threads_report_the_same_first_error() {
        let mut r = Rng(99);
        for _ in 0..12 {
            let mut text = random_bed(r.next(), 80_000);
            // break a line somewhere, maybe twice
            for _ in 0..1 + r.below(2) {
                let at = r.below(text.len() as u64) as usize;
                let ls = memchr::memrchr(b'\n', &text[..at]).map_or(0, |i| i + 1);
                let bad: &[u8] = [&b"x\t9\t1\n"[..], b"x\t1\n", b"x\t-1\t2\t.\t0\t+\n", b"x\t1\t2\t\t0\t+\n"]
                    [r.below(4) as usize];
                text.splice(ls..ls, bad.iter().copied());
            }
            let one = summary(&text, 1, BedOpts::default()).unwrap_err();
            for threads in [2, 4, 7] {
                assert_eq!(summary(&text, threads, BedOpts::default()).unwrap_err(), one);
            }
        }
    }

    #[test]
    fn split_points_are_line_starts() {
        let text = random_bed(5, 50_000);
        for k in [1, 2, 3, 16, 1000] {
            let b = split_at_lines(&text, k);
            assert_eq!((b[0], *b.last().unwrap()), (0, text.len()));
            for w in b.windows(2) {
                assert!(w[0] < w[1]);
            }
            for &x in &b[1..b.len() - 1] {
                assert_eq!(text[x - 1], b'\n');
            }
        }
        assert_eq!(split_at_lines(b"", 4), [0, 0]);
        assert_eq!(split_at_lines(b"a\t1\t2", 4), [0, 5]);
    }

    // ---- differential: the parser against a deliberately naive one

    /// What a record must be: name, start, end, strand, renumber, line.
    type Want = (Vec<u8>, u64, u64, Strand, bool, Vec<u8>);

    /// Records, columns per line, header lines.
    type Got = Result<(Vec<Want>, usize, Vec<Vec<u8>>), ParseError>;

    /// The rules in the module docs, written as plainly as possible: split
    /// on '\n', drop a '\r', split on '\t'.
    fn naive(text: &[u8], strand: bool) -> Got {
        fn num(s: &[u8]) -> Option<u64> {
            if s.is_empty() || !s.iter().all(u8::is_ascii_digit) {
                return None;
            }
            let v: u128 = std::str::from_utf8(s).ok()?.parse().ok()?;
            (v <= crate::num::MAX_COORD as u128).then_some(v as u64)
        }
        let mut lines: Vec<&[u8]> = text.split(|&b| b == b'\n').collect();
        if text.ends_with(b"\n") || text.is_empty() {
            lines.pop();
        }
        let (mut out, mut first, mut header) = (Vec::new(), None::<usize>, Vec::new());
        for (i, raw) in lines.iter().enumerate() {
            let line_no = i as u64 + 1;
            let line = raw.strip_suffix(b"\r").unwrap_or(raw);
            let e = |kind| Err(ParseError { line: line_no, kind });
            if line.is_empty() {
                continue;
            }
            if is_header(line) {
                if first.is_none() {
                    header.push(line.to_vec());
                }
                continue;
            }
            let f: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
            let n = f.len();
            match first {
                None => first = Some(n),
                Some(m) if m != n => return e(ErrorKind::ColumnCount { expected: m, found: n }),
                Some(_) => {}
            }
            if n < 3 {
                return e(ErrorKind::TooFewColumns(n));
            }
            if let Some(i) = f.iter().position(|x| x.is_empty()) {
                return e(ErrorKind::EmptyField(i + 1));
            }
            let Some(s) = num(f[1]) else { return e(ErrorKind::BadStart) };
            let Some(en) = num(f[2]) else { return e(ErrorKind::BadEnd) };
            if en < s {
                return e(ErrorKind::EndBeforeStart { start: s, end: en });
            }
            let renumber = [f[1], f[2]].iter().any(|x| x.len() > 1 && x[0] == b'0');
            let st = match (strand && n >= 6).then(|| f[5]) {
                Some(b"+") => Strand::Plus,
                Some(b"-") => Strand::Minus,
                _ => Strand::Unknown,
            };
            out.push((f[0].to_vec(), s, en, st, renumber, line.to_vec()));
        }
        Ok((out, first.unwrap_or(0), header))
    }

    /// The parser's answer in the naive one's terms, cut into `k` parts.
    fn fast(text: &[u8], strand: bool, k: usize) -> Got {
        let mut c = Chroms::new();
        let p = parse_in_parts(text, &mut c, BedOpts { strand }, k)?;
        let recs = p
            .recs
            .iter()
            .map(|r| (c.name(r.chrom).to_vec(), r.start, r.end, r.strand(), r.renumber(), r.line(text).to_vec()))
            .collect();
        let header = p.header.iter().map(|&(a, b)| text[a..b].to_vec()).collect();
        Ok((recs, p.ncols, header))
    }

    /// A random line: mostly good BED6 (or BED3 for a whole file), with
    /// every kind of trouble now and then.
    fn random_line(r: &mut Rng, cols: usize, out: &mut Vec<u8>) {
        let chrom = ["chr1", "chr2", "chrom", "chr", "scaffold_12", "c", "Chr 1"][r.below(7) as usize];
        let s = match r.below(10) {
            0 => r.below(10),
            1 => r.below(1 << 62),
            _ => r.below(1_000_000),
        };
        let e = s.saturating_add(r.below(2000));
        let mut fields: Vec<Vec<u8>> = vec![chrom.into(), s.to_string().into(), e.to_string().into()];
        for i in 3..cols {
            fields.push(match i {
                5 => ["+", "-", ".", "x"][r.below(4) as usize].into(),
                _ => format!("v{}", r.below(100)).into(),
            });
        }
        match r.below(40) {
            0 => fields[1] = format!("0{s}").into(),
            1 => fields[2] = format!("+{e}").into(),
            2 => fields.swap(1, 2),
            3 => {
                fields.pop();
            }
            4 => fields.push(b"extra".to_vec()),
            5 => fields[r.below(cols as u64) as usize].clear(),
            6 => fields[1] = b"18446744073709551616".to_vec(),
            7 => fields[1] = b"9223372036854775807".to_vec(),
            _ => {}
        }
        let mut line = fields.join(&b'\t');
        match r.below(30) {
            0 => line = b"#comment\tx".to_vec(),
            1 => line = b"track name=x".to_vec(),
            2 => line = b"chrom\tstart\tend".to_vec(),
            3 => line.clear(),
            4 => line.push(b'\t'),
            5 => line.push(b'\r'),
            6 => line.insert(0, b' '),
            7 => {
                // a random byte anywhere
                let at = r.below(line.len() as u64 + 1) as usize;
                line.insert(at, (r.next() & 0xff) as u8);
            }
            _ => {}
        }
        out.extend_from_slice(&line);
        out.push(b'\n');
    }

    #[test]
    fn matches_naive_parser() {
        let mut r = Rng(2026);
        let mut ok = 0;
        for case in 0..3000 {
            let cols = [3, 6, 6, 12][r.below(4) as usize];
            let lines = 1 + r.below(if case % 10 == 0 { 400 } else { 12 }) as usize;
            let mut text = Vec::new();
            // mostly clean files, so that the end of a file is reached too
            let clean = r.below(3) == 0;
            for _ in 0..lines {
                if clean {
                    let s = r.below(1000);
                    text.extend_from_slice(format!("chr{}\t{s}\t{}\n", r.below(3), s + r.below(9)).as_bytes());
                } else {
                    random_line(&mut r, cols, &mut text);
                }
            }
            if r.below(4) == 0 {
                text.pop(); // no final newline
            }
            let strand = r.below(2) == 0;
            let want = naive(&text, strand);
            ok += want.is_ok() as usize;
            for k in [1, 2, 3, 7] {
                assert_eq!(fast(&text, strand, k), want, "case {case}, {k} parts:\n{}", String::from_utf8_lossy(&text));
            }
        }
        // both outcomes must be well represented, or the test tests little
        assert!((500..2500).contains(&ok), "{ok} of 3000 cases parsed");
    }
}
