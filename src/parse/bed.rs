//! BED: BED3 to BED12 with any extra columns (bedGraph is BED4), read the
//! way bedtools 2.31.1 reads it.
//!
//! Rules, each checked against bedtools 2.31.1 (`merge`, `intersect`,
//! `sort`) on 2026-12-06:
//! - Columns are separated by single tabs. Spaces inside a column are
//!   part of it.
//! - Every `\r` at the end of a line is dropped (it is not part of the
//!   line). A missing final newline is fine.
//! - Empty lines, and lines of nothing but whitespace, are blank: skipped,
//!   and the next record is marked [`Rec::after_blank`] (bedtools' `merge`
//!   ends the interval it is building at a blank line). bedtools 2.31.1
//!   errors on a whitespace-only line among the first few data lines (its
//!   type checker), and skips it further on; mmbt always skips it.
//! - Header lines are skipped anywhere in the file. Which lines they are
//!   depends on the bedtools reader matched ([`HeaderRule`]); the leading
//!   ones are kept for `--header`.
//! - A coordinate is digits (leading zeros allowed), or what bedtools'
//!   `str2chrPos` also accepts: `-0`, and digits with an exponent (`1e+05`,
//!   as R writes 100000), read as a double and truncated. Such lines are
//!   flagged [`Rec::renumber`], because bedtools prints the number again.
//! - Errors: fewer than 3 columns; a different number of columns from the
//!   first record; an empty column (two tabs in a row, or a tab at either
//!   end of the line); a start or end that is not a coordinate (`+1`, `-1`,
//!   ` 1`, `1.5e3`); an end before the start; a coordinate above
//!   `i64::MAX`.
//!
//! Parsing runs on several threads: the text is cut at line ends into a
//! part per thread, each part is parsed with its own chromosome table, and
//! the parts are joined in order, so ids, records and the line numbers in
//! errors are the same whatever the number of threads.

use crate::chrom::{ChromId, Chroms, NameMap};
use crate::num::{parse_coord_in, parse_coord_str2chrpos};
use crate::rec::{Rec, Recs, Strand};
use crate::text::{Text, display_name};
use crate::scan::tab_nl_masks;
use memchr::memchr;
use std::fmt;
use std::path::Path;

/// Which bedtools reader's header lines to skip.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum HeaderRule {
    /// The newer reader (`merge`, `intersect` and most commands):
    /// [`is_header`].
    #[default]
    New,
    /// The older reader that `sort` uses: [`is_header_old`].
    Old,
}

/// What to parse beyond the coordinates.
#[derive(Clone, Copy, Debug, Default)]
pub struct BedOpts {
    /// parse column 6 as the strand
    pub strand: bool,
    /// which lines are headers
    pub header: HeaderRule,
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

/// bedtools' `isHeaderLine` as built on x86_64 (`ParseTools.cpp`; the
/// generic version under `#else` differs): a line starting with `>`, `!`
/// or `#`; or, if it is longer than four bytes and ignoring case, one
/// starting with `browser`, `track` or `visibility` (or a prefix of them
/// running to the end of the line), `chrom` and a whitespace byte, or
/// `chr`, a space and a digit. So `chrom<TAB>start<TAB>end` and
/// `chrom<TAB>1<TAB>2` are headers, and so is `chr 1<TAB>5<TAB>10` (a
/// chromosome name with a space), but `chr<TAB>start` and `chr X` are not.
pub fn is_header(line: &[u8]) -> bool {
    let Some(&c) = line.first() else {
        return false;
    };
    if matches!(c, b'>' | b'!' | b'#') {
        return true;
    }
    if line.len() <= 4 {
        return false;
    }
    // C string semantics: an embedded NUL ends the line
    let at = |i: usize| line.get(i).copied().unwrap_or(0);
    let peek = u32::from_le_bytes([line[0], line[1], line[2], line[3]]) | 0x2020_2020;
    let (full, space, digit): (&[u8], bool, bool) = match peek {
        0x6f72_6863 => (b"chrom", true, false),
        // "chr " (the `chr<TAB>` case in the source can never match, as
        // the OR turns a tab into ')')
        0x2072_6863 => (b"chr", true, true),
        0x776f_7262 => (b"browser", false, false),
        0x6361_7274 => (b"track", false, false),
        0x6973_6976 => (b"visibility", false, false),
        _ => return false,
    };
    let mut i = 0;
    while i < full.len() && at(i) != 0 {
        if at(i).to_ascii_lowercase() != full[i] {
            return false;
        }
        i += 1;
    }
    if space {
        if !c_space(at(i)) {
            return false;
        }
        i += 1;
    }
    !digit || at(i).is_ascii_digit()
}

/// The header test of bedtools' older reader (`bedFile.cpp`, used by
/// `sort`): a line starting with `#`, `browser` or `track`, case
/// sensitive.
pub fn is_header_old(line: &[u8]) -> bool {
    line.starts_with(b"#") || line.starts_with(b"browser") || line.starts_with(b"track")
}

/// The header lines bedtools prints for `-header`, as byte ranges of
/// `text` (each without its line end). Newer reader: empty lines at the
/// very start are passed over, then the header is the run of header lines
/// up to the first line that is not one. Older reader (`sort`): the run of
/// header lines at the very start, with any `\r` kept.
pub fn leading_header(text: &[u8], rule: HeaderRule) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    let mut ls = 0;
    while ls < text.len() {
        let nl = memchr(b'\n', &text[ls..]).map_or(text.len(), |i| ls + i);
        let line = &text[ls..nl];
        match rule {
            HeaderRule::New => {
                let n = line.iter().rposition(|&b| b != b'\r').map_or(0, |i| i + 1);
                if n == 0 && out.is_empty() {
                    // skipped before the header is looked for
                } else if is_header(&line[..n]) {
                    out.push((ls, ls + n));
                } else {
                    break;
                }
            }
            HeaderRule::Old => {
                if is_header_old(line) {
                    out.push((ls, nl));
                } else {
                    break;
                }
            }
        }
        ls = nl + 1;
    }
    out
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
    /// whether a blank line follows the part's last record (or, with no
    /// records, is anywhere in the part)
    blank_end: bool,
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
    /// a blank line since the last record
    blank: bool,
}

impl PartParser<'_> {
    /// One line, `[ls, le_raw)` relative to the part, without its `\n`.
    #[inline(always)]
    fn line(&mut self, ls: usize, le_raw: usize, f: &Fields, line_no: u64) -> Result<(), ErrorKind> {
        let s = &self.text[self.lo..];
        let mut le = le_raw;
        while le > ls && s[le - 1] == b'\r' {
            le -= 1;
        }
        let line = &s[ls..le];
        if line.is_empty() {
            self.blank = true;
            return Ok(());
        }
        let header = match self.opts.header {
            HeaderRule::New => is_header(line),
            HeaderRule::Old => is_header_old(line),
        };
        if header {
            return Ok(());
        }
        match self.record(ls, le, f, line_no) {
            Ok(()) => Ok(()),
            Err(kind) => self.not_a_record(ls, le, line_no, kind),
        }
    }

    /// A line that failed as a record: blank if it is all whitespace (it
    /// can't be a record then), else the error.
    #[cold]
    fn not_a_record(&mut self, ls: usize, le: usize, line_no: u64, kind: ErrorKind) -> Result<(), ErrorKind> {
        let line = &self.text[self.lo + ls..self.lo + le];
        if line.iter().all(|&b| c_space(b)) {
            if matches!(self.part.first, Some((l, _)) if l == line_no) {
                self.part.first = None;
            }
            self.blank = true;
            return Ok(());
        }
        Err(kind)
    }

    /// A line that is not empty and not a header: a record or an error.
    #[inline(always)]
    fn record(&mut self, ls: usize, le: usize, f: &Fields, line_no: u64) -> Result<(), ErrorKind> {
        let s = &self.text[self.lo..];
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
        let (start, end, odd) =
            match (parse_coord_in(self.text, lo + sa, lo + sb), parse_coord_in(self.text, lo + ea, lo + eb)) {
                (Some(a), Some(b)) => (a, b, false),
                _ => {
                    let a = parse_coord_str2chrpos(&s[sa..sb]).ok_or(ErrorKind::BadStart)?;
                    let b = parse_coord_str2chrpos(&s[ea..eb]).ok_or(ErrorKind::BadEnd)?;
                    (a, b, true)
                }
            };
        let (sf, ef) = (&s[sa..sb], &s[ea..eb]);
        if end < start {
            return Err(ErrorKind::EndBeforeStart { start, end });
        }
        let renumber = odd || (sf.len() > 1 && sf[0] == b'0') || (ef.len() > 1 && ef[0] == b'0');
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
        let mut r = Rec::new(ChromId(id), start, end, (self.lo + ls) as u64, len, strand, renumber);
        if self.blank {
            r = r.with_after_blank();
            self.blank = false;
        }
        self.part.recs.push(r);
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
    parse_part_into(text, lo, hi, opts, Vec::with_capacity((hi - lo) / 24 + 1))
}

/// [`parse_part`] into `recs` (cleared first), to reuse its memory.
fn parse_part_into(text: &[u8], lo: usize, hi: usize, opts: BedOpts, mut recs: Vec<Rec>) -> Part {
    let s = &text[lo..hi];
    recs.clear();
    recs.reserve(s.len() / 24 + 1);
    let mut pp = PartParser {
        text,
        lo,
        opts,
        part: Part {
            recs,
            names: Vec::new(),
            lines: 0,
            first: None,
            blank_end: false,
            err: None,
        },
        local: NameMap::default(),
        last: None,
        blank: false,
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
    pp.part.blank_end = pp.blank;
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
    /// the header lines bedtools prints for `-header` ([`leading_header`])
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
    join_parts(text, parts, chroms, opts.header)
}

/// Joins parsed parts in order: the first error (with its line number in
/// the whole text), column counts checked across parts, local chromosome
/// ids replaced by ids in `chroms`.
fn join_parts(text: &[u8], mut parts: Vec<Part>, chroms: &mut Chroms, rule: HeaderRule) -> Result<Parsed, ParseError> {
    let mut before = 0u64;
    let mut ncols: Option<usize> = None;
    for p in &parts {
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
    // a blank line at the end of one part comes before the next record
    let mut carry = false;
    for p in &mut parts {
        if let Some(r) = p.recs.first_mut() {
            if carry {
                *r = r.with_after_blank();
            }
            carry = p.blank_end;
        } else {
            carry |= p.blank_end;
        }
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
    Ok(Parsed { recs: Recs::from_segs(segs), ncols: ncols.unwrap_or(0), header: leading_header(text, rule) })
}

/// A chunk of whole lines parsed on its own, as a file read as a stream is
/// ([`crate::stream`]): records with ids in a shared table, and what is
/// needed to join the chunk to the ones before it (as [`join_parts`]
/// joins parts).
pub(crate) struct ChunkParse {
    /// records, offsets into the chunk
    pub recs: Vec<Rec>,
    /// lines in the chunk (up to and including an error's line)
    pub lines: u64,
    /// the first record's line (in the chunk) and column count
    pub first: Option<(u64, usize)>,
    /// whether a blank line follows the last record (or, with no records,
    /// is anywhere in the chunk)
    pub blank_end: bool,
    /// the first error, with its line in the chunk
    pub err: Option<ParseError>,
}

/// Parses a chunk of whole lines into `recs` (its memory reused), putting
/// new chromosome names into `chroms`.
pub(crate) fn parse_chunk(text: &[u8], opts: BedOpts, chroms: &std::sync::Mutex<Chroms>, recs: Vec<Rec>) -> ChunkParse {
    let mut p = parse_part_into(text, 0, text.len(), opts, recs);
    if !p.names.is_empty() {
        let map: Vec<ChromId> = {
            let mut c = chroms.lock().unwrap_or_else(|e| e.into_inner());
            p.names.iter().map(|&(a, b)| c.intern(&text[a..b])).collect()
        };
        if map.iter().enumerate().any(|(i, c)| c.idx() != i) {
            for r in p.recs.iter_mut() {
                r.chrom = map[r.chrom.idx()];
            }
        }
    }
    ChunkParse { recs: p.recs, lines: p.lines, first: p.first, blank_end: p.blank_end, err: p.err }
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
    /// the header lines bedtools prints for `-header`, as byte ranges of
    /// `text`
    pub header: Vec<(usize, usize)>,
}

/// Reads a BED file (`-` for stdin; plain, gzip, BGZF or zstd) on
/// `threads` threads, adding new chromosome names to `chroms`. Errors
/// name the file and line.
pub fn read_bed(path: impl AsRef<Path>, chroms: &mut Chroms, opts: BedOpts, threads: usize) -> anyhow::Result<Bed> {
    read_bed_at(crate::text::file_or_stdin(path.as_ref()), chroms, opts, threads)
}

/// [`read_bed`], with `None` for stdin.
pub(crate) fn read_bed_at(
    path: Option<&Path>,
    chroms: &mut Chroms,
    opts: BedOpts,
    threads: usize,
) -> anyhow::Result<Bed> {
    let text = Text::load_at(path, threads)?;
    let name = display_name(path);
    let p = parse_bed(&text, chroms, opts, threads)
        .map_err(|e| anyhow::anyhow!("{name}:{}: {}", e.line, e.kind))?;
    mmio::log::detail!(
        "read {name}: {} records ({})",
        mmio::log::fmt::count(p.recs.len() as u64),
        mmio::log::fmt::bytes(text.len() as u64)
    );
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
        // "chr " and a digit starts a header line for the newer reader
        // (merge and intersect drop the line), not for sort's older one
        let (v, _) = parse("chr 1\t1\t15\n").unwrap();
        assert!(v.is_empty());
        let old = BedOpts { header: HeaderRule::Old, ..BedOpts::default() };
        let (v, _) = parse_with(b"chr 1\t1\t15\n", old, 1).unwrap();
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
        // the x86_64 isHeaderLine, as probed on bedtools 2.31.1 `merge`
        for h in [
            "#x", ">x", "!x", "track", "TRACK name=a", "trackhub", "browser position", "brows",
            "visibility full", "chrom\tstart\tend", "CHROM start", "chrom ", "chrom\t", "chrom\t1\t2",
            "chr 1\t5\t10", "Chr 9", "#", ">",
        ] {
            assert!(is_header(h.as_bytes()), "{h:?}");
        }
        for d in [
            "chr\tstart\tend", "chr1\t1\t2", "chr\t1\t2", "chromosome\t1\t2", "scaffold\t1\t2", " #x", "", "Chr x",
            "chr X\t0\t10", "trac", "chro", "chrom", "chromX", "chr\x001\t2",
        ] {
            assert!(!is_header(d.as_bytes()), "{d:?}");
        }
        assert!(is_header_old(b"#x") && is_header_old(b"track") && is_header_old(b"browserx"));
        assert!(!is_header_old(b"Track") && !is_header_old(b"chrom\tstart") && !is_header_old(b">x"));
    }

    #[test]
    fn leading_header_rules() {
        let new = |t: &str| -> Vec<String> {
            leading_header(t.as_bytes(), HeaderRule::New).iter().map(|&(a, b)| t[a..b].to_string()).collect()
        };
        let old = |t: &str| -> Vec<String> {
            leading_header(t.as_bytes(), HeaderRule::Old).iter().map(|&(a, b)| t[a..b].to_string()).collect()
        };
        assert_eq!(new("#a\r\ntrack x\nchr1\t1\t2\n#b\n"), ["#a", "track x"]);
        assert_eq!(new("\n\n#a\nchr1\t1\t2\n"), ["#a"]);
        assert_eq!(new("#a\n\n#b\nchr1\t1\t2\n"), ["#a"]);
        assert_eq!(new(" \n#a\n"), Vec::<String>::new());
        assert_eq!(new("#only"), ["#only"]);
        assert_eq!(old("#a\r\ntrack x\nTrack y\n"), ["#a\r", "track x"]);
        assert_eq!(old("\n#a\n"), Vec::<String>::new());
    }

    #[test]
    fn blank_lines_mark_the_next_record() {
        let t = "chr1\t0\t10\n\nchr1\t5\t20\n#c\nchr1\t6\t9\n \t\nchr1\t7\t9\n\r\nchr1\t8\t9\n";
        let (_, p) = parse(t).unwrap();
        let b: Vec<bool> = p.recs.iter().map(|r| r.after_blank()).collect();
        assert_eq!(b, [false, true, false, true, true]);
        // a whitespace-only line before the first record does not set the columns
        let (v, p) = parse("  \nchr1\t0\t10\tx\n").unwrap();
        assert_eq!((v.len(), p.ncols, p.recs[0].after_blank()), (1, 4, true));
    }

    #[test]
    fn str2chrpos_coordinates() {
        let (v, p) = parse("chr1\t1e3\t1e+05\nchr1\t-0\t15e-1\n").unwrap();
        assert_eq!(v, [iv("chr1", 1000, 100_000), iv("chr1", 0, 1)]);
        assert!(p.recs.iter().all(|r| r.renumber()));
        assert_eq!(err("chr1\t1.5e3\t2000\n").kind, ErrorKind::BadStart);
        assert_eq!(err("chr1\t0\t1e\n").kind, ErrorKind::BadEnd);
    }

    #[test]
    fn strand_when_asked() {
        let opts = BedOpts { strand: true, ..BedOpts::default() };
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
            let opts = BedOpts { strand: true, ..BedOpts::default() };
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

    /// What a record must be: name, start, end, strand, renumber, after a
    /// blank line, line.
    type Want = (Vec<u8>, u64, u64, Strand, bool, bool, Vec<u8>);

    /// Records, columns per line, header lines.
    type Got = Result<(Vec<Want>, usize, Vec<Vec<u8>>), ParseError>;

    /// The rules in the module docs, written as plainly as possible: split
    /// on '\n', drop a '\r', split on '\t'.
    fn naive(text: &[u8], strand: bool, rule: HeaderRule) -> Got {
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
        // header capture: done once any line other than a header (or an
        // empty line before the first header) is seen
        let (mut blank, mut in_header, mut seen_other) = (false, false, false);
        for (i, raw) in lines.iter().enumerate() {
            let line_no = i as u64 + 1;
            let mut line: &[u8] = raw;
            while let Some(l) = line.strip_suffix(b"\r") {
                line = l;
            }
            let e = |kind| Err(ParseError { line: line_no, kind });
            if line.is_empty() || line.iter().all(|&b| b" \t\x0b\x0c\r".contains(&b)) {
                blank = true;
                if line.is_empty() && !in_header && header.is_empty() && !seen_other {
                    // empty lines before the header are passed over
                } else {
                    seen_other = true;
                }
                in_header = false;
                continue;
            }
            if rule == HeaderRule::Old && is_header_old(line) {
                continue;
            }
            if rule == HeaderRule::New && is_header(line) {
                if !seen_other {
                    header.push(line.to_vec());
                    in_header = true;
                }
                continue;
            }
            seen_other = true;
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
            let (s, en) = match (num(f[1]), num(f[2])) {
                (Some(s), Some(en)) => (s, en),
                _ => {
                    let Some(s) = crate::num::parse_coord_str2chrpos(f[1]) else { return e(ErrorKind::BadStart) };
                    let Some(en) = crate::num::parse_coord_str2chrpos(f[2]) else { return e(ErrorKind::BadEnd) };
                    (s, en)
                }
            };
            if en < s {
                return e(ErrorKind::EndBeforeStart { start: s, end: en });
            }
            let renumber = [f[1], f[2]].iter().any(|x| (x.len() > 1 && x[0] == b'0') || !x.iter().all(u8::is_ascii_digit));
            let st = match (strand && n >= 6).then(|| f[5]) {
                Some(b"+") => Strand::Plus,
                Some(b"-") => Strand::Minus,
                _ => Strand::Unknown,
            };
            out.push((f[0].to_vec(), s, en, st, renumber, blank, line.to_vec()));
            blank = false;
        }
        if rule == HeaderRule::Old {
            // the run of header lines at the very start, '\r' and all
            header = text.split(|&b| b == b'\n').take_while(|l| is_header_old(l)).map(<[u8]>::to_vec).collect();
            if text.ends_with(b"\n") && header.len() == lines.len() + 1 {
                header.pop();
            }
        }
        Ok((out, first.unwrap_or(0), header))
    }

    /// The parser's answer in the naive one's terms, cut into `k` parts.
    fn fast(text: &[u8], strand: bool, rule: HeaderRule, k: usize) -> Got {
        let mut c = Chroms::new();
        let p = parse_in_parts(text, &mut c, BedOpts { strand, header: rule }, k)?;
        let recs = p
            .recs
            .iter()
            .map(|r| {
                (c.name(r.chrom).to_vec(), r.start, r.end, r.strand(), r.renumber(), r.after_blank(), r.line(text).to_vec())
            })
            .collect();
        let header = p.header.iter().map(|&(a, b)| text[a..b].to_vec()).collect();
        Ok((recs, p.ncols, header))
    }

    /// A random line: mostly good BED6 (or BED3 for a whole file), with
    /// every kind of trouble now and then.
    fn random_line(r: &mut Rng, cols: usize, out: &mut Vec<u8>) {
        let chrom = ["chr1", "chr2", "chrom", "chr", "scaffold_12", "c", "Chr 1", "chr X"][r.below(8) as usize];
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
            8 => fields[1] = ["1e3", "-0", "1e+05", "15e-1", "1.5e3", "1e", "-1e2"][r.below(7) as usize].into(),
            9 => fields[2] = ["2e9", "-0", "1E2"][r.below(3) as usize].into(),
            _ => {}
        }
        let mut line = fields.join(&b'\t');
        match r.below(30) {
            0 => line = [&b"#comment\tx"[..], b"track name=x", b"Track x", b">x", b"browser"][r.below(5) as usize].to_vec(),
            1 => line = b"track name=x".to_vec(),
            2 => line = b"chrom\tstart\tend".to_vec(),
            3 => line.clear(),
            4 => line.push(b'\t'),
            5 => line.push(b'\r'),
            6 => line.insert(0, b' '),
            8 => line = [&b"  "[..], b"\t", b" \t ", b"\r", b"\x0b"][r.below(5) as usize].to_vec(),
            9 => line.extend_from_slice(b"\r\r"),
            10 => line = b"chrom\t1\t2".to_vec(),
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
            let rule = if r.below(3) == 0 { HeaderRule::Old } else { HeaderRule::New };
            let want = naive(&text, strand, rule);
            ok += want.is_ok() as usize;
            for k in [1, 2, 3, 7] {
                let got = fast(&text, strand, rule, k);
                assert_eq!(got, want, "case {case}, {rule:?}, {k} parts:\n{}", String::from_utf8_lossy(&text));
            }
        }
        // both outcomes must be well represented, or the test tests little
        assert!((500..2500).contains(&ok), "{ok} of 3000 cases parsed");
    }
}
