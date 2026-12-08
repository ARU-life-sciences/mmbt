//! `mmbt merge`, which prints what
//! `bedtools merge -i F [-d N] [-s | -S +|-] [-c C -o O] [-delim D] [-prec P] [-header]`
//! prints.
//!
//! What bedtools 2.31.1 does (`FileRecordMergeMgr.cpp`, probed on
//! 2026-12-06), and so what this does:
//! - The input must be sorted: a chromosome may not come back after
//!   another, and starts may not go down within one. Chromosomes may come
//!   in any order.
//! - A record joins the interval being built if it is on the same
//!   chromosome and its start is at most the interval's end plus `-d`.
//!   Zero-length records count as one base wider on each side, here and
//!   in the end they give.
//! - A blank line ends the interval being built (bedtools' reader returns
//!   "no record", which merge takes as the end of the input).
//! - An interval of one record prints that record's coordinates; one of
//!   several prints the first record's start, widened if it was
//!   zero-length (so `-1` is possible), and the largest end.
//! - `-S +`/`-S -` merge one strand and drop the others; records of
//!   other strands still end the interval being built when they are past
//!   it. `-s` merges each strand separately, with bedtools' three
//!   priority queues and their order of output ([`StdPriorityQueue`]).
//!   Records of unknown strand are dropped. Whether a file has strands
//!   at all is decided by its first record, as bedtools' type checker does
//!   ([`strands_in`]).

use crate::chrom::{ChromId, Chroms};
use crate::ops::colops::{ColOps, is_numeric};
use crate::ops::{check_bed12, field, line_of};
use crate::par;
use crate::parse::bed::{Bed, BedOpts, HeaderRule, is_header, read_bed_at};
use crate::rec::{Rec, Strand};
use crate::sort::StdPriorityQueue;
use anyhow::{Result, bail};
use memchr::memchr;
use mmft::io::output::Out;
use std::path::Path;

/// Which strands to merge.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum StrandMode {
    /// all records together
    #[default]
    Any,
    /// `-s`: each strand on its own
    Each,
    /// `-S +`
    Plus,
    /// `-S -`
    Minus,
}

/// Options for [`merge`]: start from `MergeOpts::default()` (what
/// `bedtools merge` does without options, on [`crate::default_threads`]
/// threads) and set what differs.
///
/// ```
/// use mmbt::{ColOps, MergeOpts};
/// // bedtools merge -d 100 -c 5 -o mean
/// let mut opts = MergeOpts::default();
/// opts.distance = 100;
/// opts.ops = Some(ColOps::parse("5", "mean", ",", 10)?);
/// # Ok::<(), anyhow::Error>(())
/// ```
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct MergeOpts {
    /// `-d`: the largest gap that still merges (negative: the overlap
    /// needed)
    pub distance: i32,
    /// `-s`/`-S`
    pub strand: StrandMode,
    /// `-c`/`-o`
    pub ops: Option<ColOps>,
    /// `-header`
    pub header: bool,
    /// threads
    pub threads: usize,
}

impl Default for MergeOpts {
    fn default() -> MergeOpts {
        MergeOpts { distance: 0, strand: StrandMode::Any, ops: None, header: false, threads: crate::default_threads() }
    }
}

/// The start bedtools merges with (one less for a zero-length record).
#[inline(always)]
fn wstart(r: &Rec) -> i64 {
    r.wstart()
}

/// The end bedtools merges with (one more for a zero-length record).
#[inline(always)]
fn wend(r: &Rec) -> i64 {
    r.wend()
}

/// Whether a stranded merge sees strands in this file, decided by its
/// first record as bedtools' type checker does: column 6 when there are
/// six or more columns and the first record's is `+`, `-`, `.` or `*`;
/// none otherwise. bedGraph-like files (four columns, the fourth numeric)
/// and BED5 with a numeric fifth column are an error in bedtools.
pub fn strands_in(bed: &Bed) -> Result<bool> {
    let Some(r) = bed.recs.iter().next() else { return Ok(false) };
    let line = r.line(&bed.text);
    let has = match bed.ncols {
        4 | 5 if is_numeric(field(line, bed.ncols)) => {
            bail!(
                "{}: a stranded merge needs a strand column (column 6); bedtools also refuses this file",
                bed.name
            )
        }
        n if n >= 6 => matches!(field(line, 6), b"+" | b"-" | b"." | b"*"),
        _ => false,
    };
    Ok(has)
}


/// A group being built.
struct Open<'a> {
    /// its first record, and that record's index in the file
    first: &'a Rec,
    first_idx: usize,
    end: i64,
    /// how many records it has
    n: usize,
    /// the records, when operations need them
    members: Vec<&'a Rec>,
}

/// The linear merge (all strands together, or one strand), a record at a
/// time.
struct Scanner<'a> {
    d: i64,
    with_members: bool,
    cur: Option<Open<'a>>,
}

impl<'a> Scanner<'a> {
    /// Takes record `i`; `keep` says whether its strand is merged.
    /// `close` gets each finished group.
    #[inline]
    fn step(&mut self, i: usize, r: &'a Rec, keep: bool, close: &mut impl FnMut(&Open<'a>)) {
        if r.after_blank()
            && let Some(g) = self.cur.take()
        {
            close(&g);
        }
        let d = self.d;
        let joins = |g: &Open| r.chrom == g.first.chrom && wstart(r) <= g.end + d;
        if !keep {
            // a dropped record past the group still ends it
            if self.cur.as_ref().is_some_and(|g| !joins(g)) {
                close(&self.cur.take().expect("open"));
            }
            return;
        }
        match &mut self.cur {
            Some(g) if joins(g) => {
                g.end = g.end.max(wend(r));
                g.n += 1;
                if self.with_members {
                    g.members.push(r);
                }
            }
            _ => {
                let mut members = match self.cur.take() {
                    Some(mut g) => {
                        close(&g);
                        g.members.clear();
                        g.members
                    }
                    None => Vec::new(),
                };
                if self.with_members {
                    members.push(r);
                }
                self.cur = Some(Open { first: r, first_idx: i, end: wend(r), n: 1, members });
            }
        }
    }

    fn finish(&mut self, close: &mut impl FnMut(&Open<'a>)) {
        if let Some(g) = self.cur.take() {
            close(&g);
        }
    }
}

/// Prints merged intervals.
struct Printer<'a> {
    text: &'a [u8],
    chroms: &'a Chroms,
    ops: Option<&'a ColOps>,
    vals: Vec<&'a [u8]>,
    tmp: Vec<u8>,
    /// a non-numeric value a numeric operation met
    bad: Option<Vec<u8>>,
}

impl<'a> Printer<'a> {
    fn new(text: &'a [u8], chroms: &'a Chroms, ops: Option<&'a ColOps>) -> Self {
        Printer { text, chroms, ops, vals: Vec::new(), tmp: Vec::new(), bad: None }
    }

    /// One interval: `members` (if operations are asked for, else just
    /// its count) starting with `first`, with merged end `end`.
    fn put(&mut self, buf: &mut Vec<u8>, first: &Rec, end: i64, n: usize, members: &[&'a Rec]) {
        let (s, e) = if n == 1 { (first.start as i64, first.end as i64) } else { (wstart(first), end) };
        let mut b = itoa::Buffer::new();
        buf.extend_from_slice(self.chroms.name(first.chrom));
        buf.push(b'\t');
        buf.extend_from_slice(b.format(s).as_bytes());
        buf.push(b'\t');
        buf.extend_from_slice(b.format(e).as_bytes());
        if let Some(ops) = self.ops {
            self.tmp.clear();
            let text = self.text;
            if let Some(v) = ops.put(&mut self.tmp, members.len(), |k, col| field(members[k].line(text), col), &mut self.vals)
                && self.bad.is_none()
            {
                self.bad = Some(v);
            }
            // bedtools adds the tab only before a non-empty value
            if !self.tmp.is_empty() {
                buf.push(b'\t');
                buf.extend_from_slice(&self.tmp);
            }
        }
        buf.push(b'\n');
    }
}

/// A `close` callback for [`Scanner`] that prints each group.
fn closer<'a, 'b>(printer: &'b mut Printer<'a>, buf: &'b mut Vec<u8>) -> impl FnMut(&Open<'a>) + 'b {
    move |g| printer.put(buf, g.first, g.end, g.n, &g.members)
}

/// Records per output piece (about).
const PIECE: usize = 1 << 16;

/// `bedtools merge`: reads `input` (`-` for stdin) and writes the merged
/// intervals to `out`.
pub fn merge(input: impl AsRef<Path>, out: &mut Out, opts: &MergeOpts) -> Result<()> {
    let input = crate::text::file_or_stdin(input.as_ref());
    let threads = opts.threads.max(1);
    let stranded = opts.strand != StrandMode::Any;
    let mut chroms = Chroms::new();
    let bed = read_bed_at(input, &mut chroms, BedOpts { strand: stranded, header: HeaderRule::New }, threads)?;
    let text: &[u8] = &bed.text;
    if let Some(ops) = &opts.ops
        && !bed.recs.is_empty()
        && ops.max_col() > bed.ncols
    {
        bail!("column {} asked for, but {} has {} columns", ops.max_col(), bed.name, bed.ncols);
    }
    check_bed12(&bed)?;
    let has_strands = stranded && strands_in(&bed)?;
    let d = opts.distance as i64;
    let mode = opts.strand;
    let keep = move |r: &Rec| match mode {
        StrandMode::Any => true,
        StrandMode::Plus => has_strands && r.strand() == Strand::Plus,
        StrandMode::Minus => has_strands && r.strand() == Strand::Minus,
        StrandMode::Each => has_strands && r.strand() != Strand::Unknown,
    };

    // one pass over the records: the sort check, and (for the linear
    // merge) cut points at group starts about PIECE records apart, so that
    // the pieces can be merged and printed in parallel
    let n = bed.recs.len();
    let mut cuts = vec![0usize];
    {
        let mut seen = vec![false; chroms.len()];
        let mut prev: Option<(ChromId, u64)> = None;
        let mut sc = Scanner { d, with_members: false, cur: None };
        let mut cut = |g: &Open| {
            if g.first_idx >= cuts[cuts.len() - 1] + PIECE {
                cuts.push(g.first_idx);
            }
        };
        let linear = mode != StrandMode::Each;
        for (i, r) in bed.recs.iter().enumerate() {
            match prev {
                Some((c, s)) if c == r.chrom => {
                    if r.start < s {
                        bail!(
                            "{}:{}: not sorted: the start {} is below the start before it, {} (merge needs input sorted by chromosome, then start, as `mmbt sort` writes it)",
                            bed.name,
                            line_of(text, r.off()),
                            r.start,
                            s
                        );
                    }
                }
                _ => {
                    if seen[r.chrom.idx()] {
                        bail!(
                            "{}:{}: not sorted: chromosome {} comes back after another (merge needs input sorted by chromosome, then start, as `mmbt sort` writes it)",
                            bed.name,
                            line_of(text, r.off()),
                            String::from_utf8_lossy(chroms.name(r.chrom))
                        );
                    }
                    seen[r.chrom.idx()] = true;
                }
            }
            prev = Some((r.chrom, r.start));
            if linear {
                sc.step(i, r, keep(r), &mut cut);
            }
        }
    }
    cuts.push(n);

    // nothing is written before every check has passed
    let mut head = Vec::new();
    if opts.header {
        crate::ops::put_header(&mut head, text, &bed.header);
    }
    out.put(&head)?;

    let with_members = opts.ops.is_some();
    let bad = if mode == StrandMode::Each {
        let recs = bed.recs.to_vec();
        let mut printer = Printer::new(text, &chroms, opts.ops.as_ref());
        let mut buf = Vec::new();
        let mut err = None;
        if has_strands {
            merge_each(&recs, text, &chroms, d, |first, end, members| {
                printer.put(&mut buf, first, end, members.len(), members);
                if buf.len() >= 1 << 22 && err.is_none() {
                    err = out.put(&buf).err();
                    buf.clear();
                }
            });
        }
        if let Some(e) = err {
            return Err(e.into());
        }
        out.put(&buf)?;
        printer.bad
    } else {
        // the first non-numeric value in file order: (piece, value)
        let bads: std::sync::Mutex<Option<(usize, Vec<u8>)>> = std::sync::Mutex::new(None);
        par::ordered(
            cuts.len() - 1,
            threads,
            |p, buf| {
                let mut printer = Printer::new(text, &chroms, opts.ops.as_ref());
                let mut sc = Scanner { d, with_members, cur: None };
                {
                    let mut close = closer(&mut printer, buf);
                    for (k, r) in bed.recs.range(cuts[p], cuts[p + 1]).enumerate() {
                        sc.step(cuts[p] + k, r, keep(r), &mut close);
                    }
                    sc.finish(&mut close);
                }
                if let Some(v) = printer.bad {
                    let mut b = bads.lock().unwrap_or_else(|e| e.into_inner());
                    if b.as_ref().is_none_or(|(q, _)| p < *q) {
                        *b = Some((p, v));
                    }
                }
            },
            |b| out.put(b),
        )?;
        bads.into_inner().unwrap_or_else(|e| e.into_inner()).map(|(_, v)| v)
    };
    if let Some(v) = bad {
        eprintln!(
            "mmbt: warning: a numeric operation met the non-numeric value \"{}\" and printed . for its interval, as bedtools does",
            String::from_utf8_lossy(&v)
        );
    }
    Ok(())
}

/// The strand-separated merge (`-s`), as bedtools runs it: records come
/// from the file, or from three priority queues (forward, reverse,
/// unknown) where records that did not fit the interval being built wait.
/// `close(first, end, members)` gets each interval in bedtools' order.
pub fn merge_each<'a>(
    recs: &'a [Rec],
    text: &[u8],
    chroms: &Chroms,
    d: i64,
    mut close: impl FnMut(&'a Rec, i64, &[&'a Rec]),
) {
    let ranks = chroms.lex_ranks();
    // Record::operator> (chromosome names, then start, then end)
    let gt = |a: &Rec, b: &Rec| {
        if a.chrom != b.chrom {
            return ranks[a.chrom.idx()] > ranks[b.chrom.idx()];
        }
        if wstart(a) != wstart(b) {
            return wstart(a) > wstart(b);
        }
        wend(a) > wend(b)
    };
    let lt = |a: &Rec, b: &Rec| gt(b, a);
    // priority_queue<Record*, vector, RecordPtrSortDescFunctor>: top is the least
    let mk = || StdPriorityQueue::new(move |x: &u32, y: &u32| gt(&recs[*x as usize], &recs[*y as usize]));
    let mut queues = [mk(), mk(), mk()];
    let qi = |s: Strand| match s {
        Strand::Plus => 0,
        Strand::Minus => 1,
        Strand::Unknown => 2,
    };
    let mut file = FileReader { recs, text, next: 0, nulls: 0, counted: false, eof: false };
    let mut members: Vec<&'a Rec> = Vec::new();
    loop {
        if file.eof && queues.iter().all(|q| q.is_empty()) {
            break;
        }
        // getNextRecord: a start record from storage (the least of the
        // three tops, earlier queues winning ties), else from the file
        let mut start: Option<u32> = None;
        let mut min: Option<usize> = None;
        for (i, q) in queues.iter().enumerate() {
            if let Some(&t) = q.top()
                && min.is_none_or(|m| lt(&recs[t as usize], &recs[*queues[m].top().expect("not empty") as usize]))
            {
                min = Some(i);
            }
        }
        if let Some(m) = min {
            start = queues[m].pop();
        }
        let mut ended = false;
        while start.is_none() {
            match file.next() {
                None => {
                    ended = true;
                    break;
                }
                Some(i) if recs[i as usize].strand() == Strand::Unknown => continue,
                Some(i) => start = Some(i),
            }
        }
        if ended {
            continue;
        }
        let s = &recs[start.expect("found") as usize];
        let strand = s.strand();
        members.clear();
        members.push(s);
        let mut end = wend(s);
        loop {
            let (next, from_storage) = match queues[qi(strand)].pop() {
                Some(i) => (Some(i), true),
                None => (file.next(), false),
            };
            let Some(i) = next else { break };
            let r = &recs[i as usize];
            let unknown = r.strand() == Strand::Unknown;
            if r.chrom != s.chrom || wstart(r) > end + d {
                if !unknown {
                    queues[qi(r.strand())].push(i);
                }
                break;
            }
            if unknown {
                continue;
            }
            if !from_storage && r.strand() != strand {
                queues[qi(r.strand())].push(i);
                continue;
            }
            members.push(r);
            end = end.max(wend(r));
        }
        close(s, end, &members);
    }
}

/// The file side of bedtools' reader for `merge -s`: records in order,
/// with a "no record" for every blank line before one, and for the end.
struct FileReader<'a> {
    recs: &'a [Rec],
    text: &'a [u8],
    /// the next record
    next: usize,
    /// "no record"s still to give before it
    nulls: usize,
    /// whether the blank lines before `next` have been counted
    counted: bool,
    eof: bool,
}

impl FileReader<'_> {
    fn next(&mut self) -> Option<u32> {
        if self.next == self.recs.len() {
            self.eof = true;
            return None;
        }
        let r = &self.recs[self.next];
        if r.after_blank() && !self.counted {
            self.counted = true;
            self.nulls = self.blank_lines_before(self.next);
        }
        if self.nulls > 0 {
            self.nulls -= 1;
            return None;
        }
        self.next += 1;
        self.counted = false;
        Some((self.next - 1) as u32)
    }

    /// The blank lines between record `i - 1` (or the start) and record
    /// `i`: the lines there that are not headers (nothing else can be).
    fn blank_lines_before(&self, i: usize) -> usize {
        let from = if i == 0 {
            0
        } else {
            let p = &self.recs[i - 1];
            let e = (p.off() + p.len as u64) as usize;
            memchr(b'\n', &self.text[e..]).map_or(self.text.len(), |j| e + j + 1)
        };
        let gap = &self.text[from..self.recs[i].off() as usize];
        gap.split(|&b| b == b'\n')
            .take(memchr::memchr_iter(b'\n', gap).count())
            .filter(|l| {
                let n = l.iter().rposition(|&b| b != b'\r').map_or(0, |j| j + 1);
                !is_header(&l[..n])
            })
            .count()
    }
}
