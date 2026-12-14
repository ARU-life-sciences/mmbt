//! A BED file read as a stream of chunks, for commands that need to hold
//! only a window of it (`intersect --sorted`).
//!
//! The text is read in chunks of whole lines (about [`CHUNK`] bytes); each
//! chunk is parsed on its own (on the pool's threads when there is one),
//! and the chunks are then taken in order and joined as [`read_bed`] joins
//! the parts it parses in parallel: the first error by line, column counts
//! checked across chunks, a blank line at the end of one chunk carried to
//! the next record. Each chunk is also checked to be sorted as `--sorted`
//! needs, as bedtools checks each record it reads.
//!
//! [`read_bed`]: crate::parse::bed::read_bed

use crate::chrom::{ChromId, Chroms};
use crate::ops::{BedType, bed12_fault, bed12_message, line_of};
use crate::parse::bed::{BedOpts, HeaderRule, ParseError, is_header, is_header_old, parse_chunk};
use crate::pipe::{HaltOnPanic, Halt, Pool, Slots, lock};
use mmio::log::Progress;
use crate::rec::Rec;
use crate::text::{Chunks, display_name};
use anyhow::{Result, bail};
use std::collections::VecDeque;
use std::path::Path;
use std::sync::Mutex;
use std::thread::Scope;

/// The size of the chunks read. Smaller chunks were faster as well as
/// smaller (2026-12-07, 900k-line files: `join` 0.29 s on one thread with
/// 256 KiB, 0.41 s with 1 MiB, as a chunk's output then stays in cache).
const CHUNK: usize = 256 << 10;

/// The size of the chunks read: [`CHUNK`], or for tests `MMBT_CHUNK_BYTES`
/// (tiny chunks put chunk ends everywhere).
pub(crate) fn chunk_size() -> usize {
    static SIZE: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *SIZE.get_or_init(|| {
        std::env::var("MMBT_CHUNK_BYTES").ok().and_then(|v| v.parse().ok()).filter(|&n| n > 0).unwrap_or(CHUNK)
    })
}

/// The error of a part of a pipeline that stopped because another part
/// failed (that part's error is the one to report).
#[derive(Debug)]
pub(crate) struct Halted;

impl std::fmt::Display for Halted {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str("stopped")
    }
}

impl std::error::Error for Halted {}

/// Chunks of a file, joined and checked, in order.
#[derive(Default)]
pub(crate) struct Chunk {
    /// the text: whole lines
    pub text: Vec<u8>,
    /// the records, offsets into `text`, ids into the shared table
    pub recs: Vec<Rec>,
    /// lines in the file before this chunk
    pub first_line: u64,
    /// records in the file before this chunk
    pub base: u64,
    /// where the chromosome changes: the records whose chromosome is not
    /// the one of the record before them in the file
    pub trans: Vec<(u32, ChromId)>,
    /// the first record that comes after a blank line
    pub blank: Option<u32>,
    /// the highest chromosome id in the chunk
    pub max_chrom: u32,
}

impl Chunk {
    /// The line number of record `r` of this chunk (for messages).
    pub(crate) fn line(&self, r: &Rec) -> u64 {
        self.first_line + line_of(&self.text, r.off()) as u64
    }
}

/// A chunk as a worker parsed it, before it is joined to the ones before.
pub(crate) struct Piece {
    text: Vec<u8>,
    recs: Vec<Rec>,
    lines: u64,
    first: Option<(u64, usize)>,
    blank_end: bool,
    err: Option<ParseError>,
    trans: Vec<(u32, ChromId)>,
    /// the first record whose start is below the one before it on the same
    /// chromosome (in the chunk)
    unsorted: Option<u32>,
    blank: Option<u32>,
    max_chrom: u32,
}

/// Buffers for a chunk, to reuse.
type Bufs = (Vec<u8>, Vec<Rec>, Vec<(u32, ChromId)>);

fn make_piece(text: Vec<u8>, recs: Vec<Rec>, mut trans: Vec<(u32, ChromId)>, opts: BedOpts, chroms: &Mutex<Chroms>) -> Piece {
    let p = parse_chunk(&text, opts, chroms, recs);
    trans.clear();
    let (mut unsorted, mut blank, mut max_chrom) = (None, None, 0);
    let mut prev: Option<&Rec> = None;
    for (i, r) in p.recs.iter().enumerate() {
        let i = i as u32;
        if blank.is_none() && r.after_blank() {
            blank = Some(i);
        }
        match prev {
            Some(q) if q.chrom == r.chrom => {
                if unsorted.is_none() && r.start < q.start {
                    unsorted = Some(i);
                }
            }
            _ => trans.push((i, r.chrom)),
        }
        max_chrom = max_chrom.max(r.chrom.0);
        prev = Some(r);
    }
    Piece {
        text,
        recs: p.recs,
        lines: p.lines,
        first: p.first,
        blank_end: p.blank_end,
        err: p.err,
        trans,
        unsorted,
        blank,
        max_chrom,
    }
}

/// What two threads share for one stream: the parsed pieces in order, and
/// buffers to reuse.
pub(crate) struct Shared<'h> {
    pieces: Slots<'h, Result<Piece>>,
    free: Mutex<Vec<Bufs>>,
}

impl<'h> Shared<'h> {
    pub(crate) fn new(halt: &'h Halt) -> Shared<'h> {
        Shared { pieces: Slots::new(halt), free: Mutex::new(Vec::new()) }
    }

    fn take_free(&self) -> Bufs {
        lock(&self.free).pop().unwrap_or_default()
    }

    /// Gives back a chunk's buffers.
    pub(crate) fn recycle(&self, text: Vec<u8>, recs: Vec<Rec>, trans: Vec<(u32, ChromId)>) {
        let mut f = lock(&self.free);
        if f.len() < 64 {
            f.push((text, recs, trans));
        }
    }
}

/// How a stream is read and checked.
#[derive(Clone, Debug)]
pub(crate) struct StreamOpts {
    pub bed: BedOpts,
    /// with a genome file: its chromosome count (ids `0..n` are its, in
    /// its order) and its name
    pub genome: Option<(usize, String)>,
    /// collect the leading header lines (`-header`)
    pub header: bool,
    /// chunks parsed ahead of the reader of the stream
    pub ahead: u64,
}

/// Where the parsed pieces come from.
enum Src {
    /// read and parsed on demand, on the caller's thread
    Here(Chunks),
    /// read by a thread of its own and parsed on the pool
    Pool,
    /// none left
    Done,
}

/// How far the leading header has been read.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Head {
    /// no line yet but empty ones
    Start,
    /// in the header
    In,
    /// past it
    Done,
}

/// A BED file read as checked chunks, in order.
pub(crate) struct BedStream<'a> {
    pub name: String,
    src: Src,
    sh: &'a Shared<'a>,
    chroms: &'a Mutex<Chroms>,
    opts: StreamOpts,
    /// chunks read ahead by [`BedStream::prime`]
    queue: VecDeque<Chunk>,
    lines: u64,
    nrecs: u64,
    ncols: Option<usize>,
    /// a blank line at the end of what has been read so far
    carry: bool,
    head: Head,
    header: Vec<u8>,
    /// the first record's line
    first: Option<Vec<u8>>,
    btype: BedType,
    /// chromosomes whose records have begun
    started: Vec<bool>,
    /// the last record's chromosome and start
    last: Option<(ChromId, u64)>,
}

impl<'a> BedStream<'a> {
    fn new(name: String, src: Src, sh: &'a Shared<'a>, chroms: &'a Mutex<Chroms>, opts: StreamOpts) -> BedStream<'a> {
        BedStream {
            name,
            src,
            sh,
            chroms,
            opts,
            queue: VecDeque::new(),
            lines: 0,
            nrecs: 0,
            ncols: None,
            carry: false,
            head: Head::Start,
            header: Vec::new(),
            first: None,
            btype: BedType::Bed3,
            started: Vec::new(),
            last: None,
        }
    }

    /// `path` (`None` or `-` for stdin), read and parsed on the caller's
    /// thread as chunks are asked for.
    pub(crate) fn here(
        path: Option<&Path>,
        sh: &'a Shared<'a>,
        chroms: &'a Mutex<Chroms>,
        opts: StreamOpts,
        threads: usize,
        progress: &Progress,
    ) -> Result<BedStream<'a>> {
        let src = Chunks::open(path, threads, chunk_size(), progress)?;
        Ok(BedStream::new(display_name(path), Src::Here(src), sh, chroms, opts))
    }

    /// `path`, read by a thread of its own and parsed on `pool`, up to
    /// `opts.ahead` chunks ahead.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn spawn<'s, 'p>(
        scope: &'s Scope<'s, '_>,
        pool: &'p Pool<'a>,
        path: Option<&Path>,
        sh: &'a Shared<'a>,
        chroms: &'a Mutex<Chroms>,
        opts: StreamOpts,
        threads: usize,
        progress: &Progress,
    ) -> Result<BedStream<'a>>
    where
        'a: 's,
        'p: 's,
    {
        let mut src = Chunks::open(path, threads, chunk_size(), progress)?;
        let name = display_name(path);
        let (bed, ahead, label) = (opts.bed, opts.ahead.max(1), name.clone());
        scope.spawn(move || {
            let _guard = HaltOnPanic(sh.pieces.halt());
            let mut seq = 0u64;
            loop {
                if !sh.pieces.room(seq, ahead) {
                    return;
                }
                let (mut text, recs, trans) = sh.take_free();
                match src.next_into(&mut text) {
                    Ok(true) => {
                        pool.submit(Box::new(move || {
                            sh.pieces.put(seq, Ok(make_piece(text, recs, trans, bed, chroms)));
                        }));
                        seq += 1;
                    }
                    Ok(false) => {
                        sh.pieces.finish(seq);
                        return;
                    }
                    Err(e) => {
                        sh.pieces.put(seq, Err(anyhow::anyhow!("cannot read {label}: {e}")));
                        sh.pieces.finish(seq + 1);
                        return;
                    }
                }
            }
        });
        Ok(BedStream::new(name, Src::Pool, sh, chroms, opts))
    }

    /// The next piece as parsed, in order; `None` at the end.
    fn piece(&mut self) -> Result<Option<Piece>> {
        match &mut self.src {
            Src::Done => Ok(None),
            Src::Here(src) => {
                let (mut text, recs, trans) = self.sh.take_free();
                if !src.next_into(&mut text).map_err(|e| anyhow::anyhow!("cannot read {}: {e}", self.name))? {
                    self.src = Src::Done;
                    return Ok(None);
                }
                Ok(Some(make_piece(text, recs, trans, self.opts.bed, self.chroms)))
            }
            Src::Pool => match self.sh.pieces.take() {
                Some(p) => p.map(Some),
                None if self.sh.pieces_halted() => Err(Halted.into()),
                None => {
                    self.src = Src::Done;
                    Ok(None)
                }
            },
        }
    }

    /// Reads ahead until the first record (or the end), so that the file's
    /// type and header are known.
    pub(crate) fn prime(&mut self) -> Result<()> {
        while self.first.is_none() {
            match self.fetch()? {
                Some(c) => self.queue.push_back(c),
                None => break,
            }
        }
        Ok(())
    }

    /// The next chunk with records, checked; `None` at the end.
    pub(crate) fn next(&mut self) -> Result<Option<Chunk>> {
        if let Some(c) = self.queue.pop_front() {
            return Ok(Some(c));
        }
        self.fetch()
    }

    /// The file's type, from its first record ([`BedStream::prime`] first).
    pub(crate) fn bed_type(&self) -> BedType {
        self.btype
    }

    /// Its column count (0 if it has no records).
    pub(crate) fn ncols(&self) -> usize {
        self.ncols.unwrap_or(0)
    }

    /// The leading header lines, each with a newline ([`BedStream::prime`]
    /// first; a header longer than what that reads is cut short).
    pub(crate) fn header(&self) -> &[u8] {
        &self.header
    }

    /// The number of records read so far.
    pub(crate) fn records(&self) -> u64 {
        self.nrecs
    }

    /// Gives back a chunk's buffers.
    pub(crate) fn recycle(&self, c: Chunk) {
        self.sh.recycle(c.text, c.recs, c.trans);
    }

    fn cname(&self, c: ChromId) -> String {
        String::from_utf8_lossy(lock(self.chroms).name(c)).into_owned()
    }

    /// Takes the next piece and joins it to what came before.
    fn fetch(&mut self) -> Result<Option<Chunk>> {
        loop {
            let Some(p) = self.piece()? else { return Ok(None) };
            let name = &self.name;
            if let Some((l, nc)) = p.first {
                match self.ncols {
                    None => self.ncols = Some(nc),
                    Some(n) if n != nc => {
                        bail!(
                            "{name}:{}: {}",
                            self.lines + l,
                            crate::parse::bed::ErrorKind::ColumnCount { expected: n, found: nc }
                        );
                    }
                    Some(_) => {}
                }
            }
            // a parse error ends the chunk's records: a fault in those comes
            // first, as bedtools reports the first faulty line
            let perr = p.err.as_ref().map(|e| (self.lines + e.line, anyhow::anyhow!("{name}:{}: {}", self.lines + e.line, e.kind)));
            if self.head != Head::Done && self.opts.header {
                self.read_header(&p.text);
            }
            let Piece { text, mut recs, lines, blank_end, trans, unsorted, mut blank, max_chrom, .. } = p;
            let mut c = Chunk { text, recs: Vec::new(), first_line: self.lines, base: self.nrecs, trans, blank: None, max_chrom };
            self.lines += lines;
            if recs.is_empty() {
                if let Some((_, e)) = perr {
                    return Err(e);
                }
                self.carry |= blank_end;
                c.recs = recs;
                self.recycle(c);
                continue;
            }
            if self.carry {
                recs[0] = recs[0].with_after_blank();
                blank = Some(0);
            }
            self.carry = blank_end;
            c.blank = blank;
            c.recs = recs;
            self.nrecs += c.recs.len() as u64;
            if self.first.is_none() {
                self.first = Some(c.recs[0].line(&c.text).to_vec());
                self.btype = BedType::of_line(self.first.as_deref(), self.ncols());
            }
            // the first faulty line wins (on one line: the parse error, then
            // BED12's columns, then the order)
            let mut faults: Vec<(u64, anyhow::Error)> = perr.into_iter().collect();
            if self.btype == BedType::Bed12
                && let Some(f) = c.recs.iter().find_map(|r| {
                    bed12_fault(r.line(&c.text))
                        .map(|(col, v)| (c.line(r), anyhow::anyhow!("{}:{}: {}", self.name, c.line(r), bed12_message(col, v))))
                })
            {
                faults.push(f);
            }
            faults.extend(self.check_sorted(&mut c, unsorted));
            if let Some((_, e)) = faults.into_iter().min_by_key(|f| f.0) {
                return Err(e);
            }
            return Ok(Some(c));
        }
    }

    /// The leading header lines of the first chunks, as
    /// [`crate::parse::bed::leading_header`] finds them in a whole text.
    fn read_header(&mut self, text: &[u8]) {
        let mut ls = 0;
        while ls < text.len() && self.head != Head::Done {
            let nl = memchr::memchr(b'\n', &text[ls..]).map_or(text.len(), |i| ls + i);
            let line = &text[ls..nl];
            match self.opts.bed.header {
                HeaderRule::New => {
                    let n = line.iter().rposition(|&b| b != b'\r').map_or(0, |i| i + 1);
                    if n == 0 && self.head == Head::Start {
                    } else if is_header(&line[..n]) {
                        self.header.extend_from_slice(&line[..n]);
                        self.header.push(b'\n');
                        self.head = Head::In;
                    } else {
                        self.head = Head::Done;
                    }
                }
                HeaderRule::Old => {
                    if is_header_old(line) {
                        self.header.extend_from_slice(line);
                        self.header.push(b'\n');
                        self.head = Head::In;
                    } else {
                        self.head = Head::Done;
                    }
                }
            }
            ls = nl + 1;
        }
    }

    /// Checks a chunk as [`crate::ops::sweep`]'s `--sorted` needs (each
    /// chromosome's records together, by start; with a genome file, on its
    /// chromosomes and in its order): its first fault, with its line. If
    /// there is none, drops from `c.trans` a first record that goes on with
    /// the chromosome before.
    fn check_sorted(&mut self, c: &mut Chunk, unsorted: Option<u32>) -> Option<(u64, anyhow::Error)> {
        let need = c.max_chrom as usize + 1;
        if self.started.len() < need {
            self.started.resize(need, false);
        }
        let name = &self.name;
        let unsorted_err = |i: u32, prev: u64| -> Option<(u64, anyhow::Error)> {
            let r = &c.recs[i as usize];
            Some((
                c.line(r),
                anyhow::anyhow!(
                    "{name}:{}: not sorted: the start {} is below the start before it, {prev} (--sorted needs each file sorted by chromosome, then start)",
                    c.line(r),
                    r.start
                ),
            ))
        };
        let mut skip = 0;
        if let Some((pc, ps)) = self.last
            && c.recs[0].chrom == pc
        {
            skip = 1;
            if c.recs[0].start < ps {
                return unsorted_err(0, ps);
            }
        }
        for &(i, ch) in &c.trans[skip..] {
            if let Some(u) = unsorted
                && u < i
            {
                return unsorted_err(u, c.recs[u as usize - 1].start);
            }
            let r = &c.recs[i as usize];
            let prev = if i == 0 { self.last.map(|l| l.0) } else { Some(c.recs[i as usize - 1].chrom) };
            if let Some((g, gname)) = &self.opts.genome {
                if ch.idx() >= *g {
                    let e = anyhow::anyhow!("{name}:{}: chromosome {} is not in the genome file {gname}", c.line(r), self.cname(ch));
                    return Some((c.line(r), e));
                }
                if let Some(p) = prev
                    && ch.0 < p.0
                {
                    let e = anyhow::anyhow!(
                        "{name}:{}: not sorted: chromosome {} comes after {}, but the genome file {gname} lists it first",
                        c.line(r),
                        self.cname(ch),
                        self.cname(p)
                    );
                    return Some((c.line(r), e));
                }
            }
            if self.started[ch.idx()] {
                let e = anyhow::anyhow!(
                    "{name}:{}: not sorted: chromosome {} comes back after another (--sorted needs each file sorted by chromosome, then start)",
                    c.line(r),
                    self.cname(ch)
                );
                return Some((c.line(r), e));
            }
            self.started[ch.idx()] = true;
        }
        if let Some(u) = unsorted {
            return unsorted_err(u, c.recs[u as usize - 1].start);
        }
        if skip == 1 {
            c.trans.remove(0);
        }
        let l = c.recs.last().expect("a chunk with records");
        self.last = Some((l.chrom, l.start));
        None
    }
}

impl Shared<'_> {
    fn pieces_halted(&self) -> bool {
        self.pieces.halted()
    }
}
