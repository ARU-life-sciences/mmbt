//! bedtools' `-sorted` path (`NewChromSweep`, 2.31.1), ported step for
//! step: what it compares, in what order, and when it gives up. Read in
//! its source and probed on 2026-12-07. Both files are read as streams
//! (`stream.rs`): memory holds a window of each, not the files.
//!
//! - B is read once, in step with A. A B record waits as the "current"
//!   record until A reaches it; records A may still reach sit in a cache,
//!   in file order. For each A record bedtools scans the cache (dropping
//!   records A has passed, stopping at the first that starts after A's
//!   end and does not overlap it), then reads on from the current record
//!   while it starts before A's end. Hits come in B's file order.
//! - "Passed" and "starts after" compare widened coordinates (zero-length
//!   records as `[s-1, s+1)`), while the files are only sorted by the
//!   written start. So next to records with the same start a zero-length
//!   record can be dropped or never reached, and bedtools misses hits the
//!   unsorted path finds. mmbt reproduces this.
//! - Chromosome order: with a genome file, its order. Without one,
//!   bedtools learns each file's order as it reads, compares names when
//!   it has to guess, and stops when the files disagree or a guess turns
//!   out wrong: some of these checks run only at the end, after its
//!   output. `sweep` makes the same calls in the same order, so mmbt
//!   fails where bedtools does (also after printing, as bedtools does).
//! - bedtools' reader returns "no record" at an empty line (or a line of
//!   whitespace), and the sweep takes that as the end of the file: A's
//!   output stops there, B's later records are never compared. The rest
//!   is still read for the order checks.
//! - Where bedtools does not fail but its answer may be wrong, mmbt
//!   refuses, as soon as it knows (so possibly after some output). Reading
//!   as a stream, it cannot always tell whether the answer is wrong (that
//!   takes a chromosome's records in both files), so it refuses where it
//!   may be:
//!   - the order made bedtools pass B's records on a chromosome before A
//!     reached it, or leave A's records on a chromosome without meeting
//!     B's (when B's turn up later, mmbt refuses then);
//!   - a record comes after a blank line in A and would print (mmbt sweeps
//!     on past the blank line to see, and refuses where its own sweep
//!     cannot be sure);
//!   - after a blank line in B, an A record reaches B's record after the
//!     blank line, or is on a chromosome B has records on after it.
//!
//!   Files both sorted by name, or both in the order of a genome file
//!   given with `-g`, without blank lines between records, are never
//!   refused for these. (Another order shared by both is not enough
//!   without `-g`: bedtools guesses by name where A reaches a chromosome
//!   B has not shown, and may pass B's records on it.)
//! - With `-e` and `-f` alone a B record that only touches A's start is a
//!   hit, and `masterScan` frees it at once (A has passed it) while it is
//!   still in the hit list; the next B record read takes its memory and is
//!   printed in its place. Counts are right, so mmbt refuses only where
//!   the output shows B.

use crate::chrom::{ChromId, Chroms};
use crate::pipe::lock;
use crate::rec::Rec;
use crate::stream::{BedStream, Chunk, chunk_size};
use anyhow::{Result, anyhow, bail};
use std::collections::VecDeque;
use std::sync::Mutex;

const NONE: u32 = u32::MAX;
const NO: u64 = u64::MAX;
/// The chunk number of a cached record whose line was moved to the arena.
const ARENA: u64 = u64::MAX - 1;
/// Chunks of B kept behind the cursor for the lines of a few cached
/// records, at most, before those lines are moved out.
const KEEP_BEHIND: usize = 4;

/// What the output needs of each hit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Keep {
    /// how many there are
    Count,
    /// B's coordinates
    Coords,
    /// B's coordinates and line
    Text,
}

/// How to sweep.
pub(crate) struct SweepOpts<T: Fn(&Rec, &Rec) -> bool, P: Fn(usize) -> bool> {
    /// whether a genome file gave the order
    pub genome: bool,
    /// whether every A record needs an answer (`-v`, `-c`, `-wo`, `-wao`,
    /// `-loj`); otherwise bedtools stops when B runs out
    pub run_to_query_end: bool,
    /// what the output needs of each hit
    pub keep: Keep,
    /// whether the output shows the B records of hits (their text or
    /// coordinates)
    pub shows_b: bool,
    /// whether an A record with this many hits prints anything
    pub prints: P,
    /// bedtools' `sameChromIntersects`, for records on one chromosome
    pub test: T,
}

/// A chunk of A and its hits, to print.
pub(crate) struct Package {
    /// its number, from 0
    pub seq: u64,
    pub a: Chunk,
    /// hits per record
    pub counts: Vec<u32>,
    /// the hits, record after record, each record's in bedtools' order
    /// (empty with [`Keep::Count`]): B records, with [`Keep::Text`] their
    /// lines at their offsets in `btext`
    pub hits: Vec<Rec>,
    pub btext: Vec<u8>,
    /// records from here on print nothing (bedtools stopped before them)
    pub end: usize,
}

/// What bedtools knows of the chromosome order (`testChromOrder` and
/// `queryChromAfterDbRec` with their state). File 0 is A, 1 is B.
#[derive(Clone, Default)]
struct Order {
    genome: bool,
    /// per file, each chromosome's place in the order it was seen
    seen: [Vec<u32>; 2],
    n: [u32; 2],
    prev: [Option<ChromId>; 2],
    lexico_disproven: bool,
    lexico_assumed: bool,
}

impl Order {
    fn grow(&mut self, n: usize) {
        for s in &mut self.seen {
            if s.len() < n {
                s.resize(n, NONE);
            }
        }
    }

    /// `testChromOrder` for a record of file `f` on chromosome `c`
    /// (`names` in byte order is bedtools' `std::map` order).
    fn test(&mut self, f: usize, c: ChromId, names: &[Box<[u8]>], files: [&str; 2]) -> Result<()> {
        if self.genome {
            return Ok(());
        }
        if self.seen[f][c.idx()] == NONE {
            self.seen[f][c.idx()] = self.n[f];
            self.n[f] += 1;
        }
        let p = match self.prev[f] {
            None => {
                self.prev[f] = Some(c);
                return Ok(());
            }
            Some(p) if p == c => return Ok(()),
            Some(p) => p,
        };
        self.prev[f] = Some(c);
        let name = |c: ChromId| String::from_utf8_lossy(&names[c.idx()]).into_owned();
        let o = &self.seen[1 - f];
        if o[c.idx()] != NONE && o[p.idx()] != NONE && o[c.idx()] < o[p.idx()] {
            bail!(
                "{}: chromosome {} comes after {} here but before it in {}; the two files must order chromosomes the same way (bedtools -sorted also stops here)",
                files[f],
                name(c),
                name(p),
                files[1 - f]
            );
        }
        if !self.lexico_disproven && names[c.idx()] < names[p.idx()] {
            if self.lexico_assumed {
                bail!(
                    "{}: chromosome {} comes after {}, out of name order, where bedtools -sorted had taken the files to be in name order (it also stops here); give their order with --genome",
                    files[f],
                    name(c),
                    name(p)
                );
            }
            self.lexico_disproven = true;
        }
        Ok(())
    }

    /// `queryChromAfterDbRec`: whether A's chromosome `q` comes after B's
    /// `d`, so that B should skip ahead.
    fn after(&mut self, q: ChromId, d: ChromId, names: &[Box<[u8]>]) -> bool {
        if self.genome {
            return q.0 > d.0;
        }
        let qo = self.seen[0][q.idx()];
        match self.seen[0][d.idx()] {
            NONE => {
                // A has not shown `d` yet: guess by name, unless names have
                // already been shown not to be the order
                if self.lexico_disproven {
                    return false;
                }
                let g = names[q.idx()] > names[d.idx()];
                if g {
                    self.lexico_assumed = true;
                }
                g
            }
            dord => qo > dord,
        }
    }
}

/// A cached B record.
#[derive(Clone, Copy)]
struct Entry {
    /// the record; its line is at its offset in the text of chunk number
    /// `chunk`, or of the arena
    r: Rec,
    chunk: u64,
    /// the package (number + 1) its line was last copied to, and where
    pk: u64,
    poff: u64,
}

/// A chunk of B the cursor has reached, and its number.
struct BChunk {
    seq: u64,
    c: Chunk,
}

/// Where the sweep is in A.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Phase {
    /// bedtools' sweep
    Main,
    /// bedtools stopped (B used up): A is read only for the checks
    Stopped,
    /// bedtools stopped at a blank line in A: mmbt sweeps on to see whether
    /// the records after it would print
    Shadow,
}

struct Sweep<'x, 'a, T: Fn(&Rec, &Rec) -> bool, P: Fn(usize) -> bool> {
    o: &'x SweepOpts<T, P>,
    files: [&'x str; 2],
    chroms: &'x Mutex<Chroms>,
    b: &'x mut BedStream<'a>,
    /// chromosome names, as far as they are known
    names: Vec<Box<[u8]>>,
    ord: Order,
    /// the shadow sweep's order (a copy of `ord` where bedtools stopped)
    sord: Order,

    // B as the cursor walks it
    /// the chunk the cursor is in
    cur: BChunk,
    pos: usize,
    /// the cursor's record number in B
    idx: u64,
    /// chunks behind the cursor that cached records' lines are in
    kept: VecDeque<BChunk>,
    nseq: u64,
    b_eof: bool,
    /// the cache: `cache[head..]`, in bedtools' order
    cache: Vec<Entry>,
    head: usize,
    /// lines of cached records moved out of their chunks
    arena: Vec<u8>,

    // what is known of B
    /// each chromosome's first record
    first_of: Vec<u64>,
    /// where B's chromosome changes (record number, chromosome)
    trans: Vec<(u64, ChromId)>,
    /// chromosomes A has gone through without meeting B's records, which B
    /// must not have: 1 (bedtools' sweep) or 2 (the shadow sweep)
    pending: Vec<u8>,
    /// the first record after a blank line: its number, line and record
    tb: u64,
    tb_line: u64,
    tb_rec: Option<Rec>,
    /// the cursor has reached `tb` (and all of B has been read)
    trunc: bool,
    /// chromosomes with records after `tb`
    post: Vec<bool>,

    // A
    phase: Phase,
    prev_q: Option<ChromId>,
    /// the cursor where bedtools' sweep ended
    main_cur: u64,
    /// the line of the first A record after a blank line
    ta_line: u64,
}

impl<T: Fn(&Rec, &Rec) -> bool, P: Fn(usize) -> bool> Sweep<'_, '_, T, P> {
    /// Makes room for chromosome ids up to `max`, and learns their names.
    fn grow(&mut self, max: u32) {
        if (max as usize) < self.names.len() {
            return;
        }
        {
            let g = lock(self.chroms);
            for i in self.names.len()..g.len() {
                self.names.push(g.name(ChromId(i as u32)).into());
            }
        }
        let n = self.names.len();
        self.first_of.resize(n, NO);
        self.pending.resize(n, 0);
        self.post.resize(n, false);
        self.ord.grow(n);
        self.sord.grow(n);
    }

    fn name(&self, c: ChromId) -> String {
        String::from_utf8_lossy(&self.names[c.idx()]).into_owned()
    }

    fn otest(&mut self, f: usize, c: ChromId, shadow: bool) -> Result<()> {
        if shadow {
            // the shadow sweep only looks: its failures are not bedtools'
            let _ = self.sord.test(f, c, &self.names, self.files);
            return Ok(());
        }
        self.ord.test(f, c, &self.names, self.files)
    }

    fn after(&mut self, q: ChromId, d: ChromId, shadow: bool) -> bool {
        if shadow { self.sord.after(q, d, &self.names) } else { self.ord.after(q, d, &self.names) }
    }

    // ---- refusals ----

    fn order_err(&self, c: ChromId, shadow: bool) -> anyhow::Error {
        if shadow {
            return self.a_blank_err();
        }
        anyhow!(
            "{} and {}: the chromosomes are ordered so that bedtools -sorted never compares the records on {} (it passes {}'s before reaching {}'s, or the other way round), and may miss their overlaps; sort both files the same way, or give the order with --genome (or leave out --sorted)",
            self.files[0],
            self.files[1],
            self.name(c),
            self.files[1],
            self.files[0]
        )
    }

    fn a_blank_err(&self) -> anyhow::Error {
        anyhow!(
            "{}:{}: a blank line before this record: bedtools -sorted stops reading {} there and leaves out the rest of its output; remove the blank line (or leave out --sorted)",
            self.files[0],
            self.ta_line,
            self.files[0]
        )
    }

    fn b_blank_err(&self) -> anyhow::Error {
        anyhow!(
            "{}:{}: a blank line before this record: bedtools -sorted stops reading {} there and misses the overlaps of the records after it; remove the blank line (or leave out --sorted)",
            self.files[1],
            self.tb_line,
            self.files[1]
        )
    }

    // ---- B ----

    /// Reads B's next chunk and learns what it shows: its chromosomes, a
    /// blank line. `None` at the end of B.
    fn load(&mut self) -> Result<Option<Chunk>> {
        let Some(c) = self.b.next()? else {
            self.b_eof = true;
            return Ok(None);
        };
        self.grow(c.max_chrom);
        if self.tb == NO
            && let Some(k) = c.blank
        {
            let r = c.recs[k as usize];
            self.tb = c.base + k as u64;
            self.tb_line = c.line(&r);
            self.tb_rec = Some(r);
            self.post[r.chrom.idx()] = true;
        }
        for &(k, ch) in &c.trans {
            let g = c.base + k as u64;
            if self.first_of[ch.idx()] == NO {
                self.first_of[ch.idx()] = g;
            }
            self.trans.push((g, ch));
            if g >= self.tb {
                self.post[ch.idx()] = true;
            }
            match self.pending[ch.idx()] {
                0 => {}
                _ if g >= self.tb => return Err(self.b_blank_err()),
                p => return Err(self.order_err(ch, p == 2)),
            }
        }
        Ok(Some(c))
    }

    /// Reads the rest of B (for what it shows; nothing is kept).
    fn drain(&mut self) -> Result<()> {
        while !self.b_eof {
            if let Some(c) = self.load()? {
                self.b.recycle(c);
            }
        }
        Ok(())
    }

    /// The record the cursor is at, as bedtools sees B: `None` at the end,
    /// and at a blank line.
    #[inline(always)]
    fn peek(&mut self) -> Result<Option<Rec>> {
        if let Some(&r) = self.cur.c.recs.get(self.pos)
            && self.idx != self.tb
        {
            return Ok(Some(r));
        }
        self.peek_slow()
    }

    #[cold]
    fn peek_slow(&mut self) -> Result<Option<Rec>> {
        loop {
            if self.trunc {
                return Ok(None);
            }
            if self.pos < self.cur.c.recs.len() {
                // the blank line: bedtools' B ends here; read the rest to
                // know what it misses
                self.trunc = true;
                self.drain()?;
                return Ok(None);
            }
            if self.b_eof {
                return Ok(None);
            }
            let Some(c) = self.load()? else { return Ok(None) };
            let seq = self.nseq;
            self.nseq += 1;
            let old = std::mem::replace(&mut self.cur, BChunk { seq, c });
            self.pos = 0;
            if self.o.keep == Keep::Text && !old.c.recs.is_empty() {
                self.kept.push_back(old);
                self.release();
            } else {
                self.b.recycle(old.c);
            }
            if let Some(&r) = self.cur.c.recs.first()
                && self.idx != self.tb
            {
                return Ok(Some(r));
            }
        }
    }

    /// Moves the cursor on by one record.
    #[inline(always)]
    fn step_b(&mut self) {
        self.pos += 1;
        self.idx += 1;
    }

    /// Lets go of chunks behind the cursor that no cached record needs;
    /// when more than a few are held for a few long-lived records, moves
    /// those records' lines to the arena.
    fn release(&mut self) {
        let oldest = |cache: &[Entry]| cache.iter().filter(|e| e.chunk != ARENA).map(|e| e.chunk).min().unwrap_or(NO);
        let mut need = oldest(&self.cache[self.head..]);
        if self.kept.len() > KEEP_BEHIND && need < self.cur.seq - 1 {
            // keep the chunk just behind the cursor, move lines out of the
            // older ones (and compact the arena if it is mostly garbage)
            let keep_from = self.cur.seq - 1;
            let live: usize =
                self.cache[self.head..].iter().filter(|e| e.chunk == ARENA).map(|e| e.r.len as usize).sum();
            let compact = self.arena.len() > 2 * live + chunk_size();
            let (mut arena, old) = if compact {
                (Vec::with_capacity(2 * live), std::mem::take(&mut self.arena))
            } else {
                (std::mem::take(&mut self.arena), Vec::new())
            };
            let front = self.kept[0].seq;
            for e in &mut self.cache[self.head..] {
                let text: &[u8] = if e.chunk == ARENA {
                    if !compact {
                        continue;
                    }
                    &old
                } else if e.chunk < keep_from {
                    &self.kept[(e.chunk - front) as usize].c.text
                } else {
                    continue;
                };
                let off = arena.len() as u64;
                arena.extend_from_slice(e.r.line(text));
                e.r = e.r.with_off(off);
                e.chunk = ARENA;
            }
            self.arena = arena;
            need = oldest(&self.cache[self.head..]);
        }
        while let Some(f) = self.kept.front()
            && f.seq < need
        {
            let f = self.kept.pop_front().expect("a front chunk");
            self.b.recycle(f.c);
        }
    }

    fn clear_cache(&mut self) {
        self.cache.clear();
        self.head = 0;
    }

    /// Whether B is used up for bedtools: no current record, nothing
    /// cached.
    #[inline]
    fn done(&mut self) -> Result<bool> {
        Ok(self.head == self.cache.len() && self.peek()?.is_none())
    }

    // ---- the sweep ----

    /// `scanCache`: hits among the cached records, in cache order.
    #[inline]
    fn scan(&mut self, q: &Rec, pk: &mut Option<&mut Package>) -> u32 {
        let (qs, qe) = (q.wstart(), q.wend());
        let (test, keep) = (&self.o.test, self.o.keep);
        let (cur, kept, arena) = (&self.cur, &self.kept, &self.arena);
        let head = self.head;
        let v = &mut self.cache;
        let (mut w, mut r) = (head, head);
        let mut n = 0;
        while r < v.len() {
            let e = &mut v[r];
            // a record on another chromosome, or one A has passed, goes
            if e.r.chrom == q.chrom && qs < e.r.wend() {
                if test(q, &e.r) {
                    n += 1;
                    if let Some(p) = pk.as_deref_mut() {
                        put_hit(keep, e, p, cur, kept, arena);
                    }
                } else if e.r.wstart() >= qe {
                    break;
                }
                if w != r {
                    v[w] = v[r];
                }
                w += 1;
            }
            r += 1;
        }
        if w < r {
            // the records kept go back in front of the rest
            v.copy_within(head..w, head + (r - w));
            self.head = head + (r - w);
            if self.head > 4096 && self.head * 2 > v.len() {
                v.drain(..self.head);
                self.head = 0;
            }
        }
        n
    }

    /// The rest of `masterScan`: reads on from the current record while it
    /// is on A's chromosome and starts before A's end. Also returns the
    /// line of the first hit that A has already passed (one that only
    /// touches A's start, with `-e`): bedtools frees such a record at
    /// once, and prints whatever record it reads next into its memory.
    #[inline]
    fn advance(&mut self, q: &Rec, pk: &mut Option<&mut Package>) -> Result<(u32, Option<u64>)> {
        let (qs, qe) = (q.wstart(), q.wend());
        let (mut n, mut freed) = (0, None);
        while let Some(r) = self.peek()? {
            if r.chrom != q.chrom || r.wstart() >= qe {
                break;
            }
            let h = (self.o.test)(q, &r);
            if qs < r.wend() {
                self.cache.push(Entry { r, chunk: self.cur.seq, pk: 0, poff: 0 });
                if h {
                    n += 1;
                    if let Some(p) = pk.as_deref_mut() {
                        let e = self.cache.last_mut().expect("just pushed");
                        put_hit(self.o.keep, e, p, &self.cur, &self.kept, &self.arena);
                    }
                }
            } else if h {
                n += 1;
                if freed.is_none() {
                    freed = Some(self.cur.c.line(&r));
                }
            }
            self.step_b();
        }
        Ok((n, freed))
    }

    /// bedtools' work for one A record (`shadow`: mmbt's sweep past a blank
    /// line in A, which only counts): its hits, and the B line of a freed
    /// hit.
    fn step(&mut self, q: &Rec, shadow: bool, mut pk: Option<&mut Package>) -> Result<(u32, Option<u64>)> {
        let c = q.chrom;
        let new_chrom = self.prev_q != Some(c);
        self.prev_q = Some(c);
        if self.done()? {
            if new_chrom {
                self.unmet(c, shadow)?;
            }
            self.check_post(q)?;
            return Ok((0, None));
        }
        // chromChange
        if new_chrom {
            self.otest(0, c, shadow)?;
        }
        let first = self.peek()?;
        if let Some(r) = first {
            self.otest(1, r.chrom, shadow)?;
        }
        let (mut ahead, mut skipped) = (false, false);
        if let Some(r) = first
            && r.chrom != c
        {
            if self.after(c, r.chrom, shadow) {
                skipped = true;
                let mut old = r.chrom;
                while let Some(r) = self.peek()?
                    && self.after(c, r.chrom, shadow)
                {
                    self.step_b();
                    if let Some(r) = self.peek()?
                        && r.chrom != old
                    {
                        self.otest(1, r.chrom, shadow)?;
                        old = r.chrom;
                    }
                }
                self.clear_cache();
            } else {
                ahead = true;
            }
        }
        if new_chrom {
            // whether A's records on `c` meet B's from the first one on
            match self.peek()? {
                Some(r) if r.chrom == c => {
                    if self.first_of[c.idx()] != self.idx {
                        return Err(self.order_err(c, shadow));
                    }
                }
                _ => self.unknown_or_unmet(c, shadow)?,
            }
        } else if skipped {
            self.unknown_or_unmet(c, shadow)?;
        }
        let mut n = self.scan(q, &mut pk);
        let mut freed = None;
        if !ahead {
            let (k, f) = self.advance(q, &mut pk)?;
            n += k;
            freed = f;
        }
        self.check_post(q)?;
        Ok((n, freed))
    }

    /// A is on chromosome `c` while B's cursor is elsewhere: fine if B has
    /// no records on `c`; refused if it has (A's records never meet them);
    /// left pending if B has not shown yet.
    fn unknown_or_unmet(&mut self, c: ChromId, shadow: bool) -> Result<()> {
        let f = self.first_of[c.idx()];
        if f != NO {
            if f < self.tb {
                return Err(self.order_err(c, shadow));
            }
            // only after B's blank line: refused unless the cursor is there
            // (then `check_post` decides)
            if !self.trunc {
                return Err(self.b_blank_err());
            }
            return Ok(());
        }
        if !self.b_eof {
            self.pending[c.idx()] = if shadow { 2 } else { 1 };
        }
        Ok(())
    }

    /// A starts chromosome `c` once B is used up (and all read): refused if
    /// B had records on it before any blank line (bedtools passed them).
    fn unmet(&mut self, c: ChromId, shadow: bool) -> Result<()> {
        let f = self.first_of[c.idx()];
        if f != NO && f < self.tb {
            return Err(self.order_err(c, shadow));
        }
        Ok(())
    }

    /// Once B's cursor has reached a blank line: refuses an A record that
    /// would have read on to the record after it, or that is on a
    /// chromosome B has records on after it.
    #[inline]
    fn check_post(&self, q: &Rec) -> Result<()> {
        if !self.trunc {
            return Ok(());
        }
        let t = self.tb_rec.expect("a blank line in B");
        let reaches = if q.chrom == t.chrom { q.wend() > t.wstart() } else { self.post[q.chrom.idx()] };
        if reaches {
            return Err(self.b_blank_err());
        }
        Ok(())
    }

    /// Ends bedtools' sweep where the cursor is.
    fn end_main(&mut self, phase: Phase) {
        self.phase = phase;
        self.main_cur = self.idx;
        if phase == Phase::Shadow {
            self.sord = self.ord.clone();
        }
    }

    /// What follows A: the rest of B read and checked, then bedtools'
    /// `closeOut` and the checks in its destructor.
    fn finish(&mut self) -> Result<()> {
        if self.phase == Phase::Main {
            self.main_cur = self.idx;
        }
        self.drain()?;
        if self.o.genome {
            return Ok(());
        }
        // closeOut: the rest of B from where bedtools' cursor was (the rest
        // of A was tested as it was read)
        let i = self.trans.partition_point(|&(g, _)| g <= self.main_cur);
        let mut tests: Vec<ChromId> = Vec::new();
        if i > 0 && self.main_cur < self.b.records() {
            tests.push(self.trans[i - 1].1);
        }
        tests.extend(self.trans[i..].iter().map(|&(_, c)| c));
        for c in tests {
            self.ord.test(1, c, &self.names, self.files)?;
        }
        // the destructor: once names are known not to be the order, every
        // chromosome of B must have been seen in A
        if self.ord.lexico_disproven {
            let mut missing: Vec<ChromId> = (0..self.names.len() as u32)
                .map(ChromId)
                .filter(|c| self.ord.seen[1][c.idx()] != NONE && self.ord.seen[0][c.idx()] == NONE)
                .collect();
            missing.sort_by(|x, y| self.names[x.idx()].cmp(&self.names[y.idx()]));
            if let Some(&c) = missing.first() {
                bail!(
                    "{}: chromosome {} is not in {}, and the chromosomes are not in name order, so bedtools -sorted cannot place it (it stops here); give their order with --genome",
                    self.files[1],
                    self.name(c),
                    self.files[0]
                );
            }
        }
        Ok(())
    }
}

/// Puts a hit into a package: its coordinates, and its line (copied once
/// per package).
#[inline(always)]
fn put_hit(keep: Keep, e: &mut Entry, p: &mut Package, cur: &BChunk, kept: &VecDeque<BChunk>, arena: &[u8]) {
    match keep {
        Keep::Count => {}
        Keep::Coords => p.hits.push(e.r),
        Keep::Text => {
            if e.pk != p.seq + 1 {
                let text: &[u8] = if e.chunk == ARENA {
                    arena
                } else if e.chunk == cur.seq {
                    &cur.c.text
                } else {
                    &kept[(e.chunk - kept[0].seq) as usize].c.text
                };
                e.poff = p.btext.len() as u64;
                p.btext.extend_from_slice(e.r.line(text));
                e.pk = p.seq + 1;
            }
            p.hits.push(e.r.with_off(e.poff));
        }
    }
}

/// Runs bedtools' sweep over A and B (each checked to be sorted as it is
/// read), handing each chunk of A with its hits to `emit`, in order. Fails
/// where bedtools fails, or where bedtools may print a wrong result (see
/// the module notes), possibly after some output.
pub(crate) fn sweep<T: Fn(&Rec, &Rec) -> bool, P: Fn(usize) -> bool>(
    a: &mut BedStream<'_>,
    b: &mut BedStream<'_>,
    chroms: &Mutex<Chroms>,
    o: &SweepOpts<T, P>,
    emit: &mut dyn FnMut(Package) -> Result<()>,
) -> Result<()> {
    let files = [a.name.clone(), b.name.clone()];
    let genome = o.genome;
    let mut s = Sweep {
        o,
        files: [&files[0], &files[1]],
        chroms,
        b,
        names: Vec::new(),
        ord: Order { genome, ..Order::default() },
        sord: Order { genome, ..Order::default() },
        cur: BChunk { seq: NO, c: Chunk::default() },
        pos: 0,
        idx: 0,
        kept: VecDeque::new(),
        nseq: 0,
        b_eof: false,
        cache: Vec::new(),
        head: 0,
        arena: Vec::new(),
        first_of: Vec::new(),
        trans: Vec::new(),
        pending: Vec::new(),
        tb: NO,
        tb_line: 0,
        tb_rec: None,
        trunc: false,
        post: Vec::new(),
        phase: Phase::Main,
        prev_q: None,
        main_cur: 0,
        ta_line: 0,
    };
    // bedtools reads B's first record before anything
    if let Some(r) = s.peek()? {
        s.otest(1, r.chrom, false)?;
    }
    let mut qi = 0u64;
    let mut pseq = 0u64;
    while let Some(ch) = a.next()? {
        s.grow(ch.max_chrom);
        let n = ch.recs.len();
        let end = if s.phase == Phase::Main { n } else { 0 };
        let mut pk = Package { seq: pseq, counts: vec![0; end], hits: Vec::new(), btext: Vec::new(), end, a: ch };
        for i in 0..n {
            let q = pk.a.recs[i];
            if s.phase == Phase::Main {
                if q.after_blank() {
                    s.ta_line = pk.a.line(&q);
                    s.end_main(Phase::Shadow);
                    pk.end = i;
                } else {
                    if qi == 0 {
                        s.otest(0, q.chrom, false)?;
                    }
                    if !o.run_to_query_end && s.done()? {
                        s.end_main(Phase::Stopped);
                        pk.end = i;
                    } else {
                        let (k, freed) = s.step(&q, false, Some(&mut pk))?;
                        if let Some(bl) = freed
                            && o.shows_b
                        {
                            bail!(
                                "{}:{bl}: this record only touches {} line {}, which counts with -e and -f alone; bedtools -sorted frees such a record before printing it and prints another B record in its place; leave out --sorted",
                                s.files[1],
                                s.files[0],
                                pk.a.line(&q)
                            );
                        }
                        pk.counts[i] = k;
                        qi += 1;
                        continue;
                    }
                }
            }
            match s.phase {
                Phase::Stopped => {
                    let c = q.chrom;
                    if s.prev_q != Some(c) {
                        s.prev_q = Some(c);
                        s.unmet(c, false)?;
                    }
                    s.check_post(&q)?;
                }
                Phase::Shadow => {
                    let (k, _) = s.step(&q, true, None)?;
                    if (o.prints)(k as usize) {
                        return Err(s.a_blank_err());
                    }
                }
                Phase::Main => unreachable!("handled above"),
            }
            // closeOut reads the rest of A for the order checks
            if !genome {
                s.otest(0, q.chrom, false)?;
            }
            qi += 1;
        }
        if pk.end > 0 {
            pk.counts.truncate(pk.end);
            emit(pk)?;
            pseq += 1;
        } else {
            a.recycle(pk.a);
        }
    }
    s.finish()
}
