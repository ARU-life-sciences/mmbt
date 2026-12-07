//! bedtools' `-sorted` path (`NewChromSweep`, 2.31.1), ported step for
//! step: what it compares, in what order, and when it gives up. Read in
//! its source and probed on 2026-12-07.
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
//!   output. [`sweep`] makes the same calls in the same order, so mmbt
//!   fails where bedtools does.
//! - bedtools' reader returns "no record" at an empty line (or a line of
//!   whitespace), and the sweep takes that as the end of the file: A's
//!   output stops there, B's later records are never compared. The rest
//!   is still read for the order checks.
//! - Where bedtools does not fail but its answer is wrong, because the
//!   order fooled it into skipping a chromosome both files have or a blank
//!   line ended a file, mmbt refuses: it compares each chromosome that
//!   bedtools may have got wrong with a sweep of that chromosome alone,
//!   and stops at the first A record whose output would differ.
//! - With `-e` and `-f` alone a B record that only touches A's start is a
//!   hit, and `masterScan` frees it at once (A has passed it) while it is
//!   still in the hit list; the next B record read takes its memory and is
//!   printed in its place. Counts are right, so mmbt refuses only where
//!   the output shows B.

use crate::chrom::{ChromId, Chroms};
use crate::ops::line_of;
use crate::rec::{Rec, Recs};
use anyhow::{Result, bail};
use std::collections::VecDeque;

/// The hits a sweep found.
pub(crate) struct Swept {
    /// hits per A record (0 for records bedtools never looks at)
    pub counts: Vec<u32>,
    /// the hits (B record numbers), A record after A record, each in
    /// bedtools' order; empty unless asked for
    pub keys: Vec<u32>,
    /// A records from here on are never read (a blank line before this
    /// one ends A for bedtools): they print nothing
    pub end: usize,
}

/// What of the hits the output needs, which is also what must agree for
/// a result to be right.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Need {
    /// whether there is one (`-u`, `-v`)
    Any,
    /// how many (`-c`)
    Count,
    /// which, in order
    Keys,
}

/// The inputs of a sweep.
pub(crate) struct SweepIn<'a, T: Fn(&Rec, &Rec) -> bool, P: Fn(usize) -> bool> {
    /// A, sorted (checked)
    pub a: &'a Recs,
    /// B, sorted (checked)
    pub b: &'a [Rec],
    /// A's and B's names and texts, for messages
    pub names: [&'a str; 2],
    pub texts: [&'a [u8]; 2],
    /// the chromosomes; with a genome file, ids are in its order
    pub chroms: &'a Chroms,
    /// whether a genome file gave the order
    pub genome: bool,
    /// each chromosome's records in A and in B (`lo..hi`, empty if none)
    pub runs: [&'a [(u32, u32)]; 2],
    /// whether every A record needs an answer (`-v`, `-c`, `-wo`, `-wao`,
    /// `-loj`); otherwise bedtools stops when B runs out
    pub run_to_query_end: bool,
    /// what the output needs
    pub need: Need,
    /// whether an A record with this many hits prints anything
    pub prints: P,
    /// whether the output shows the B records of hits (their text or
    /// coordinates)
    pub shows_b: bool,
    /// bedtools' `sameChromIntersects`, for records on one chromosome
    pub test: T,
}

/// B as bedtools walks it: the current record and the cache.
struct Cursor<'a> {
    b: &'a [Rec],
    cur: usize,
    cache: VecDeque<u32>,
    kept: Vec<u32>,
}

impl<'a> Cursor<'a> {
    fn new(b: &'a [Rec], cur: usize) -> Cursor<'a> {
        Cursor { b, cur, cache: VecDeque::new(), kept: Vec::new() }
    }

    /// Whether B is used up: no current record, nothing cached.
    #[inline]
    fn done(&self) -> bool {
        self.cur == self.b.len() && self.cache.is_empty()
    }

    /// `scanCache`: hits among the cached records, in cache order.
    #[inline]
    fn scan(&mut self, q: &Rec, test: &impl Fn(&Rec, &Rec) -> bool, hit: &mut impl FnMut(u32)) {
        let (qs, qe) = (q.wstart(), q.wend());
        self.kept.clear();
        while let Some(&c) = self.cache.front() {
            let r = &self.b[c as usize];
            // a record on another chromosome, or one A has passed, goes
            if r.chrom == q.chrom && qs < r.wend() {
                if test(q, r) {
                    hit(c);
                } else if r.wstart() >= qe {
                    break;
                }
                self.kept.push(c);
            }
            self.cache.pop_front();
        }
        for &c in self.kept.iter().rev() {
            self.cache.push_front(c);
        }
    }

    /// The rest of `masterScan`: reads on from the current record while
    /// it is on A's chromosome and starts before A's end. Returns the
    /// first hit that A has already passed (one that only touches A's
    /// start, with `-e`): bedtools frees such a record at once, and prints
    /// whatever record it reads next into the same memory.
    #[inline]
    fn advance(&mut self, q: &Rec, test: &impl Fn(&Rec, &Rec) -> bool, hit: &mut impl FnMut(u32)) -> Option<usize> {
        let (qs, qe) = (q.wstart(), q.wend());
        let mut freed = None;
        while let Some(r) = self.b.get(self.cur) {
            if r.chrom != q.chrom || r.wstart() >= qe {
                break;
            }
            let h = test(q, r);
            if h {
                hit(self.cur as u32);
            }
            if qs < r.wend() {
                self.cache.push_back(self.cur as u32);
            } else if h && freed.is_none() {
                freed = Some(self.cur);
            }
            self.cur += 1;
        }
        freed
    }
}

const NONE: u32 = u32::MAX;

/// What bedtools knows of the chromosome order (`testChromOrder` and
/// `queryChromAfterDbRec` with their state). File 0 is A, 1 is B.
struct Order<'a> {
    genome: bool,
    lex: Vec<u32>,
    chroms: &'a Chroms,
    names: [&'a str; 2],
    /// per file, each chromosome's place in the order it was seen
    seen: [Vec<u32>; 2],
    n: [u32; 2],
    prev: [Option<ChromId>; 2],
    lexico_disproven: bool,
    lexico_assumed: bool,
}

impl Order<'_> {
    fn name(&self, c: ChromId) -> String {
        String::from_utf8_lossy(self.chroms.name(c)).into_owned()
    }

    /// `testChromOrder` for a record of file `f` on chromosome `c`.
    fn test(&mut self, f: usize, c: ChromId) -> Result<()> {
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
        let o = &self.seen[1 - f];
        if o[c.idx()] != NONE && o[p.idx()] != NONE && o[c.idx()] < o[p.idx()] {
            bail!(
                "{}: chromosome {} comes after {} here but before it in {}; the two files must order chromosomes the same way (bedtools -sorted also stops here)",
                self.names[f],
                self.name(c),
                self.name(p),
                self.names[1 - f]
            );
        }
        if !self.lexico_disproven && self.lex[c.idx()] < self.lex[p.idx()] {
            if self.lexico_assumed {
                bail!(
                    "{}: chromosome {} comes after {}, out of name order, where bedtools -sorted had taken the files to be in name order (it also stops here); give their order with --genome",
                    self.names[f],
                    self.name(c),
                    self.name(p)
                );
            }
            self.lexico_disproven = true;
        }
        Ok(())
    }

    /// `queryChromAfterDbRec`: whether A's chromosome `q` comes after B's
    /// `d`, so that B should skip ahead.
    fn after(&mut self, q: ChromId, d: ChromId) -> bool {
        if self.genome {
            return q.0 > d.0;
        }
        let qo = self.seen[0][q.idx()];
        debug_assert_ne!(qo, NONE);
        match self.seen[0][d.idx()] {
            NONE => {
                // A has not shown `d` yet: guess by name, unless names have
                // already been shown not to be the order
                if self.lexico_disproven {
                    return false;
                }
                let g = self.lex[q.idx()] > self.lex[d.idx()];
                if g {
                    self.lexico_assumed = true;
                }
                g
            }
            dord => qo > dord,
        }
    }
}

/// Runs bedtools' sweep over A and B (both checked to be sorted) and
/// returns the hits, or fails where bedtools fails, or where bedtools
/// would print a wrong result (see the module notes).
pub(crate) fn sweep<T: Fn(&Rec, &Rec) -> bool, P: Fn(usize) -> bool>(inp: &SweepIn<'_, T, P>) -> Result<Swept> {
    let (a, b, test) = (inp.a, inp.b, &inp.test);
    let (na, nb) = (a.len(), b.len());
    // a blank line ends a file for the sweep
    let ta = a.iter().position(Rec::after_blank).unwrap_or(na);
    let tb = b.iter().position(Rec::after_blank).unwrap_or(nb);
    let keep = inp.need == Need::Keys;
    let mut counts = vec![0u32; na];
    let mut keys: Vec<u32> = Vec::new();
    let nchroms = inp.chroms.len();
    let mut ord = Order {
        genome: inp.genome,
        lex: if inp.genome { Vec::new() } else { inp.chroms.lex_ranks() },
        chroms: inp.chroms,
        names: inp.names,
        seen: [vec![NONE; nchroms], vec![NONE; nchroms]],
        n: [0, 0],
        prev: [None, None],
        lexico_disproven: false,
        lexico_assumed: false,
    };
    // whether each chromosome's A records met its B records from the
    // first one on, as a sweep of that chromosome alone would
    let mut clean = vec![false; nchroms];
    let b_first = |c: ChromId| {
        let (lo, hi) = inp.runs[1][c.idx()];
        (lo < hi).then_some(lo as usize)
    };

    let mut cur = Cursor::new(&b[..tb], 0);
    if let Some(r) = cur.b.first() {
        ord.test(1, r.chrom)?;
    }
    let mut prev_q: Option<ChromId> = None;
    let mut stop = ta;
    for (qi, q) in a.iter().enumerate().take(ta) {
        if qi == 0 {
            ord.test(0, q.chrom)?;
        }
        if cur.done() && !inp.run_to_query_end {
            stop = qi;
            break;
        }
        let new_chrom = prev_q != Some(q.chrom);
        prev_q = Some(q.chrom);
        if cur.done() {
            continue;
        }
        // chromChange
        if new_chrom {
            ord.test(0, q.chrom)?;
        }
        if let Some(r) = cur.b.get(cur.cur) {
            ord.test(1, r.chrom)?;
        }
        let mut ahead = false;
        let mut skipped = false;
        if let Some(r) = cur.b.get(cur.cur)
            && r.chrom != q.chrom
        {
            if ord.after(q.chrom, r.chrom) {
                skipped = true;
                let mut old = r.chrom;
                while cur.cur < tb && ord.after(q.chrom, b[cur.cur].chrom) {
                    cur.cur += 1;
                    let Some(r) = cur.b.get(cur.cur) else { break };
                    if r.chrom != old {
                        ord.test(1, r.chrom)?;
                        old = r.chrom;
                    }
                }
                cur.cache.clear();
            } else {
                ahead = true;
            }
        }
        if new_chrom {
            clean[q.chrom.idx()] = b_first(q.chrom).is_none_or(|f| f == cur.cur);
        } else if skipped {
            clean[q.chrom.idx()] = false;
        }
        let mut n = 0u32;
        let mut hit = |k: u32| {
            n += 1;
            if keep {
                keys.push(k);
            }
        };
        cur.scan(q, test, &mut hit);
        if !ahead
            && let Some(k) = cur.advance(q, test, &mut hit)
            && inp.shows_b
        {
            bail!(
                "{}:{}: this record only touches {} line {}, which counts with -e and -f alone; bedtools -sorted frees such a record before printing it and prints another B record in its place; leave out --sorted",
                inp.names[1],
                line_of(inp.texts[1], b[k].off()),
                inp.names[0],
                line_of(inp.texts[0], q.off())
            );
        }
        counts[qi] = n;
    }

    if !inp.genome {
        // closeOut: the rest of A (after an early stop or a blank line),
        // then the rest of B, are read for the order checks
        for q in a.range(stop, na) {
            ord.test(0, q.chrom)?;
        }
        for r in &b[cur.cur..] {
            ord.test(1, r.chrom)?;
        }
        // the destructor: once names are known not to be the order, every
        // chromosome of B must have been seen in A
        if ord.lexico_disproven {
            let mut missing: Vec<ChromId> = (0..nchroms as u32)
                .map(ChromId)
                .filter(|c| ord.seen[1][c.idx()] != NONE && ord.seen[0][c.idx()] == NONE)
                .collect();
            missing.sort_by_key(|c| ord.lex[c.idx()]);
            if let Some(&c) = missing.first() {
                bail!(
                    "{}: chromosome {} is not in {}, and the chromosomes are not in name order, so bedtools -sorted cannot place it (it stops here); give their order with --genome",
                    inp.names[1],
                    ord.name(c),
                    inp.names[0]
                );
            }
        }
    }

    // bedtools has not failed; find where its answer may be wrong: a
    // chromosome whose records did not meet from the start, one with B
    // records past a blank line, and A records past a blank line
    let mut suspect = vec![false; nchroms];
    for c in 0..nchroms {
        let (ra, rb) = (inp.runs[0][c], inp.runs[1][c]);
        suspect[c] = ra.0 < ra.1 && rb.0 < rb.1 && (!clean[c] || rb.1 as usize > tb);
    }
    for q in a.range(ta, na) {
        suspect[q.chrom.idx()] = true;
    }
    if suspect.iter().any(|&s| s) {
        let mut starts = vec![0usize; na + 1];
        for i in 0..na {
            starts[i + 1] = starts[i] + counts[i] as usize;
        }
        let mut ks: Vec<u32> = Vec::new();
        for c in (0..nchroms).filter(|&c| suspect[c]) {
            let ((alo, ahi), (blo, bhi)) = (inp.runs[0][c], inp.runs[1][c]);
            let (alo, ahi) = (alo as usize, ahi as usize);
            let mut alone = Cursor::new(&b[..bhi.max(blo) as usize], blo as usize);
            for (i, q) in (alo..ahi).zip(a.range(alo, ahi)) {
                ks.clear();
                let mut hit = |k: u32| ks.push(k);
                alone.scan(q, test, &mut hit);
                alone.advance(q, test, &mut hit);
                if i >= ta {
                    if (inp.prints)(ks.len()) {
                        let r = a.range(ta, ta + 1).next().expect("ta < na");
                        bail!(
                            "{}:{}: a blank line before this record: bedtools -sorted stops reading {} there and leaves out the rest of its output; remove the blank line (or leave out --sorted)",
                            inp.names[0],
                            line_of(inp.texts[0], r.off()),
                            inp.names[0]
                        );
                    }
                    continue;
                }
                let same = match inp.need {
                    Need::Any => (counts[i] > 0) == !ks.is_empty(),
                    Need::Count => counts[i] as usize == ks.len(),
                    Need::Keys => keys[starts[i]..starts[i + 1]] == ks[..],
                };
                if same {
                    continue;
                }
                if bhi as usize > tb {
                    bail!(
                        "{}:{}: a blank line before this record: bedtools -sorted stops reading {} there and misses the overlaps of the records after it; remove the blank line (or leave out --sorted)",
                        inp.names[1],
                        line_of(inp.texts[1], b[tb].off()),
                        inp.names[1]
                    );
                }
                bail!(
                    "{} and {}: the chromosomes are ordered so that bedtools -sorted never compares the records on {} (it would print {} hits for {} line {}, not {}); sort both files the same way, or give the order with --genome",
                    inp.names[0],
                    inp.names[1],
                    ord.name(ChromId(c as u32)),
                    counts[i],
                    inp.names[0],
                    line_of(inp.texts[0], q.off()),
                    ks.len()
                );
            }
        }
    }
    Ok(Swept { counts, keys, end: ta })
}

/// Checks that `recs` (from `name`, text `text`) is sorted as `--sorted`
/// needs, as bedtools checks each record it reads: a chromosome's records
/// together, by start; with a genome file of `genome` chromosomes (ids
/// `0..genome`, in its order), on its chromosomes, in its order. Returns
/// each chromosome's records (`lo..hi`, empty if none).
pub(crate) fn check_sorted<'r>(
    recs: impl Iterator<Item = &'r Rec>,
    name: &str,
    text: &[u8],
    chroms: &Chroms,
    genome: Option<(usize, &str)>,
) -> Result<Vec<(u32, u32)>> {
    let mut runs = vec![(0u32, 0u32); chroms.len()];
    let mut prev: Option<&Rec> = None;
    let cname = |c: ChromId| String::from_utf8_lossy(chroms.name(c)).into_owned();
    let line = |r: &Rec| line_of(text, r.off());
    for (i, r) in recs.enumerate() {
        let i = u32::try_from(i).map_err(|_| anyhow::anyhow!("{name}: more than 2^32 records"))?;
        match prev {
            Some(p) if p.chrom == r.chrom => {
                if r.start < p.start {
                    bail!(
                        "{name}:{}: not sorted: the start {} is below the start before it, {} (--sorted needs each file sorted by chromosome, then start)",
                        line(r),
                        r.start,
                        p.start
                    );
                }
                runs[r.chrom.idx()].1 = i + 1;
            }
            _ => {
                if let Some((g, gname)) = genome {
                    if r.chrom.idx() >= g {
                        bail!("{name}:{}: chromosome {} is not in the genome file {gname}", line(r), cname(r.chrom));
                    }
                    if let Some(p) = prev
                        && r.chrom.0 < p.chrom.0
                    {
                        bail!(
                            "{name}:{}: not sorted: chromosome {} comes after {}, but the genome file {gname} lists it first",
                            line(r),
                            cname(r.chrom),
                            cname(p.chrom)
                        );
                    }
                }
                if runs[r.chrom.idx()].1 > 0 {
                    bail!(
                        "{name}:{}: not sorted: chromosome {} comes back after another (--sorted needs each file sorted by chromosome, then start)",
                        line(r),
                        cname(r.chrom)
                    );
                }
                runs[r.chrom.idx()] = (i, i + 1);
            }
        }
        prev = Some(r);
    }
    Ok(runs)
}
