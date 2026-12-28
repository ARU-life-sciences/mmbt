//! Printing the records in a region: htslib 1.19's `hts_itr_query` (which
//! chunks of the file to read) and `hts_itr_next` (reading them), as
//! `tabix FILE REGION` runs them.

use super::bgzf::{Cursor, PREFETCH};
use super::index::{Format, Index, bin_first, bin_level, bin_parent};
use super::parse::parse1;
use super::region::{Parsed, parse_region};
use anyhow::{Result, bail};
use std::io::Write;

/// Where reading the region ending at `end` (exclusive) of sequence `tid`
/// most likely stops, so that only the chunks before it are inflated ahead
/// of reading: the larger of a `.tbi` linear index's entries for the two
/// windows after the one holding `end - 1`, about where the first records
/// past the region lie. Reading stops at the first of those, and chunks
/// that start after it are never reached (in a VCF, half of a region's
/// chunks, holding structural variants in larger bins). `u64::MAX` (every
/// chunk) near the end of the linear index, and for a CSI index, which has
/// none: there reading starts where a bin starts, before the region, and
/// goes on through most of the chunks. Only a guess: reading does not
/// depend on it.
fn likely_stop(idx: &Index, tid: i32, end: i64) -> u64 {
    if idx.format != Format::Tbi {
        return u64::MAX;
    }
    let Some(r) = usize::try_from(tid).ok().and_then(|t| idx.refs.get(t)) else { return 0 };
    let lin = r.linear();
    let w = ((end.max(1) - 1) >> idx.min_shift) as usize + 1;
    if w + 1 >= lin.len() {
        return u64::MAX;
    }
    lin[w].max(lin[w + 1])
}

/// The chunks htslib reads for `[beg, end)` of sequence `tid`: `None`
/// when htslib makes no iterator, else the chunks (maybe none).
pub(crate) fn chunks(idx: &Index, tid: i32, beg: i64, end: i64) -> Option<Vec<(u64, u64)>> {
    let Some(r) = usize::try_from(tid).ok().and_then(|t| idx.refs.get(t)) else {
        return Some(Vec::new());
    };
    let beg = beg.max(0);
    if end < beg {
        return None;
    }
    let unmapped = match r.bin(idx.meta_bin()) {
        Some(b) => b.chunks.get(1).map_or(0, |c| c.1 as u32),
        None => 1,
    };
    if r.bins().is_empty() {
        return Some(Vec::new());
    }
    let (ms, nl) = (idx.min_shift, idx.depth);
    // min_off: from the first bin at or left of beg's window
    let rel_off = (beg >> ms) as u32;
    let mut bin = bin_first(nl) + rel_off as i32;
    let mut found = None;
    loop {
        if let Some(b) = r.bin(bin as u32) {
            found = Some(b);
            break;
        }
        let first = (bin_parent(bin) << 3) + 1;
        bin = if bin > first { bin - 1 } else { bin_parent(bin) };
        if bin == 0 {
            break;
        }
    }
    if bin == 0 {
        found = r.bin(0);
    }
    let mut min_off = found.map_or(0, |b| b.loff);
    if idx.format == Format::Tbi && (rel_off as usize) < r.linear().len() {
        let lin = r.linear();
        if min_off < lin[rel_off as usize] {
            min_off = lin[rel_off as usize];
        }
        if unmapped != 0 {
            let mut t = rel_off as i64 - 1;
            while t >= 0 {
                if lin[t as usize] < min_off {
                    min_off = lin[t as usize];
                    break;
                }
                t -= 1;
            }
            if let Some(b) = found
                && (min_off < b.loff || t < 0)
            {
                min_off = b.loff;
            }
        }
    } else if unmapped != 0
        && let Some(b) = found
    {
        min_off = b.loff;
    }
    // max_off: the first chunk of a bin right of end
    let top = ms + 3 * nl;
    let max_off = if end < 1i64 << top {
        let mut bin = (bin_first(nl) as i64 + ((end - 1) >> ms) + 1) as i32;
        if bin as i64 >= idx.n_bins() as i64 {
            bin = 0;
        }
        loop {
            while bin % 8 == 1 {
                bin = bin_parent(bin);
            }
            if bin == 0 {
                break u64::MAX;
            }
            if let Some(b) = r.bin(bin as u32)
                && let Some(c) = b.chunks.first()
            {
                break c.0;
            }
            bin += 1;
        }
    } else {
        u64::MAX
    };
    // the bins overlapping [beg, end)
    let end = end.min(1i64 << top);
    if beg >= end {
        return Some(Vec::new());
    }
    let end1 = end - 1;
    let mut count = 0i64;
    for l in 0..=nl {
        let s = top - 3 * l;
        count += (end1 >> s) - (beg >> s) + 1;
    }
    let mut bins: Vec<u32> = Vec::new();
    if count < 4 * r.bins().len() as i64 {
        let mut t = 0i64;
        for l in 0..=nl {
            let s = top - 3 * l;
            for i in t + (beg >> s)..=t + (end1 >> s) {
                if r.bin(i as u32).is_some() {
                    bins.push(i as u32);
                }
            }
            t += 1i64 << (3 * l);
        }
    } else {
        for b in r.bins() {
            let l = bin_level(b.bin as i32);
            if l > nl {
                continue;
            }
            let first = bin_first(l) as i64;
            let s = top - 3 * l;
            if first + (beg >> s) <= b.bin as i64 && b.bin as i64 <= first + (end1 >> s) {
                bins.push(b.bin);
            }
        }
    }
    let mut off: Vec<(u64, u64, u64)> = Vec::new();
    for bn in bins {
        for (j, &(u, v)) in r.bin(bn).unwrap().chunks.iter().enumerate() {
            if v > min_off && u < max_off {
                off.push((u.max(min_off), v.min(max_off), (tid as u64) << 32 | j as u64));
            }
        }
    }
    if off.is_empty() {
        return Some(Vec::new());
    }
    off.sort_by_key(|c| (c.0, c.2));
    // drop chunks inside the one before
    let mut l = 0;
    for i in 1..off.len() {
        if off[l].1 < off[i].1 {
            l += 1;
            off[l] = off[i];
        }
    }
    off.truncate(l + 1);
    // overlaps between neighbours (from the merging of bins)
    for i in 1..off.len() {
        if off[i - 1].1 >= off[i].0 {
            off[i - 1].1 = off[i].0;
        }
    }
    // join chunks that meet in one block
    let mut l = 0;
    for i in 1..off.len() {
        if off[l].1 >> 16 == off[i].0 >> 16 {
            off[l].1 = off[i].1;
        } else {
            l += 1;
            off[l] = off[i];
        }
    }
    off.truncate(l + 1);
    Some(off.into_iter().map(|c| (c.0, c.1)).collect())
}

/// What to print: a region, every record (`.`), or the records with no
/// position (`*`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Target {
    /// sequence id and `[beg, end)`, 0-based (`beg` may be -1, read as 0)
    Range(i32, i64, i64),
    /// `.`
    All,
    /// `*`
    NoCoor,
}

/// What a region gave.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Outcome {
    /// this many records printed
    Printed(u64),
    /// the region names nothing to print, or is not a region (tabix goes on
    /// to the next one, as mmbt does): why
    Skipped(String),
}

/// Reads a BGZF file's records with its index, as tabix does.
pub struct Query<'a> {
    index: &'a Index,
    cur: Cursor<'a>,
    what: &'a str,
    line: Vec<u8>,
    /// the sequence of the record read last, and its id
    last: (Vec<u8>, i32),
    /// lines in the chunks read that are not records (comments, lines
    /// that do not parse), passed over; tabix stops with an error at them
    pub skipped: u64,
}

impl<'a> Query<'a> {
    /// A query of BGZF data `data` (named `what` in messages) with its
    /// index.
    pub fn new(data: &'a [u8], index: &'a Index, what: &'a str) -> Query<'a> {
        Query { index, cur: Cursor::new(data, what), what, line: Vec::new(), last: (Vec::new(), -1), skipped: 0 }
    }

    /// A query of a file's map, which gives back the pages it has read as
    /// it reads on (so printing every record of a big file does not count
    /// the file as memory used).
    pub fn over_map(map: &'a memmap2::Mmap, index: &'a Index, what: &'a str) -> Query<'a> {
        Query { index, cur: Cursor::over_map(map, what), what, line: Vec::new(), last: (Vec::new(), -1), skipped: 0 }
    }

    /// Threads to inflate blocks on, ahead of reading them (1: none).
    pub fn set_threads(&mut self, n: usize) {
        self.cur.set_threads(n);
    }

    /// What region string `reg` asks for, as tabix reads it: a region
    /// (`chr1:1,000-2,000`; 1-based, inclusive), `.` or `*`; else why
    /// there is nothing to print (tabix goes on to the next region).
    pub fn target(&self, reg: &str) -> std::result::Result<Target, String> {
        match reg {
            "." => Ok(Target::All),
            "*" => Ok(Target::NoCoor),
            _ => {
                let index = self.index;
                match parse_region(reg, |n| index.id(n)) {
                    Parsed::Range(t, b, e) => Ok(Target::Range(t, b, e)),
                    Parsed::Nothing(why) | Parsed::Bad(why) => Err(why),
                }
            }
        }
    }

    /// Prints the records of each target, in order (a record in two
    /// regions is printed twice), as `tabix FILE REGION...` does. With
    /// several threads, the blocks of the next regions are inflated
    /// together, ahead of reading them. Returns how many records.
    pub fn run(&mut self, targets: &[Target], out: &mut dyn Write) -> Result<u64> {
        let mut n = 0;
        let mut t = 0;
        while t < targets.len() {
            match targets[t] {
                Target::All => {
                    n += self.all(out)?;
                    t += 1;
                }
                Target::NoCoor => {
                    n += self.no_coor(out)?;
                    t += 1;
                }
                Target::Range(..) => {
                    // the next regions, up to PREFETCH blocks between them:
                    // the first block of the chunks reading will most likely
                    // reach (how far it reads on is not known; the cursor
                    // reads ahead as it goes)
                    let mut batch = Vec::new();
                    let mut starts = Vec::new();
                    while let Some(&Target::Range(tid, b, e)) = targets.get(t) {
                        let off = chunks(self.index, tid, b, e);
                        if self.cur.threads() > 1 {
                            let stop = likely_stop(self.index, tid, e);
                            for (k, &(u, _)) in off.iter().flatten().enumerate() {
                                if k == 0 || u < stop {
                                    self.cur.block_starts(u >> 16, u >> 16, PREFETCH, &mut starts);
                                }
                            }
                        }
                        batch.push((tid, b, e, off));
                        t += 1;
                        if starts.len() >= PREFETCH {
                            break;
                        }
                    }
                    starts.sort_unstable();
                    starts.dedup();
                    self.cur.prefetch(&starts);
                    for (tid, b, e, off) in batch {
                        if let Some(off) = off {
                            n += self.read_chunks(tid, b, e, &off, out)?;
                        }
                    }
                }
            }
        }
        Ok(n)
    }

    /// The next line: `None` at the end, `Some(None)` for a line that is
    /// not a record, else its sequence id and interval.
    fn record(&mut self) -> Result<Option<Option<(i32, i64, i64)>>> {
        if !self.cur.getline(&mut self.line)? {
            return Ok(None);
        }
        let mut warn = 0;
        let Some(iv) = parse1(&self.index.conf, &self.line, &mut warn) else {
            self.skipped += 1;
            return Ok(Some(None));
        };
        let name = &self.line[iv.name.0..iv.name.1];
        if self.last.1 >= 0 && name == self.last.0.as_slice() {
            return Ok(Some(Some((self.last.1, iv.beg, iv.end))));
        }
        match self.index.id(name) {
            Some(t) => {
                self.last.0.clear();
                self.last.0.extend_from_slice(name);
                self.last.1 = t;
                Ok(Some(Some((t, iv.beg, iv.end))))
            }
            None => bail!(
                "{}: a record of {} is in the file but not in its index: the index is stale (rebuild it with `mmbt index {0} --force`)",
                self.what,
                String::from_utf8_lossy(name)
            ),
        }
    }

    /// Prints the line read last, as tabix's `puts` does (up to a NUL).
    fn print(&mut self, out: &mut dyn Write) -> std::io::Result<()> {
        // up to a NUL, as tabix prints the line as a C string
        let n = memchr::memchr(0, &self.line).unwrap_or(self.line.len());
        self.line.truncate(n);
        self.line.push(b'\n');
        out.write_all(&self.line)
    }

    /// Prints the records of sequence `tid` overlapping `[beg, end)`
    /// (0-based, half-open), in file order, as htslib's iterator finds
    /// them. Returns how many.
    pub fn range(&mut self, tid: i32, beg: i64, end: i64, out: &mut dyn Write) -> Result<u64> {
        match chunks(self.index, tid, beg, end) {
            Some(off) => self.read_chunks(tid, beg, end, &off, out),
            None => Ok(0),
        }
    }

    /// Reads the chunks htslib's iterator reads for a region, and prints
    /// its records.
    fn read_chunks(&mut self, tid: i32, beg: i64, end: i64, off: &[(u64, u64)], out: &mut dyn Write) -> Result<u64> {
        if off.is_empty() {
            return Ok(0);
        }
        let beg = beg.max(0);
        let (mut i, mut curr_off, mut n) = (-1isize, 0u64, 0u64);
        loop {
            if curr_off == 0 || curr_off >= off[i as usize].1 {
                if i == off.len() as isize - 1 {
                    break;
                }
                let next = off[(i + 1) as usize].0;
                // htslib sets curr_off to the new tell here; the record read
                // next replaces it before it is looked at
                if i < 0 || off[i as usize].1 != next {
                    self.cur.seek(next);
                }
                i += 1;
                self.cur.read_ahead_to(off[i as usize].1 >> 16);
            }
            match self.record()? {
                None => break,
                Some(None) => curr_off = self.cur.tell(),
                Some(Some((t, b, e))) => {
                    curr_off = self.cur.tell();
                    if t != tid || b >= end {
                        break;
                    }
                    if e > beg && end > b {
                        self.print(out)?;
                        n += 1;
                    }
                }
            }
        }
        Ok(n)
    }

    /// Prints every record from virtual offset `off` to the end.
    fn rest(&mut self, off: u64, out: &mut dyn Write) -> Result<u64> {
        // htslib seeks only when off is not 0, so after another region a
        // file with no header is read on from where that region stopped
        self.cur.seek(off);
        self.cur.read_ahead_to(u64::MAX);
        let mut n = 0;
        while let Some(r) = self.record()? {
            if r.is_some() {
                self.print(out)?;
                n += 1;
            }
        }
        Ok(n)
    }

    /// Prints every record, as the region `.` does.
    pub fn all(&mut self, out: &mut dyn Write) -> Result<u64> {
        let meta = self.index.meta_bin();
        let first = self.index.refs.iter().filter_map(|r| r.meta(meta)?.chunks.first().map(|c| c.0)).min();
        match first.or((self.index.n_no_coor > 0).then_some(0)) {
            Some(off) => self.rest(off, out),
            None => Ok(0),
        }
    }

    /// Prints the records of region `reg`, as `tabix FILE REG` does: a
    /// region string (`chr1:1,000-2,000`; 1-based, inclusive), `.` for
    /// every record, or `*` for records with no position.
    pub fn region(&mut self, reg: &str, out: &mut dyn Write) -> Result<Outcome> {
        Ok(match self.target(reg) {
            Ok(t) => Outcome::Printed(self.run(&[t], out)?),
            Err(why) => Outcome::Skipped(why),
        })
    }

    /// Prints the records with no position, as the region `*` does (none in
    /// BED, GFF or VCF).
    pub fn no_coor(&mut self, out: &mut dyn Write) -> Result<u64> {
        let meta = self.index.meta_bin();
        let last = self.index.refs.iter().filter_map(|r| r.meta(meta)?.chunks.first().map(|c| c.1)).max();
        match last.or((self.index.n_no_coor > 0).then_some(0)) {
            Some(off) => self.rest(off, out),
            None => Ok(0),
        }
    }

    /// Prints the header, as `tabix -h` does: the lines at the top that
    /// start with the comment character; for BED, `track` and `browser`
    /// lines too (mmbt's index takes them as header lines).
    pub fn header(&mut self, out: &mut dyn Write) -> Result<u64> {
        let c = self.index.conf;
        let bed = c.zero_based() && (c.sc, c.bc, c.ec) == (1, 2, 3);
        self.cur.seek(0);
        let mut n = 0;
        while self.cur.getline(&mut self.line)? {
            let l = &self.line;
            let meta = l.first().is_some_and(|&b| b as i8 as i32 == c.meta);
            if !meta && !(bed && (l.starts_with(b"track") || l.starts_with(b"browser"))) {
                break;
            }
            self.print(out)?;
            n += 1;
        }
        Ok(n)
    }
}
