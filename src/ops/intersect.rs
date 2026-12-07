//! `mmbt intersect`, `join`, `filter` and `count`: the output modes of
//! `bedtools intersect -a A -b B`, as bedtools 2.31.1 prints them without
//! `-sorted` (read in its source and probed on 2026-12-06).
//!
//! - B is held in memory: per chromosome, an implicit interval tree
//!   ([`Tree`]) over bedtools' widened coordinates (zero-length records
//!   as `[s-1, e+1)`). With them, an overlap is `bs < ae && as < be`:
//!   touching intervals do not overlap, zero-length ones overlap what
//!   touches them.
//! - Hits come out in the order bedtools' `BinTree` finds them: by bin
//!   level (finest first), then bin number, then B's file order. Each B
//!   record's bin is computed once ([`bin_key`]) and the few hits of an A
//!   record are sorted by it. `--sort-hits` then sorts them as `-sortout`
//!   does (`std::sort` on start and end, from that order).
//! - `-f`/`-F` compare `float` fractions of the widened lengths; `-r`
//!   copies `-f` to `-F`; `-e` takes either. `-s`/`-S` need a strand on
//!   both sides: only BED6, BED12 and BED6-plus files have one, and
//!   bedtools refuses BED5 and bedGraph files outright.
//! - Coordinates in the output mix the two sides as bedtools does: the
//!   overlap part (`max(a.start, b.wstart)` to `min(a.end, b.wend)`) uses
//!   A's written coordinates and B's widened ones, so a zero-length B
//!   inside A gives `[s-1, s+1)`. `-wo` counts `min - max` bases, less two
//!   when B has zero length (so 0, -1 or -2).
//! - A is read whole and cut into pieces that are answered and printed in
//!   parallel, then written in order.

use crate::chrom::Chroms;
use crate::index::{Node, Tree};
use crate::ops::{BedType, check_bed12, pieces, put_header, put_rec, put_with_coords};
use crate::par;
use crate::parse::bed::{BedOpts, HeaderRule, read_bed};
use crate::rec::{Rec, Recs, Strand};
use crate::sort::std_sort;
use anyhow::{Result, bail};
use mmft::io::output::Out;
use std::path::Path;
use std::sync::Mutex;

/// What is printed per A record.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    /// the overlapping part of A, per hit (`intersect`)
    Part,
    /// A, per hit (`-wa`)
    Whole,
    /// A and B, per hit (`-wa -wb`)
    Join,
    /// the overlapping part of A and B, per hit (`-wb`)
    JoinPart,
    /// A, B and the bases they share, per hit (`-wo`)
    JoinBp,
    /// as `Join`, and A with an empty B when it has no hit (`-loj`)
    LeftJoin,
    /// as `JoinBp`, and A with an empty B and 0 when it has no hit
    /// (`-wao`)
    LeftJoinBp,
    /// A once if it has a hit (`-u`)
    Any,
    /// A if it has no hit (`-v`)
    NoHit,
    /// A and its number of hits (`-c`)
    Count,
}

impl Mode {
    /// The bedtools intersect options that print the same.
    pub fn bedtools_flags(self) -> &'static [&'static str] {
        match self {
            Mode::Part => &[],
            Mode::Whole => &["-wa"],
            Mode::Join => &["-wa", "-wb"],
            Mode::JoinPart => &["-wb"],
            Mode::JoinBp => &["-wo"],
            Mode::LeftJoin => &["-loj"],
            Mode::LeftJoinBp => &["-wao"],
            Mode::Any => &["-u"],
            Mode::NoHit => &["-v"],
            Mode::Count => &["-c"],
        }
    }
}

/// Which strands may overlap.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum StrandRule {
    /// any
    #[default]
    Any,
    /// the same, both known (`-s`)
    Same,
    /// opposite, both known (`-S`)
    Opposite,
}

/// Options for [`intersect`].
#[derive(Clone, Debug)]
pub struct IntersectOpts {
    /// what to print
    pub mode: Mode,
    /// `-f`: the fraction of A that must overlap
    pub frac_a: Option<f32>,
    /// `-F`: the fraction of B that must overlap
    pub frac_b: Option<f32>,
    /// `-r`: `-f` for B too
    pub reciprocal: bool,
    /// `-e`: either fraction is enough
    pub either: bool,
    /// `-s`/`-S`
    pub strand: StrandRule,
    /// `-header`: print A's header
    pub header: bool,
    /// `-sortout`
    pub sort_hits: bool,
    /// threads
    pub threads: usize,
}

/// The overlap test after the options are settled.
#[derive(Clone, Copy, Debug)]
struct Rule {
    fa: f32,
    fb: f32,
    either: bool,
    any_amount: bool,
    /// any overlap on any strand: nothing to check
    plain: bool,
    strand: StrandRule,
    a_strands: bool,
    b_strands: bool,
}

impl IntersectOpts {
    /// The fractions bedtools uses, after its checks.
    fn fractions(&self) -> Result<(f32, f32)> {
        for (f, flag) in [(self.frac_a, "-f"), (self.frac_b, "-F")] {
            if let Some(v) = f
                && !(v > 0.0 && v <= 1.0)
            {
                bail!("{flag} must be in (0, 1], not {v}");
            }
        }
        if self.frac_b.is_some() && self.frac_a.is_none() && self.either {
            bail!("-e needs -f");
        }
        if self.frac_b.is_some() && self.reciprocal {
            bail!("-r goes with -f alone, not -F");
        }
        let fa = self.frac_a.unwrap_or(0.0);
        let fb = if self.reciprocal && self.frac_a.is_some() { fa } else { self.frac_b.unwrap_or(0.0) };
        Ok((fa, fb))
    }
}

/// bedtools' bin scheme: 8 levels, the finest 16 kb (`BinTree.h`, with
/// its 32678 where 32768 was meant).
const OFFSETS: [i64; 8] =
    [262144 + 32678 + 4096 + 512 + 64 + 8 + 1, 32678 + 4096 + 512 + 64 + 8 + 1, 4096 + 512 + 64 + 8 + 1, 512 + 64 + 8 + 1, 64 + 8 + 1, 8 + 1, 1, 0];

/// The end beyond which bedtools' bin numbers of different levels collide
/// (32678 << 20) and its hit order breaks down; B records must end before
/// it.
pub const BIN_LIMIT: i64 = 32678 << 20;

/// A B record's place in bedtools' hit order: its bin level (finest
/// first), then its bin number, as `level << 22 | bin`. From widened
/// coordinates. A record bedtools cannot bin (`[-1, 1)`, a zero-length
/// record at 0, which makes bedtools stop) goes in the coarsest bin.
pub fn bin_key(ws: i64, we: i64) -> u32 {
    let (mut s, mut e) = (ws >> 14, (we - 1) >> 14);
    for (level, off) in OFFSETS.iter().enumerate() {
        if s == e {
            return ((level as u32) << 22) | (off + s) as u32;
        }
        s >>= 3;
        e >>= 3;
    }
    7 << 22
}

#[inline(always)]
fn strand_of(r: &Rec, has: bool) -> Strand {
    if has { r.strand() } else { Strand::Unknown }
}

/// bedtools' `Record::sameChromIntersects`, for a pair already known to
/// overlap.
#[inline]
fn passes(rule: &Rule, a: &Rec, b: &Rec, bs: i64, be: i64) -> bool {
    if rule.strand != StrandRule::Any {
        let (sa, sb) = (strand_of(a, rule.a_strands), strand_of(b, rule.b_strands));
        let ok = match rule.strand {
            StrandRule::Same => sa == sb && sa != Strand::Unknown,
            _ => sa != Strand::Unknown && sb != Strand::Unknown && sa != sb,
        };
        if !ok {
            return false;
        }
    }
    if rule.any_amount {
        return true;
    }
    let (as_, ae) = (a.wstart(), a.wend());
    let ob = ae.min(be) - as_.max(bs);
    let fa = ob as f32 / (ae - as_) as f32 >= rule.fa;
    let fb = ob as f32 / (be - bs) as f32 >= rule.fb;
    if rule.either { fa || fb } else { fa && fb }
}

/// A records per output piece.
const PIECE: usize = 1 << 16;

/// How A records are printed with their hits.
struct Emit<'a> {
    mode: Mode,
    sort_hits: bool,
    atext: &'a [u8],
    btext: &'a [u8],
    brecs: &'a [Rec],
    /// the empty B record of `-loj` and `-wao`
    null: &'a [u8],
}

impl Emit<'_> {
    /// Appends what A record `ar` prints, given its hits (keys from the
    /// trees, in any order).
    #[inline]
    fn record(&self, buf: &mut Vec<u8>, ar: &Rec, hits: &mut [u64], itoa: &mut itoa::Buffer) {
        let (mode, atext, btext) = (self.mode, self.atext, self.btext);
        match mode {
            Mode::Any | Mode::NoHit => {
                if hits.is_empty() == (mode == Mode::NoHit) {
                    put_rec(buf, atext, ar);
                    buf.push(b'\n');
                }
                return;
            }
            Mode::Count => {
                put_rec(buf, atext, ar);
                buf.push(b'\t');
                buf.extend_from_slice(itoa.format(hits.len()).as_bytes());
                buf.push(b'\n');
                return;
            }
            _ => {}
        }
        if hits.is_empty() {
            if matches!(mode, Mode::LeftJoin | Mode::LeftJoinBp) {
                put_rec(buf, atext, ar);
                buf.push(b'\t');
                buf.extend_from_slice(self.null);
                if mode == Mode::LeftJoinBp {
                    buf.extend_from_slice(b"\t0");
                }
                buf.push(b'\n');
            }
            return;
        }
        if hits.len() > 1 {
            hits.sort_unstable();
            if self.sort_hits {
                let brecs = self.brecs;
                std_sort(hits, |x, y| {
                    let (p, q) = (&brecs[*x as u32 as usize], &brecs[*y as u32 as usize]);
                    (p.wstart(), p.wend()) < (q.wstart(), q.wend())
                });
            }
        }
        for &h in hits.iter() {
            let br = &self.brecs[h as u32 as usize];
            let ms = (ar.start as i64).max(br.wstart());
            let me = (ar.end as i64).min(br.wend());
            match mode {
                Mode::Part => put_with_coords(buf, atext, ar, ms, me),
                Mode::Whole => put_rec(buf, atext, ar),
                Mode::JoinPart => {
                    put_with_coords(buf, atext, ar, ms, me);
                    buf.push(b'\t');
                    put_rec(buf, btext, br);
                }
                _ => {
                    put_rec(buf, atext, ar);
                    buf.push(b'\t');
                    put_rec(buf, btext, br);
                    if matches!(mode, Mode::JoinBp | Mode::LeftJoinBp) {
                        // bedtools corrects for a zero-length B only
                        let bp = if br.zero_len() { (me - 1) - (ms + 1) } else { me - ms };
                        buf.push(b'\t');
                        buf.extend_from_slice(itoa.format(bp).as_bytes());
                    }
                }
            }
            buf.push(b'\n');
        }
    }
}

/// `bedtools intersect -a A -b B` with the options `opts` stands for:
/// reads both (`None` for stdin, at most one of them) and writes to `out`.
pub fn intersect(a: Option<&Path>, b: Option<&Path>, out: &mut Out, opts: &IntersectOpts) -> Result<()> {
    let stdin = |p: Option<&Path>| p.is_none_or(|p| p.as_os_str() == "-");
    if stdin(a) && stdin(b) {
        bail!("A and B cannot both be stdin");
    }
    let threads = opts.threads.max(1);
    let (fa, fb) = opts.fractions()?;
    let stranded = opts.strand != StrandRule::Any;
    let bopts = BedOpts { strand: stranded, header: HeaderRule::New };
    let mut chroms = Chroms::new();
    let mut bbed = read_bed(b, &mut chroms, bopts, threads)?;
    let b_chroms = chroms.len();
    let abed = read_bed(a, &mut chroms, bopts, threads)?;
    let (atype, btype) = (BedType::of(&abed), BedType::of(&bbed));
    for (bed, t) in [(&abed, atype), (&bbed, btype)] {
        if stranded && !t.strand_allowed() {
            bail!("{}: -s and -S need a strand column (column 6); bedtools also refuses this file", bed.name);
        }
    }
    check_bed12(&abed)?;
    check_bed12(&bbed)?;
    let rule = Rule {
        fa,
        fb,
        either: opts.either,
        any_amount: fa == 0.0 && fb == 0.0,
        plain: fa == 0.0 && fb == 0.0 && opts.strand == StrandRule::Any,
        strand: opts.strand,
        a_strands: atype.has_strand(),
        b_strands: btype.has_strand(),
    };

    // B: records in file order, their bins, and a tree per chromosome
    let brecs = bbed.recs.to_vec();
    bbed.recs = Recs::default();
    if u32::try_from(brecs.len()).is_err() {
        bail!("{}: more than 2^32 records", bbed.name);
    }
    // each tree node carries the record's place in bedtools' hit order,
    // bin key then file order, which is also its number
    let mut per: Vec<Vec<Node>> = vec![Vec::new(); b_chroms];
    for (i, r) in brecs.iter().enumerate() {
        if r.wend() > BIN_LIMIT {
            bail!(
                "{}: {}:{}-{} ends beyond {BIN_LIMIT}, where bedtools' bins stop working (bedtools fails or repeats hits there)",
                bbed.name,
                String::from_utf8_lossy(chroms.name(r.chrom)),
                r.start,
                r.end
            );
        }
        let key = (bin_key(r.wstart(), r.wend()) as u64) << 32 | i as u64;
        per[r.chrom.idx()].push(Node::new(r.wstart(), r.wend(), key));
    }
    let slots: Vec<Mutex<Option<Vec<Node>>>> = per.into_iter().map(|v| Mutex::new(Some(v))).collect();
    let built: Vec<Mutex<Tree>> = (0..b_chroms).map(|_| Mutex::new(Tree::default())).collect();
    par::each(b_chroms, threads, |c| {
        let items = slots[c].lock().unwrap_or_else(|e| e.into_inner()).take().unwrap_or_default();
        *built[c].lock().unwrap_or_else(|e| e.into_inner()) = Tree::new(items);
    });
    let trees: Vec<Tree> = built.into_iter().map(|m| m.into_inner().unwrap_or_else(|e| e.into_inner())).collect();

    let mut head = Vec::new();
    if opts.header {
        put_header(&mut head, &abed.text, &abed.header);
    }
    out.put(&head)?;

    let mut null = Vec::new();
    btype.put_null(&mut null, bbed.ncols);
    let emit = Emit { mode: opts.mode, sort_hits: opts.sort_hits, atext: &abed.text, btext: &bbed.text, brecs: &brecs, null: &null };
    let query = |ar: &Rec, hits: &mut Vec<u64>| {
        if let Some(t) = trees.get(ar.chrom.idx()) {
            t.query(ar.wstart(), ar.wend(), |key, bs, be| {
                if rule.plain || passes(&rule, ar, &brecs[key as u32 as usize], bs, be) {
                    hits.push(key);
                }
            });
        }
    };
    let ps = pieces(abed.recs.len(), PIECE);
    par::ordered(
        ps.len(),
        threads,
        |p, buf| {
            let (lo, hi) = ps[p];
            let mut itoa = itoa::Buffer::new();
            let mut hits: Vec<u64> = Vec::new();
            let mut prev: Option<&Rec> = None;
            let in_order = abed.recs.range(lo, hi).all(|r| {
                let ok = prev.is_none_or(|q| q.chrom != r.chrom || q.start <= r.start);
                prev = Some(r);
                ok
            });
            if in_order {
                for ar in abed.recs.range(lo, hi) {
                    hits.clear();
                    query(ar, &mut hits);
                    emit.record(buf, ar, &mut hits, &mut itoa);
                }
                return;
            }
            // unsorted A: query in chromosome and start order, so that
            // neighbouring queries share tree nodes in the cache (a third
            // faster on 1M random records against 10M), keep each record's
            // hits, then print in A's order
            let recs: Vec<&Rec> = abed.recs.range(lo, hi).collect();
            let mut order: Vec<(u32, u64, u32)> = recs.iter().enumerate().map(|(i, r)| (r.chrom.0, r.start, i as u32)).collect();
            order.sort_unstable();
            let mut span = vec![(0usize, 0usize); recs.len()];
            for &(_, _, i) in &order {
                let a = hits.len();
                query(recs[i as usize], &mut hits);
                span[i as usize] = (a, hits.len());
            }
            for (ar, &(a, b)) in recs.iter().zip(&span) {
                emit.record(buf, ar, &mut hits[a..b], &mut itoa);
            }
        },
        |b| out.put(b),
    )?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bins_as_bedtools() {
        // one 16 kb bin
        assert_eq!(bin_key(0, 16384), 299503);
        assert_eq!(bin_key(16384, 16385), 299504);
        // across a 16 kb boundary: level 1
        assert_eq!(bin_key(16383, 16385), (1 << 22) | 37359);
        // the whole first 2^35 bases: level 7, bin 0
        assert_eq!(bin_key(0, 1 << 35), 7 << 22);
        // a zero-length record at 0, which bedtools cannot bin
        assert_eq!(bin_key(-1, 1), 7 << 22);
        // finer levels sort first
        assert!(bin_key(100, 200) < bin_key(16000, 17000));
    }

    #[test]
    fn fraction_checks() {
        let o = |fa, fb, r, e| IntersectOpts {
            mode: Mode::Part,
            frac_a: fa,
            frac_b: fb,
            reciprocal: r,
            either: e,
            strand: StrandRule::Any,
            header: false,
            sort_hits: false,
            threads: 1,
        };
        assert_eq!(o(Some(0.5), None, true, false).fractions().unwrap(), (0.5, 0.5));
        assert_eq!(o(Some(0.5), Some(0.2), false, true).fractions().unwrap(), (0.5, 0.2));
        assert_eq!(o(None, None, true, true).fractions().unwrap(), (0.0, 0.0));
        assert!(o(Some(0.0), None, false, false).fractions().is_err());
        assert!(o(Some(1.5), None, false, false).fractions().is_err());
        assert!(o(None, Some(0.5), false, true).fractions().is_err());
        assert!(o(Some(0.5), Some(0.5), true, false).fractions().is_err());
    }
}
