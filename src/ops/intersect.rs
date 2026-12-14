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
//! - The one way two records that only touch can pass: `-e` with `-f` and
//!   no `-F`, where bedtools finds `0 >= 0` bases enough for B. Even then
//!   it sees only those in the bins it looks in, which depend on where
//!   16 kb boundaries fall.
//! - A is read whole and cut into pieces that are answered and printed in
//!   parallel, then written in order.
//! - With `--sorted` (`-sorted`), bedtools sweeps through both files
//!   instead, which finds hits in another order and misses some: that path
//!   is [`crate::ops::sweep`]. Both files are then read as streams, and
//!   chunks of A are printed in parallel as the sweep finishes them.

use crate::chrom::Chroms;
use crate::genome::read_genome;
use crate::index::{Node, Tree};
use crate::ops::sweep::{Keep, Package, SweepOpts, sweep};
use crate::ops::{BedType, check_bed12, line_of, pieces, put_header, put_rec, put_with_coords};
use crate::par;
use crate::parse::bed::{BedOpts, HeaderRule, read_bed_at};
use crate::pipe::{Halt, HaltOnPanic, Pool, Slots};
use crate::rec::{Rec, Recs, Strand};
use crate::sort::std_sort;
use crate::stream::{BedStream, Halted, Shared, StreamOpts};
use crate::text::plain_size;
use anyhow::{Result, bail};
use mmft::io::output::Out;
use mmio::log::{Progress, Unit, fmt};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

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

/// Options for [`intersect`]: start from [`IntersectOpts::new`] and set
/// what differs (fields may be added in later versions).
///
/// ```
/// use mmbt::{IntersectOpts, Mode, StrandRule};
/// // bedtools intersect -wo -f 0.5 -s -sorted
/// let mut opts = IntersectOpts::new(Mode::JoinBp);
/// opts.frac_a = Some(0.5);
/// opts.strand = StrandRule::Same;
/// opts.sorted = true;
/// assert_eq!(opts.mode.bedtools_flags(), ["-wo"]);
/// ```
#[derive(Clone, Debug)]
#[non_exhaustive]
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
    /// `-sorted`: both files are sorted; sweep instead of indexing B
    pub sorted: bool,
    /// `-g`: the chromosome order of `-sorted`
    pub genome: Option<PathBuf>,
    /// threads
    pub threads: usize,
}

impl Mode {
    /// Whether bedtools must answer every A record (`_runToQueryEnd`);
    /// otherwise its sweep stops when B runs out.
    fn run_to_query_end(self) -> bool {
        matches!(self, Mode::NoHit | Mode::Count | Mode::JoinBp | Mode::LeftJoinBp | Mode::LeftJoin)
    }

    /// What the output needs of each hit.
    fn keep(self) -> Keep {
        match self {
            Mode::Part => Keep::Coords,
            Mode::Whole | Mode::Any | Mode::NoHit | Mode::Count => Keep::Count,
            _ => Keep::Text,
        }
    }

    /// Whether the output shows the B records of hits, as text or as the
    /// coordinates of the overlap.
    fn shows_b(self) -> bool {
        !matches!(self, Mode::Whole | Mode::Any | Mode::NoHit | Mode::Count)
    }

    /// What the run log calls the work, after the command: `joining 38%`.
    fn verb(self) -> &'static str {
        match self {
            Mode::Part | Mode::Whole => "intersecting",
            Mode::Join | Mode::JoinPart | Mode::JoinBp | Mode::LeftJoin | Mode::LeftJoinBp => "joining",
            Mode::Any | Mode::NoHit => "filtering",
            Mode::Count => "counting",
        }
    }

    /// Whether an A record with `n` hits prints anything.
    fn prints(self, n: usize) -> bool {
        match self {
            Mode::NoHit => n == 0,
            Mode::Count | Mode::LeftJoin | Mode::LeftJoinBp => true,
            _ => n > 0,
        }
    }
}

/// The overlap test after the options are settled.
#[derive(Clone, Copy, Debug)]
struct Rule {
    fa: f32,
    fb: f32,
    either: bool,
    any_amount: bool,
    /// records that only touch pass (`-e`, `-f`, no `-F`)
    touch: bool,
    /// any overlap on any strand: nothing to check
    plain: bool,
    strand: StrandRule,
    a_strands: bool,
    b_strands: bool,
}

impl IntersectOpts {
    /// Options printing `mode`, with bedtools' defaults for the rest (any
    /// overlap, either strand, hits in bedtools' order, files indexed, not
    /// swept) and [`crate::default_threads`] threads.
    pub fn new(mode: Mode) -> IntersectOpts {
        IntersectOpts {
            mode,
            frac_a: None,
            frac_b: None,
            reciprocal: false,
            either: false,
            strand: StrandRule::Any,
            header: false,
            sort_hits: false,
            sorted: false,
            genome: None,
            threads: crate::default_threads(),
        }
    }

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

impl Rule {
    fn new(opts: &IntersectOpts, (fa, fb): (f32, f32), atype: BedType, btype: BedType) -> Rule {
        Rule {
            fa,
            fb,
            either: opts.either,
            any_amount: fa == 0.0 && fb == 0.0,
            touch: opts.either && fa > 0.0 && fb == 0.0,
            plain: fa == 0.0 && fb == 0.0 && opts.strand == StrandRule::Any,
            strand: opts.strand,
            a_strands: atype.has_strand(),
            b_strands: btype.has_strand(),
        }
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

/// Whether bedtools' `BinTree::getHits` looks in the bin of a B record
/// (its [`bin_key`]) for an A record at `[qs, qe)` (widened): at each
/// level it scans the bins from `qs`'s to `qe - 1`'s.
fn bin_scanned(key: u32, qs: i64, qe: i64) -> bool {
    let level = (key >> 22) as usize;
    let bin = (key & ((1 << 22) - 1)) as i64 - OFFSETS[level];
    let shift = 14 + 3 * level as u32;
    (qs >> shift) <= bin && bin <= ((qe - 1) >> shift)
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

/// bedtools' `Record::sameChromIntersects`, for two records on one
/// chromosome.
#[inline]
fn intersects(rule: &Rule, a: &Rec, b: &Rec) -> bool {
    let (bs, be) = (b.wstart(), b.wend());
    let (ms, me) = (a.wstart().max(bs), a.wend().min(be));
    if me < ms || (me == ms && !rule.touch) {
        return false;
    }
    rule.plain || passes(rule, a, b, bs, be)
}

/// A records per output piece.
const PIECE: usize = 1 << 16;

/// How A records are printed with their hits.
struct Emit<'a> {
    mode: Mode,
    sort_hits: bool,
    /// the empty B record of `-loj` and `-wao`
    null: &'a [u8],
}

impl Emit<'_> {
    /// Appends what A record `ar` (its line in `atext`) prints, given its
    /// `n` hits in bedtools' order: `get` gives each hit's B record, whose
    /// line is in `btext`. Where only `n` counts (`-wa`, `-u`, `-v`, `-c`)
    /// the hits may be left out.
    #[inline]
    #[allow(clippy::too_many_arguments)]
    fn record<H: Copy>(
        &self,
        buf: &mut Vec<u8>,
        atext: &[u8],
        btext: &[u8],
        ar: &Rec,
        n: usize,
        hits: &mut [H],
        get: impl Fn(&H) -> Rec,
        itoa: &mut itoa::Buffer,
    ) {
        let mode = self.mode;
        match mode {
            Mode::Any | Mode::NoHit => {
                if (n == 0) == (mode == Mode::NoHit) {
                    put_rec(buf, atext, ar);
                    buf.push(b'\n');
                }
                return;
            }
            Mode::Count => {
                put_rec(buf, atext, ar);
                buf.push(b'\t');
                buf.extend_from_slice(itoa.format(n).as_bytes());
                buf.push(b'\n');
                return;
            }
            Mode::Whole => {
                for _ in 0..n {
                    put_rec(buf, atext, ar);
                    buf.push(b'\n');
                }
                return;
            }
            _ => {}
        }
        if n == 0 {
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
        if self.sort_hits && hits.len() > 1 {
            std_sort(hits, |x, y| {
                let (p, q) = (get(x), get(y));
                (p.wstart(), p.wend()) < (q.wstart(), q.wend())
            });
        }
        for h in hits.iter() {
            let br = get(h);
            let ms = (ar.start as i64).max(br.wstart());
            let me = (ar.end as i64).min(br.wend());
            match mode {
                Mode::Part => put_with_coords(buf, atext, ar, ms, me),
                Mode::JoinPart => {
                    put_with_coords(buf, atext, ar, ms, me);
                    buf.push(b'\t');
                    put_rec(buf, btext, &br);
                }
                _ => {
                    put_rec(buf, atext, ar);
                    buf.push(b'\t');
                    put_rec(buf, btext, &br);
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
/// reads both (`-` for stdin, at most one of them) and writes to `out`.
pub fn intersect(a: impl AsRef<Path>, b: impl AsRef<Path>, out: &mut Out, opts: &IntersectOpts) -> Result<()> {
    let (a, b) = (crate::text::file_or_stdin(a.as_ref()), crate::text::file_or_stdin(b.as_ref()));
    let stdin = |p: Option<&Path>| p.is_none_or(|p| p.as_os_str() == "-");
    if stdin(a) && stdin(b) {
        bail!("A and B cannot both be stdin");
    }
    let threads = opts.threads.max(1);
    let (fa, fb) = opts.fractions()?;
    let stranded = opts.strand != StrandRule::Any;
    let bopts = BedOpts { strand: stranded, header: HeaderRule::New };
    // a genome file's chromosomes come first, so their ids are its order
    let mut chroms = match &opts.genome {
        Some(g) => read_genome(g)?,
        None => Chroms::new(),
    };
    let in_genome = chroms.len();
    for c in 0..in_genome as u32 {
        let c = crate::chrom::ChromId(c);
        if chroms.length(c) == Some(0) {
            bail!(
                "{}: chromosome {} has length 0 (bedtools also refuses this)",
                opts.genome.as_deref().map(Path::display).expect("a genome file"),
                String::from_utf8_lossy(chroms.name(c))
            );
        }
    }
    if opts.sorted {
        // the bytes read of both files, against their sizes when both are
        // plain files
        let total = plain_size(a).zip(plain_size(b)).map(|(x, y)| x + y);
        let progress = mmio::log::progress(opts.mode.verb(), total, Unit::Bytes);
        let r = intersect_sorted(a, b, out, opts, chroms, in_genome, (fa, fb), bopts, &progress);
        progress.finish();
        return r;
    }
    let mut bbed = read_bed_at(b, &mut chroms, bopts, threads)?;
    let b_chroms = chroms.len();
    let abed = read_bed_at(a, &mut chroms, bopts, threads)?;
    // without --sorted bedtools only checks that the genome file has every
    // chromosome
    if let Some(g) = &opts.genome
        && chroms.len() > in_genome
    {
        let (bed, r) = [&bbed, &abed]
            .into_iter()
            .find_map(|bed| bed.recs.iter().find(|r| r.chrom.0 as usize >= in_genome).map(|r| (bed, r)))
            .expect("a record on the new chromosome");
        bail!(
            "{}:{}: chromosome {} is not in the genome file {}",
            bed.name,
            line_of(&bed.text, r.off()),
            String::from_utf8_lossy(chroms.name(r.chrom)),
            g.display()
        );
    }
    let (atype, btype) = (BedType::of(&abed), BedType::of(&bbed));
    for (bed, t) in [(&abed, atype), (&bbed, btype)] {
        if stranded && !t.strand_allowed() {
            bail!("{}: -s and -S need a strand column (column 6); bedtools also refuses this file", bed.name);
        }
    }
    check_bed12(&abed)?;
    check_bed12(&bbed)?;
    let rule = Rule::new(opts, (fa, fb), atype, btype);

    // B: records in file order
    let brecs = bbed.recs.to_vec();
    bbed.recs = Recs::default();
    if u32::try_from(brecs.len()).is_err() {
        bail!("{}: more than 2^32 records", bbed.name);
    }
    let mut head = Vec::new();
    if opts.header {
        put_header(&mut head, &abed.text, &abed.header);
    }
    let mut null = Vec::new();
    btype.put_null(&mut null, bbed.ncols);
    let mode = opts.mode;

    // the index path: each B record's bin, and a tree per chromosome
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
    mmio::log::detail!("indexed {} records of {}", fmt::count(brecs.len() as u64), bbed.name);

    out.put(&head)?;
    let emit = Emit { mode, sort_hits: opts.sort_hits, null: &null };
    // hits come as tree keys, to be put in bin order where it shows
    let ordered = mode.keep() != Keep::Count;
    let print = |buf: &mut Vec<u8>, ar: &Rec, hits: &mut [u64], itoa: &mut itoa::Buffer| {
        if ordered && hits.len() > 1 {
            hits.sort_unstable();
        }
        emit.record(buf, &abed.text, &bbed.text, ar, hits.len(), hits, |&h| brecs[h as u32 as usize], itoa);
    };
    let query = |ar: &Rec, hits: &mut Vec<u64>| {
        let Some(t) = trees.get(ar.chrom.idx()) else { return };
        let (qs, qe) = (ar.wstart(), ar.wend());
        if rule.touch {
            // records that only touch pass too, if bedtools looks in
            // their bin
            t.query(qs - 1, qe + 1, |key, bs, be| {
                if (bs == qe || be == qs) && !bin_scanned((key >> 32) as u32, qs, qe) {
                    return;
                }
                if passes(&rule, ar, &brecs[key as u32 as usize], bs, be) {
                    hits.push(key);
                }
            });
            return;
        }
        t.query(qs, qe, |key, bs, be| {
            if rule.plain || passes(&rule, ar, &brecs[key as u32 as usize], bs, be) {
                hits.push(key);
            }
        });
    };
    let ps = pieces(abed.recs.len(), PIECE);
    let progress = mmio::log::progress(mode.verb(), Some(abed.recs.len() as u64), Unit::Count("records"));
    par::ordered(
        ps.len(),
        threads,
        |p, buf| {
            let (lo, hi) = ps[p];
            progress.add((hi - lo) as u64);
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
                    print(buf, ar, &mut hits, &mut itoa);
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
                print(buf, ar, &mut hits[a..b], &mut itoa);
            }
        },
        |b| out.put(b),
    )?;
    progress.finish();
    Ok(())
}

/// What the streams read, for the run log (`--verbose`): B, then A, as the
/// whole-file path reads them.
fn log_read(streams: [&BedStream; 2]) {
    for s in streams {
        mmio::log::detail!("read {}: {} records", s.name, fmt::count(s.records()));
    }
}

/// How chunks of A are printed with their hits (owned, for the threads
/// that print them).
struct Printer {
    mode: Mode,
    sort_hits: bool,
    keep: Keep,
    null: Vec<u8>,
}

impl Printer {
    fn package(&self, pk: &mut Package, buf: &mut Vec<u8>) {
        let emit = Emit { mode: self.mode, sort_hits: self.sort_hits, null: &self.null };
        let mut itoa = itoa::Buffer::new();
        let mut k = 0;
        let Package { a, counts, hits, btext, end, .. } = pk;
        for (ar, &n) in a.recs[..*end].iter().zip(counts.iter()) {
            let n = n as usize;
            let hs: &mut [Rec] = if self.keep == Keep::Count {
                &mut []
            } else {
                k += n;
                &mut hits[k - n..k]
            };
            emit.record(buf, &a.text, btext, ar, n, hs, |h| *h, &mut itoa);
        }
    }
}

/// Chunks of A printed ahead of the writer, per thread, at most.
const PRINT_AHEAD: u64 = 2;

/// `intersect` with `--sorted`: both files read as streams and swept
/// through together ([`sweep`]), chunks of A printed as they are done.
#[allow(clippy::too_many_arguments)]
fn intersect_sorted(
    a: Option<&Path>,
    b: Option<&Path>,
    out: &mut Out,
    opts: &IntersectOpts,
    chroms: Chroms,
    in_genome: usize,
    fractions: (f32, f32),
    bopts: BedOpts,
    progress: &Progress,
) -> Result<()> {
    let threads = opts.threads.max(1);
    let chroms = Mutex::new(chroms);
    let genome = opts.genome.as_ref().map(|g| (in_genome, g.display().to_string()));
    let sopts = |header| StreamOpts { bed: bopts, genome: genome.clone(), header, ahead: threads as u64 + 1 };
    let mode = opts.mode;
    // what bedtools checks before it starts: B, then A, read up to their
    // first records
    let setup = |sa: &mut BedStream, sb: &mut BedStream| -> Result<(Rule, Vec<u8>, Arc<Printer>)> {
        sb.prime()?;
        sa.prime()?;
        let (atype, btype) = (sa.bed_type(), sb.bed_type());
        for (s, t) in [(&*sa, atype), (&*sb, btype)] {
            if opts.strand != StrandRule::Any && !t.strand_allowed() {
                bail!("{}: -s and -S need a strand column (column 6); bedtools also refuses this file", s.name);
            }
        }
        let mut null = Vec::new();
        btype.put_null(&mut null, sb.ncols());
        let head = if opts.header { sa.header().to_vec() } else { Vec::new() };
        let printer = Printer { mode, sort_hits: opts.sort_hits, keep: mode.keep(), null };
        Ok((Rule::new(opts, fractions, atype, btype), head, Arc::new(printer)))
    };
    let sweep_opts = |rule: Rule| SweepOpts {
        genome: genome.is_some(),
        run_to_query_end: mode.run_to_query_end(),
        keep: mode.keep(),
        shows_b: mode.shows_b(),
        prints: move |n| mode.prints(n),
        test: move |x: &Rec, y: &Rec| intersects(&rule, x, y),
    };
    let halt = Halt::default();
    let (sha, shb) = (Shared::new(&halt), Shared::new(&halt));

    if threads == 1 {
        // everything on this thread, as chunks are asked for
        let mut sb = BedStream::here(b, &shb, &chroms, sopts(false), 1, progress)?;
        let mut sa = BedStream::here(a, &sha, &chroms, sopts(opts.header), 1, progress)?;
        let (rule, head, printer) = setup(&mut sa, &mut sb)?;
        out.put(&head)?;
        let mut buf = Vec::new();
        let mut emit = |mut pk: Package| -> Result<()> {
            buf.clear();
            printer.package(&mut pk, &mut buf);
            out.put(&buf)?;
            sha.recycle(pk.a.text, pk.a.recs, pk.a.trans);
            Ok(())
        };
        let r = sweep(&mut sa, &mut sb, &chroms, &sweep_opts(rule), &mut emit);
        log_read([&sb, &sa]);
        return r;
    }

    // a reader thread per file, the sweep on a thread of its own, parsing
    // and printing on the pool, writing here
    let outs: Slots<Vec<u8>> = Slots::new(&halt);
    let pool = Pool::new(&halt);
    let ahead = PRINT_AHEAD * threads as u64;
    std::thread::scope(|s| {
        for _ in 0..threads {
            s.spawn(|| pool.work());
        }
        // gzip input is decoded on threads of its own: half the budget each
        let decode = (threads / 2).max(1);
        let mut run = || -> Result<()> {
            let mut sb = BedStream::spawn(s, &pool, b, &shb, &chroms, sopts(false), decode, progress)?;
            let mut sa = BedStream::spawn(s, &pool, a, &sha, &chroms, sopts(opts.header), decode, progress)?;
            let (rule, head, printer) = setup(&mut sa, &mut sb)?;
            out.put(&head)?;
            let (pool, outs, sha, chroms, halt) = (&pool, &outs, &sha, &chroms, &halt);
            let sweeper = s.spawn(move || -> Result<()> {
                let _guard = HaltOnPanic(halt);
                let mut n = 0u64;
                let mut emit = |mut pk: Package| -> Result<()> {
                    let seq = pk.seq;
                    if !outs.room(seq, ahead) {
                        return Err(Halted.into());
                    }
                    let printer = Arc::clone(&printer);
                    pool.submit(Box::new(move || {
                        let mut buf = Vec::new();
                        printer.package(&mut pk, &mut buf);
                        outs.put(seq, buf);
                        sha.recycle(pk.a.text, pk.a.recs, pk.a.trans);
                    }));
                    n = seq + 1;
                    Ok(())
                };
                let r = sweep(&mut sa, &mut sb, chroms, &sweep_opts(rule), &mut emit);
                log_read([&sb, &sa]);
                // after a failure of the sweep's own, what it handed on is
                // still written, so that the output before the error does
                // not depend on the threads (as with -j 1)
                match &r {
                    Err(e) if e.is::<Halted>() => halt.set(),
                    _ => outs.finish(n),
                }
                r
            });
            let mut wrote = Ok(());
            while let Some(buf) = outs.take() {
                if let Err(e) = out.put(&buf) {
                    wrote = Err(e);
                    halt.set();
                    break;
                }
            }
            let swept = sweeper.join().unwrap_or_else(|p| std::panic::resume_unwind(p));
            wrote?;
            swept
        };
        let r = {
            let _guard = HaltOnPanic(&halt);
            run()
        };
        if r.is_err() {
            halt.set();
        }
        pool.close();
        r
    })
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
            sorted: false,
            genome: None,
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
