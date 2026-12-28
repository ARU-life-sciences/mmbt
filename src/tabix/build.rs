//! Building an index: htslib 1.19's `tbx_index`, `hts_idx_push` and
//! `hts_idx_finish`, step by step, over the lines of a BGZF file that
//! worker threads inflate.

use super::bgzf::{self, Block};
use super::index::{Bin, BinHash, Format, Index, Ref, bin_bot, bin_first, bin_parent, reg2bin};
use super::khash::KHash;
use super::parse::{BAD_END, Conf, Intv, LOW, VCF, contig_len, parse1};
use anyhow::{Result, bail};
use std::collections::HashMap;
use std::hash::BuildHasherDefault;
use std::path::Path;

/// htslib's `HTS_MIN_MARKER_DIST`: bins spanning less than this much
/// compressed data are merged into their parent.
const MIN_MARKER_DIST: u64 = 0x10000;
/// `TBX_MAX_SHIFT`
const MAX_SHIFT: i32 = 31;
/// The most levels a CSI index of htslib's can have: it counts the bins as
/// `((1 << (3 * n_lvls + 3)) - 1) / 7` in a C `int`, which overflows at 10.
/// tabix 1.19 then writes a broken index (at 10 levels its pseudo-bin is
/// numbered 1, a real bin, and no bin gets its offset or is merged).
const MAX_LVLS: i32 = 9;

/// Which kind of file is indexed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Preset {
    /// BED (and bedGraph): 0-based, columns 1, 2 and 3
    Bed,
    /// GFF3 and GTF: 1-based, columns 1, 4 and 5
    Gff,
    /// VCF: 1-based, columns 1 and 2; a record ends at POS plus the length
    /// of REF, or at INFO/END
    Vcf,
}

impl Preset {
    /// The preset a file's name implies, if any: GFF for names ending in
    /// `.gff`, `.gff3` or `.gtf`, VCF for `.vcf`, BED for `.bed` and
    /// `.bedgraph` (each then `.gz` or `.bgz`, in any case).
    fn named(path: &Path) -> Option<Preset> {
        let n = path.to_string_lossy().to_ascii_lowercase();
        let n = n.strip_suffix(".gz").or_else(|| n.strip_suffix(".bgz")).unwrap_or(&n);
        let is = |exts: &[&str]| exts.iter().any(|e| n.ends_with(e));
        if is(&[".gff", ".gff3", ".gtf"]) {
            Some(Preset::Gff)
        } else if is(&[".vcf"]) {
            Some(Preset::Vcf)
        } else if is(&[".bed", ".bedgraph"]) {
            Some(Preset::Bed)
        } else {
            None
        }
    }

    /// The preset a file's name implies: GFF for names ending in `.gff`,
    /// `.gff3` or `.gtf`, VCF for `.vcf` (then `.gz` or `.bgz`), else BED.
    pub fn from_name(path: &Path) -> Preset {
        Preset::named(path).unwrap_or(Preset::Bed)
    }

    /// The preset of a file, picked as tabix picks it: by its name, as
    /// [`Preset::from_name`]; for a name that implies none, VCF if the data
    /// starts with `##fileformat=VCF`, else BED.
    pub fn from_file(path: &Path) -> Preset {
        Preset::named(path).unwrap_or_else(|| if starts_vcf(path) { Preset::Vcf } else { Preset::Bed })
    }

    /// How tabix reads lines of this kind.
    pub fn conf(self) -> Conf {
        match self {
            Preset::Bed => Conf::BED,
            Preset::Gff => Conf::GFF,
            Preset::Vcf => Conf::VCF,
        }
    }
}

/// Whether BGZF file `path` holds VCF: its data starts with
/// `##fileformat=VCF`, as htslib's `hts_detect_format` tells. False if it
/// cannot be read.
fn starts_vcf(path: &Path) -> bool {
    use std::io::Read;
    let Ok(f) = std::fs::File::open(path) else { return false };
    // a BGZF block is at most 64 KiB, so this holds the first two
    let mut head = Vec::new();
    if f.take(1 << 17).read_to_end(&mut head).is_err() {
        return false;
    }
    let (mut d, mut text, mut at) = (libdeflater::Decompressor::new(), Vec::new(), 0);
    // past empty blocks
    while text.len() < 16 {
        let Ok(Some(size)) = bgzf::block_size(&head, at, "") else { break };
        if at + size > head.len() || bgzf::inflate_onto(&mut d, &head, at, size, &mut text, "").is_err() {
            break;
        }
        at += size;
    }
    text.starts_with(b"##fileformat=VCF")
}

/// How to build an index.
#[derive(Clone, Debug)]
pub struct IndexOpts {
    /// which columns hold the interval
    pub conf: Conf,
    /// `.tbi` or `.csi`
    pub format: Format,
    /// for CSI: log2 of the smallest bin's size (`tabix -m`, 14 by
    /// default)
    pub min_shift: i32,
    /// treat `track` and `browser` lines before the first record as
    /// header lines, as BED files mean them (tabix indexes them as records
    /// it cannot read, so its queries that reach one fail)
    pub bed_header: bool,
    /// threads inflating the input
    pub threads: usize,
}

impl IndexOpts {
    /// A `.tbi` of the given kind of file.
    pub fn new(preset: Preset) -> IndexOpts {
        IndexOpts { conf: preset.conf(), format: Format::Tbi, min_shift: 14, bed_header: preset == Preset::Bed, threads: 1 }
    }
}

/// What was indexed.
#[derive(Clone, Debug, Default)]
pub struct Summary {
    /// lines read
    pub lines: u64,
    /// records indexed
    pub records: u64,
    /// header and comment lines
    pub comments: u64,
    /// lines that are not records (as tabix, they are passed over):
    /// the count and the first one's line number
    pub skipped: u64,
    /// the first line passed over
    pub first_skipped: Option<u64>,
    /// records with a begin of 0 or less in a 1-based column (read as 0,
    /// as tabix does)
    pub low: u64,
    /// VCF records whose INFO/END is at or before POS; as tabix does, the
    /// END was ignored, and the record ends at POS plus the length of REF
    pub bad_end: u64,
    /// the first of them
    pub first_bad_end: Option<u64>,
}

/// A bin's chunks while the index is built (its `loff` is set when its
/// sequence is finished).
type BinB = Vec<(u64, u64)>;

/// A sequence while the index is built: its bins and linear index, then,
/// once the records have moved on to the next sequence (which a sorted
/// file never comes back to), the finished [`Ref`].
#[derive(Default)]
struct RefB {
    bidx: Option<KHash<BinB>>,
    lidx: Vec<u64>,
    done: Option<Ref>,
}

/// Why a record could not be added (htslib's `hts_idx_push` errors).
#[derive(Debug)]
enum PushError {
    /// past what the index format can hold
    Range { max: i64 },
    /// the sequence came before, then others
    NotContinuous,
    /// a smaller begin after a larger one
    Unsorted { prev: i64 },
    /// the end is before the begin
    EndBeforeBegin,
}

/// `hts_idx_t` while it is built.
struct Builder {
    fmt: Format,
    min_shift: i32,
    n_lvls: i32,
    n_bins: u32,
    refs: Vec<RefB>,
    last_bin: u32,
    save_bin: u32,
    last_coor: i64,
    last_tid: i32,
    save_tid: i32,
    last_off: u64,
    save_off: u64,
    off_beg: u64,
    n_mapped: u64,
    n_unmapped: u64,
}

fn insert_to_b(b: &mut KHash<BinB>, bin: u32, beg: u64, end: u64) {
    let (x, absent) = b.put(bin);
    let v = b.val_mut(x);
    if absent {
        *v = Vec::with_capacity(1);
    }
    v.push((beg, end));
}

fn insert_to_l(l: &mut Vec<u64>, beg: i64, end: i64, offset: u64, min_shift: i32) {
    let (b, e) = (beg >> min_shift, (end - 1) >> min_shift);
    if (l.len() as i64) < e + 1 {
        l.resize((e + 1) as usize, u64::MAX);
    }
    for i in b..=e {
        if l[i as usize] == u64::MAX {
            l[i as usize] = offset;
        }
    }
}

impl Builder {
    /// `hts_idx_init(0, fmt, offset0, min_shift, n_lvls)`
    fn new(fmt: Format, offset0: u64, min_shift: i32, n_lvls: i32) -> Builder {
        Builder {
            fmt,
            min_shift,
            n_lvls,
            n_bins: (((1u64 << (3 * n_lvls + 3)) - 1) / 7) as u32,
            refs: Vec::new(),
            last_bin: u32::MAX,
            save_bin: u32::MAX,
            last_coor: 0xffff_ffff,
            last_tid: -1,
            save_tid: -1,
            last_off: offset0,
            save_off: offset0,
            off_beg: offset0,
            n_mapped: 0,
            n_unmapped: 0,
        }
    }

    fn meta_bin(&self) -> u32 {
        self.n_bins + 1
    }

    /// `hts_idx_push(idx, tid, beg, end, offset, 1)`: one record, ending at
    /// virtual offset `offset`.
    fn push(&mut self, tid: i32, beg: i64, end: i64, offset: u64) -> Result<(), PushError> {
        let maxpos = 1i64 << (self.min_shift + self.n_lvls * 3);
        if beg > maxpos || end > maxpos {
            return Err(PushError::Range { max: maxpos });
        }
        let t = tid as usize;
        if self.refs.len() <= t {
            self.refs.resize_with(t + 1, RefB::default);
        }
        if self.last_tid != tid {
            if self.refs[t].bidx.is_some() || self.refs[t].done.is_some() {
                return Err(PushError::NotContinuous);
            }
            self.last_tid = tid;
            self.last_bin = u32::MAX;
        } else if self.last_coor > beg {
            return Err(PushError::Unsorted { prev: self.last_coor });
        }
        if end < beg {
            return Err(PushError::EndBeforeBegin);
        }
        let (beg, end) = (beg.max(0), if end <= 0 { 1 } else { end });
        let min_shift = self.min_shift;
        let r = &mut self.refs[t];
        r.bidx.get_or_insert_with(KHash::new);
        insert_to_l(&mut r.lidx, beg, end, self.last_off, min_shift);
        let bin = reg2bin(beg, end, self.min_shift, self.n_lvls);
        if self.last_bin as i32 != bin {
            let meta = self.meta_bin();
            if self.save_bin != u32::MAX {
                let b = self.refs[self.save_tid as usize].bidx.as_mut().unwrap();
                insert_to_b(b, self.save_bin, self.save_off, self.last_off);
            }
            if self.last_bin == u32::MAX && self.save_bin != u32::MAX {
                // a new sequence: close the last one's pseudo-bin
                let b = self.refs[self.save_tid as usize].bidx.as_mut().unwrap();
                insert_to_b(b, meta, self.off_beg, self.last_off);
                insert_to_b(b, meta, self.n_mapped, self.n_unmapped);
                self.n_mapped = 0;
                self.n_unmapped = 0;
                self.off_beg = self.last_off;
                // nothing more goes into the last sequence
                self.close(self.save_tid as usize);
            }
            self.save_off = self.last_off;
            self.save_bin = bin as u32;
            self.last_bin = bin as u32;
            self.save_tid = tid;
        }
        self.n_mapped += 1;
        self.last_off = offset;
        self.last_coor = beg;
        Ok(())
    }

    /// `hts_idx_finish(idx, final_offset)`, then the index with its bins
    /// in htslib's hash order.
    fn finish(mut self, final_offset: u64, conf: Conf, names: Vec<Vec<u8>>) -> Index {
        if self.save_tid >= 0 {
            let meta = self.meta_bin();
            let b = self.refs[self.save_tid as usize].bidx.as_mut().unwrap();
            insert_to_b(b, self.save_bin, self.save_off, final_offset);
            insert_to_b(b, meta, self.off_beg, final_offset);
            insert_to_b(b, meta, self.n_mapped, self.n_unmapped);
        }
        for t in 0..self.refs.len() {
            if self.refs[t].done.is_none() {
                self.close(t);
            }
        }
        let refs = self.refs.iter_mut().map(|r| r.done.take().unwrap()).collect();
        Index::new(self.fmt, self.min_shift, self.n_lvls, conf, names, refs, 0)
    }

    /// What `hts_idx_finish` does to one sequence: `update_loff` (fill the
    /// linear index's unset windows from the right, set each bin's `loff`
    /// from its first window; CSI keeps no linear index), then
    /// `compress_binning`. Done when the records move on to the next
    /// sequence, so only one sequence's hash table is held at a time (htslib
    /// keeps them all until the end).
    fn close(&mut self, t: usize) {
        let (n_bins, n_lvls, csi) = (self.n_bins, self.n_lvls, self.fmt == Format::Csi);
        let r = &mut self.refs[t];
        let mut l = std::mem::take(&mut r.lidx);
        for i in (0..l.len().saturating_sub(1)).rev() {
            if l[i] == u64::MAX {
                l[i] = l[i + 1];
            }
        }
        // the bins in the order of htslib's hash table, which merging
        // does not change (it only deletes)
        let mut bins = Vec::new();
        if let Some(mut h) = r.bidx.take() {
            bins.reserve_exact(h.len() as usize);
            for x in 0..h.end() {
                if h.exist(x) {
                    let bin = h.key(x);
                    let loff = if bin < n_bins {
                        let bot = bin_bot(bin as i32, n_lvls);
                        if (bot as i64) < l.len() as i64 { l[bot as usize] } else { 0 }
                    } else {
                        0
                    };
                    bins.push(Bin { bin, loff, chunks: std::mem::take(h.val_mut(x)) });
                }
            }
        }
        compress_binning(&mut bins, n_bins, n_lvls);
        bins.shrink_to_fit();
        if csi {
            l = Vec::new();
        }
        l.shrink_to_fit();
        r.done = Some(Ref::new(bins, l));
    }
}

/// `compress_binning`: merge each bin spanning less than 64 kb of
/// compressed data into its parent, then join chunks that start in the
/// block where the previous one ends. `bins` are in the order of htslib's
/// hash table, which decides the order bins are visited in (and so which
/// lists end sorted). htslib looks parents up in the table, whose deleted
/// slots make lookups walk far once most bins are merged (dense intervals,
/// CSI): here a map finds them, the result being the same.
fn compress_binning(bins: &mut Vec<Bin>, n_bins: u32, n_lvls: i32) {
    let at: HashMap<u32, u32, BuildHasherDefault<BinHash>> = bins.iter().enumerate().map(|(i, b)| (b.bin, i as u32)).collect();
    let mut alive = vec![true; bins.len()];
    for l in (1..=n_lvls).rev() {
        let start = bin_first(l) as u32;
        for k in 0..bins.len() {
            let key = bins[k].bin;
            if !alive[k] || key >= n_bins || key < start {
                continue;
            }
            let p = &mut bins[k].chunks;
            if l < n_lvls && p.len() > 1 {
                p.sort_unstable_by_key(|c| c.0);
            }
            if (p[p.len() - 1].1 >> 16).wrapping_sub(p[0].0 >> 16) < MIN_MARKER_DIST {
                // kh_get: a deleted parent is not found
                let Some(&kp) = at.get(&(bin_parent(key as i32) as u32)) else { continue };
                if !alive[kp as usize] {
                    continue;
                }
                let moved = std::mem::take(&mut bins[k].chunks);
                bins[kp as usize].chunks.extend(moved);
                alive[k] = false;
            }
        }
    }
    if let Some(&k) = at.get(&0)
        && alive[k as usize]
    {
        bins[k as usize].chunks.sort_unstable_by_key(|c| c.0);
    }
    for (k, b) in bins.iter_mut().enumerate() {
        if !alive[k] || b.bin >= n_bins {
            continue;
        }
        let p = &mut b.chunks;
        let mut m = 0;
        for l in 1..p.len() {
            if p[m].1 >> 16 >= p[l].0 >> 16 {
                if p[m].1 < p[l].1 {
                    p[m].1 = p[l].1;
                }
            } else {
                m += 1;
                p[m] = p[l];
            }
        }
        p.truncate(m + 1);
    }
    let mut k = 0;
    bins.retain(|_| {
        k += 1;
        alive[k - 1]
    });
}

/// `adjust_n_lvls`: enough levels for sequences of `max_len`, stopping at
/// one more than [`MAX_LVLS`] (which the caller refuses). A length so near
/// 2^63 that adding 256 overflows reads as negative, as it does in C.
fn adjust_n_lvls(min_shift: i32, mut n_lvls: i32, max_len: i64) -> i32 {
    let mut s = 1i64 << (min_shift + n_lvls * 3);
    let max_len = max_len.wrapping_add(256);
    while max_len > s && n_lvls <= MAX_LVLS {
        n_lvls += 1;
        s <<= 3;
    }
    n_lvls
}

/// Reads lines as `tbx_index` does and feeds the builder.
struct Indexer<'a> {
    opts: &'a IndexOpts,
    what: &'a str,
    blocks: &'a [Block],
    /// block cursor for [`bgzf::tell_after`]
    k: usize,
    /// uncompressed bytes before the current buffer
    base: u64,
    /// a line begun in an earlier buffer
    carry: Vec<u8>,
    lineno: u64,
    /// the offset after the last header line (`last_off`)
    head_off: u64,
    tell: u64,
    b: Option<Builder>,
    names: Vec<Vec<u8>>,
    ids: HashMap<Vec<u8>, i32>,
    last: (Vec<u8>, i32),
    /// for a VCF's CSI: the longest `##contig` length in the header
    max_ref_len: i64,
    sum: Summary,
}

impl Indexer<'_> {
    /// How to sort the file, for an error.
    fn sort_hint(&self) -> String {
        if self.opts.conf.is_vcf() {
            "sort it by chromosome, then POS, as `bcftools sort` does".to_string()
        } else {
            format!("sort with `mmbt sort {} --output OUT.bed.gz`", self.what)
        }
    }

    /// One line, ending (its newline included) at uncompressed offset
    /// `end`; `pre` is what [`parse1`] gave for it, if it was parsed
    /// already (on a worker thread).
    fn line(&mut self, line: &[u8], end: u64, pre: Option<(Option<Intv>, u8)>) -> Result<()> {
        let tell = bgzf::tell_after(self.blocks, &mut self.k, end);
        self.tell = tell;
        self.lineno += 1;
        self.sum.lines += 1;
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        let c = &self.opts.conf;
        let first = line.first().copied().unwrap_or(0) as i8 as i32;
        if self.lineno <= c.skip as u64
            || first == c.meta
            || (self.b.is_none() && self.opts.bed_header && (line.starts_with(b"track") || line.starts_with(b"browser")))
        {
            // htslib sizes a VCF's CSI index by the header's contig lengths
            if self.b.is_none()
                && first == c.meta
                && c.preset == VCF
                && self.opts.format == Format::Csi
                && let Some(len) = contig_len(line)
            {
                self.max_ref_len = self.max_ref_len.max(len);
            }
            self.head_off = tell;
            self.sum.comments += 1;
            return Ok(());
        }
        if self.b.is_none() {
            let mut n_lvls = 5;
            let mut min_shift = 14;
            if self.opts.format == Format::Csi {
                min_shift = self.opts.min_shift;
                // the longest ##contig length in a VCF header; with none
                // (as in BED and GFF), htslib assumes up to 100 Gb
                let max_len = if self.max_ref_len > 0 { self.max_ref_len } else { 100 << 30 };
                n_lvls = adjust_n_lvls(min_shift, (MAX_SHIFT - min_shift + 2) / 3, max_len);
                if n_lvls > MAX_LVLS {
                    bail!(
                        "{}: the header's ##contig length {} needs a CSI index of more than {MAX_LVLS} levels, which htslib cannot count (tabix writes a broken one): correct the header, or use a larger --min-shift",
                        self.what,
                        self.max_ref_len
                    );
                }
            }
            self.b = Some(Builder::new(self.opts.format, self.head_off, min_shift, n_lvls));
        }
        let (iv, warn) = match pre {
            Some(p) => p,
            None => {
                let mut warn = 0;
                (parse1(c, line, &mut warn), warn)
            }
        };
        let Some(iv) = iv else {
            self.sum.skipped += 1;
            self.sum.first_skipped.get_or_insert(self.lineno);
            return Ok(());
        };
        if warn & LOW != 0 {
            self.sum.low += 1;
        }
        if warn & BAD_END != 0 {
            self.sum.bad_end += 1;
            self.sum.first_bad_end.get_or_insert(self.lineno);
        }
        let name = &line[iv.name.0..iv.name.1];
        let tid = if name == self.last.0.as_slice() {
            self.last.1
        } else {
            let tid = match self.ids.get(name) {
                Some(&t) => t,
                None => {
                    let t = self.names.len() as i32;
                    self.names.push(name.to_vec());
                    self.ids.insert(name.to_vec(), t);
                    t
                }
            };
            self.last = (name.to_vec(), tid);
            tid
        };
        let b = self.b.as_mut().unwrap();
        if let Err(e) = b.push(tid, iv.beg, iv.end, tell) {
            let at = format!("{}:{}", self.what, self.lineno);
            let n = String::from_utf8_lossy(name);
            match e {
                PushError::Range { max } => {
                    let hint = if self.opts.format == Format::Tbi {
                        "a .tbi holds positions up to 2^29 (536,870,912); use --csi".to_string()
                    } else if self.max_ref_len > 0 {
                        format!(
                            "this CSI index holds positions up to {max}, as tabix sizes it for the longest ##contig length in the header ({}): correct the header, or use a larger --min-shift",
                            self.max_ref_len
                        )
                    } else {
                        format!("this CSI index holds positions up to {max}; use a larger --min-shift")
                    };
                    bail!("{at}: {n}:{}-{} is past what this index can hold: {hint}", iv.beg, iv.end)
                }
                PushError::NotContinuous => bail!(
                    "{at}: {n} comes back after other sequences: an index needs each sequence's records together, sorted by begin ({})",
                    self.sort_hint()
                ),
                PushError::Unsorted { prev } => {
                    bail!("{at}: not sorted: {n}:{} comes after {n}:{prev} ({})", iv.beg, self.sort_hint())
                }
                PushError::EndBeforeBegin => {
                    bail!("{at}: the end ({}) is before the begin ({}), which an index cannot hold", iv.end, iv.beg)
                }
            }
        }
        self.sum.records += 1;
        Ok(())
    }

    /// The lines of the next job: its uncompressed data, and the lines a
    /// worker parsed ([`parse_lines`]).
    fn feed(&mut self, buf: &[u8]) -> Result<()> {
        let n = buf.len();
        let tail = |i: usize| u64::from_le_bytes(buf[n - 8 * i..n - 8 * (i - 1)].try_into().unwrap());
        let (len, first_nl, n_lines) = (tail(3) as usize, tail(2), tail(1) as usize);
        let data = &buf[..len];
        if first_nl == u64::MAX {
            // no newline: all of it continues the line before
            self.carry.extend_from_slice(data);
            self.base += len as u64;
            return Ok(());
        }
        // the line the job starts with may have begun in the jobs before
        let j = first_nl as usize;
        let mut line = std::mem::take(&mut self.carry);
        line.extend_from_slice(&data[..j]);
        self.line(&line, self.base + j as u64 + 1, None)?;
        line.clear();
        self.carry = line;
        let mut s = j + 1;
        for e in buf[len..len + n_lines * LINE].as_chunks::<LINE>().0 {
            let nl = u32::from_le_bytes(e[0..4].try_into().unwrap()) as usize;
            let iv = (e[12] & 1 != 0).then(|| Intv {
                name: (u32::from_le_bytes(e[4..8].try_into().unwrap()) as usize, u32::from_le_bytes(e[8..12].try_into().unwrap()) as usize),
                beg: i64::from_le_bytes(e[16..24].try_into().unwrap()),
                end: i64::from_le_bytes(e[24..32].try_into().unwrap()),
            });
            self.line(&data[s..nl], self.base + nl as u64 + 1, Some((iv, e[12] >> 1)))?;
            s = nl + 1;
        }
        self.carry.extend_from_slice(&data[s..]);
        self.base += len as u64;
        Ok(())
    }
}

/// Bytes per line in a worker's table of parsed lines: the offset of its
/// newline, its name's span, flags (parsed; begin below 1), begin, end.
const LINE: usize = 32;

/// After a job's uncompressed `data` (`buf[..len]`), appends what
/// [`parse1`] makes of each line after its first newline, up to its last
/// (the lines before and after may span jobs, so the indexer reads them),
/// then the data's length, the offset of its first newline (`u64::MAX` if
/// none) and the number of lines parsed.
fn parse_lines(conf: &Conf, buf: &mut Vec<u8>, len: usize) {
    let first_nl = memchr::memchr(b'\n', &buf[..len]);
    let mut n = 0usize;
    if let Some(j) = first_nl {
        // the table's size, so the buffer grows once and only as needed
        let lines = memchr::memchr_iter(b'\n', &buf[j + 1..len]).count();
        buf.reserve_exact(lines * LINE + 24);
        buf.resize(len + lines * LINE, 0);
        let (text, table) = buf.split_at_mut(len);
        let mut s = j + 1;
        for e in table.as_chunks_mut::<LINE>().0 {
            let nl = s + memchr::memchr(b'\n', &text[s..]).expect("counted");
            let line = &text[s..nl];
            let line = line.strip_suffix(b"\r").unwrap_or(line);
            let mut warn = 0;
            e[0..4].copy_from_slice(&(nl as u32).to_le_bytes());
            if let Some(iv) = parse1(conf, line, &mut warn) {
                e[4..8].copy_from_slice(&(iv.name.0 as u32).to_le_bytes());
                e[8..12].copy_from_slice(&(iv.name.1 as u32).to_le_bytes());
                e[12] = 1 | warn << 1;
                e[16..24].copy_from_slice(&iv.beg.to_le_bytes());
                e[24..32].copy_from_slice(&iv.end.to_le_bytes());
            }
            s = nl + 1;
        }
        n = lines;
    }
    let n = n as u64;
    buf.extend_from_slice(&(len as u64).to_le_bytes());
    buf.extend_from_slice(&first_nl.map_or(u64::MAX, |j| j as u64).to_le_bytes());
    buf.extend_from_slice(&n.to_le_bytes());
}

/// Builds the index of BGZF file `path`, as `tabix -p bed` (or `-p gff`,
/// `-p vcf`, `-C`, `-m`) does: the same records, offsets and bins, so the
/// file [`Index::write`] makes holds, once decompressed, the bytes of tabix's.
/// Like tabix, lines that are not records are passed over (they are
/// counted in the [`Summary`]); the file must be sorted by sequence, then
/// begin.
///
/// One difference, with [`IndexOpts::bed_header`]: `track` and `browser`
/// lines before the first record are header lines. tabix takes them for
/// records it cannot read, and then fails on any query that reaches them.
pub fn build(path: impl AsRef<Path>, opts: &IndexOpts, progress: &mmio::log::Progress) -> Result<(Index, Summary)> {
    let path = path.as_ref();
    let what = path.display().to_string();
    if !matches!(opts.conf.preset, 0 | super::parse::UCSC | VCF) {
        bail!("only BED-like, GFF-like and VCF files can be indexed (preset {:#x})", opts.conf.preset);
    }
    if opts.format == Format::Csi && !(10..=30).contains(&opts.min_shift) {
        bail!("--min-shift {} is out of range: use 10 to 30 (tabix's default is 14)", opts.min_shift);
    }
    let file = std::fs::File::open(path).map_err(|e| anyhow::anyhow!("cannot open {what}: {e}"))?;
    // SAFETY: read-only; a file changed while it is read gives wrong
    // bytes, not unsafety in practice (as for every mmap reader)
    let data = unsafe { memmap2::Mmap::map(&file) }.map_err(|e| anyhow::anyhow!("cannot read {what}: {e}"))?;
    // the pages read are given back as indexing goes (bgzf::release), so
    // the memory counted stays small for files of any size
    let mut scanned = 0;
    let blocks = bgzf::blocks(&data, &what, |to| {
        bgzf::release(&data, scanned, to);
        scanned = to;
    })?;
    bgzf::release(&data, scanned, data.len());
    // jobs of about 2 MB of uncompressed data
    let per = 32;
    let n = blocks.len().div_ceil(per);
    let errors: std::sync::Mutex<Vec<(usize, anyhow::Error)>> = std::sync::Mutex::new(Vec::new());
    let mut ix = Indexer {
        opts,
        what: &what,
        blocks: &blocks,
        k: 0,
        base: 0,
        carry: Vec::new(),
        lineno: 0,
        head_off: 0,
        tell: 0,
        b: None,
        names: Vec::new(),
        ids: HashMap::new(),
        last: (Vec::new(), -1),
        max_ref_len: 0,
        sum: Summary::default(),
    };
    let mut done = 0usize;
    crate::par::ordered(
        n,
        opts.threads,
        |i, buf| {
            let mut d = libdeflater::Decompressor::new();
            let job = &blocks[i * per..((i + 1) * per).min(blocks.len())];
            // the buffer is reused: grow it only to what this job needs
            let text: usize = job.iter().map(|b| bgzf::block_isize(&data, b.coff as usize, b.csize as usize)).sum();
            buf.reserve_exact(text);
            for b in job {
                if let Err(e) = bgzf::inflate_onto(&mut d, &data, b.coff as usize, b.csize as usize, buf, &what) {
                    errors.lock().unwrap().push((i, e));
                    return;
                }
            }
            let len = buf.len();
            parse_lines(&opts.conf, buf, len);
        },
        |buf| -> Result<()> {
            {
                let mut errs = errors.lock().unwrap();
                if let Some(p) = errs.iter().position(|(i, _)| *i == done) {
                    return Err(errs.swap_remove(p).1);
                }
            }
            ix.feed(buf)?;
            let job = &blocks[done * per..((done + 1) * per).min(blocks.len())];
            progress.add(job.iter().map(|b| b.csize as u64).sum());
            if let (Some(a), Some(z)) = (job.first(), job.last()) {
                bgzf::release(&data, a.coff as usize, (z.coff + z.csize as u64) as usize);
            }
            done += 1;
            Ok(())
        },
    )?;
    if !ix.carry.is_empty() {
        let line = std::mem::take(&mut ix.carry);
        let end = ix.base;
        ix.line(&line, end, None)?;
    }
    let final_offset = ix.tell;
    let b = match ix.b.take() {
        Some(b) => b,
        None => {
            // no records: htslib's empty index (a CSI keeps its first depth)
            let (min_shift, n_lvls) =
                if opts.format == Format::Csi { (opts.min_shift, (MAX_SHIFT - opts.min_shift + 2) / 3) } else { (14, 5) };
            Builder::new(opts.format, ix.head_off, min_shift, n_lvls)
        }
    };
    let index = b.finish(final_offset, opts.conf, std::mem::take(&mut ix.names));
    Ok((index, ix.sum))
}
