//! An index in memory, and its files: tabix's `.tbi` and the CSI format
//! (`.csi`), as htslib 1.19 reads and writes them (`hts.c`, `tbx.c`).

use super::Conf;
use super::bgzf;
use anyhow::{Context, Result, bail};
use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};
use std::sync::{Arc, OnceLock};

/// A hash for bin numbers: a multiply, which spreads small integers over
/// the table (SipHash took a sixth of the time to load an index).
#[derive(Default)]
pub(crate) struct BinHash(u64);

impl Hasher for BinHash {
    #[inline]
    fn write(&mut self, _: &[u8]) {
        unreachable!("bins are hashed as u32")
    }
    #[inline]
    fn write_u32(&mut self, n: u32) {
        self.0 = (n as u64 ^ 0x5bd1_e995).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    }
    #[inline]
    fn finish(&self) -> u64 {
        self.0
    }
}
use std::path::{Path, PathBuf};

/// The two index formats.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    /// tabix's `.tbi`: bins of 16 kb up to 512 Mb (2^29), and a linear
    /// index of 16 kb windows
    Tbi,
    /// CSI (`.csi`): any smallest bin size and depth, so any length
    Csi,
}

impl Format {
    /// The file name ending: `.tbi` or `.csi`.
    pub fn ext(self) -> &'static str {
        match self {
            Format::Tbi => ".tbi",
            Format::Csi => ".csi",
        }
    }
}

/// One bin of one sequence: its number, the first offset its leftmost
/// window needs (`loff`: in a CSI file; set from the linear index for a
/// `.tbi`), and its chunks, pairs of BGZF virtual offsets.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Bin {
    /// the bin number (the pseudo-bin holding the sequence's span and
    /// record count is the number past the last real bin)
    pub bin: u32,
    /// `loff`
    pub loff: u64,
    /// `[start, end)` virtual offsets
    pub chunks: Vec<(u64, u64)>,
}

type BinMap = HashMap<u32, u32, BuildHasherDefault<BinHash>>;

/// One sequence's bins and linear index.
#[derive(Clone, Debug, Default)]
struct RefData {
    bins: Vec<Bin>,
    linear: Vec<u64>,
    /// bin number to its place in `bins`, made when first needed (writing
    /// an index needs none)
    by_bin: OnceLock<BinMap>,
}

/// A sequence's part of an index file, checked but not yet read into bins.
#[derive(Clone)]
struct Raw {
    /// the whole index, uncompressed
    buf: Arc<Vec<u8>>,
    /// this sequence's part: from its bin count to the end of its linear
    /// index
    at: usize,
    format: Format,
    n_bins: u32,
    depth: i32,
    /// the pseudo-bin, for queries of every record
    meta: Option<Bin>,
}

/// One sequence's part of an index. Read from a file, its bins are built
/// when first asked for, so a query of one sequence does not build every
/// sequence's (that took most of the time of a query of one region).
#[derive(Clone, Default)]
pub struct Ref {
    data: OnceLock<RefData>,
    raw: Option<Raw>,
}

impl Ref {
    /// A sequence's bins (in file order) and linear index.
    pub fn new(bins: Vec<Bin>, linear: Vec<u64>) -> Ref {
        Ref { data: OnceLock::from(RefData { bins, linear, by_bin: OnceLock::new() }), raw: None }
    }

    #[inline]
    fn data(&self) -> &RefData {
        self.data.get_or_init(|| match &self.raw {
            Some(r) => r.parse(),
            None => RefData::default(),
        })
    }

    /// The bins, in the order of the file.
    pub fn bins(&self) -> &[Bin] {
        &self.data().bins
    }

    /// The linear index of a `.tbi` (the first offset needed per 16 kb
    /// window); empty for CSI.
    pub fn linear(&self) -> &[u64] {
        &self.data().linear
    }

    /// The bin numbered `bin`.
    #[inline]
    pub fn bin(&self, bin: u32) -> Option<&Bin> {
        let d = self.data();
        let by_bin = d.by_bin.get_or_init(|| d.bins.iter().enumerate().map(|(i, b)| (b.bin, i as u32)).collect());
        by_bin.get(&bin).map(|&i| &d.bins[i as usize])
    }

    /// The pseudo-bin (number `meta_bin`), without building the others.
    pub fn meta(&self, meta_bin: u32) -> Option<&Bin> {
        match &self.raw {
            Some(r) if self.data.get().is_none() => r.meta.as_ref(),
            _ => self.bin(meta_bin),
        }
    }
}

impl std::fmt::Debug for Ref {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Ref").field("bins", &self.bins()).field("linear", &self.linear()).finish()
    }
}

impl PartialEq for Ref {
    fn eq(&self, other: &Ref) -> bool {
        self.bins() == other.bins() && self.linear() == other.linear()
    }
}

impl Eq for Ref {}

impl Raw {
    /// Checks one sequence's part of the index at `b` (its bin count) and
    /// moves `b` past it. `seen` is for finding a bin listed twice.
    fn check(b: &mut Bytes, format: Format, meta_bin: u32, seen: &mut HashSet<u32, BuildHasherDefault<BinHash>>) -> Result<Option<Bin>> {
        let n_bin = b.count("bins")?;
        seen.clear();
        let mut meta = None;
        for _ in 0..n_bin {
            let bin = b.u32()?;
            if !seen.insert(bin) {
                bail!("{}: bin {bin} is listed twice (corrupt index)", b.what);
            }
            let loff = if format == Format::Csi { b.u64()? } else { 0 };
            let n = b.count("chunks")?;
            let raw = b.take(n.checked_mul(16).context("corrupt index")?)?;
            if bin == meta_bin {
                meta = Some(Bin { bin, loff, chunks: chunks(raw) });
            }
        }
        if format == Format::Tbi {
            let n = b.count("linear index entries")?;
            b.take(n.checked_mul(8).context("corrupt index")?)?;
        }
        Ok(meta)
    }

    /// The bins and linear index, as htslib's `idx_read_core` reads them.
    fn parse(&self) -> RefData {
        let mut b = Bytes { b: &self.buf, at: self.at, what: "" };
        // checked when the index was read
        let n_bin = b.count("bins").unwrap();
        let mut bins = Vec::with_capacity(n_bin);
        for _ in 0..n_bin {
            let bin = b.u32().unwrap();
            let loff = if self.format == Format::Csi { b.u64().unwrap() } else { 0 };
            let n = b.count("chunks").unwrap();
            bins.push(Bin { bin, loff, chunks: chunks(b.take(n * 16).unwrap()) });
        }
        let mut linear = Vec::new();
        if self.format == Format::Tbi {
            let n = b.count("linear index entries").unwrap();
            linear = b.take(n * 8).unwrap().as_chunks::<8>().0.iter().map(|c| u64::from_le_bytes(*c)).collect();
            // htslib's idx_read_core: fill zeros after the first entry
            // that is not zero (older tabix left some), then update_loff:
            // fill unset entries from the right, and each bin's loff from
            // its first window
            let k = linear.iter().position(|&o| o != 0).unwrap_or(linear.len());
            for j in (k + 1..linear.len()).rev() {
                if linear[j - 1] == 0 {
                    linear[j - 1] = linear[j];
                }
            }
            for l in (0..linear.len().saturating_sub(1)).rev() {
                if linear[l] == u64::MAX {
                    linear[l] = linear[l + 1];
                }
            }
            for bin in &mut bins {
                bin.loff = if bin.bin < self.n_bins {
                    let bot = bin_bot(bin.bin as i32, self.depth);
                    if (bot as i64) < linear.len() as i64 { linear[bot as usize] } else { 0 }
                } else {
                    0
                };
            }
        }
        RefData { bins, linear, by_bin: OnceLock::new() }
    }
}

/// Chunks as the file holds them: pairs of little-endian u64.
fn chunks(raw: &[u8]) -> Vec<(u64, u64)> {
    raw.as_chunks::<16>()
        .0
        .iter()
        .map(|c| (u64::from_le_bytes(c[..8].try_into().unwrap()), u64::from_le_bytes(c[8..].try_into().unwrap())))
        .collect()
}

/// A tabix or CSI index: how its file's lines are read, the sequences in
/// it, and each sequence's bins.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Index {
    /// `.tbi` or `.csi`
    pub format: Format,
    /// log2 of the smallest bin's size (14 for a `.tbi`)
    pub min_shift: i32,
    /// levels of bins below the top one (5 for a `.tbi`)
    pub depth: i32,
    /// which columns hold the interval
    pub conf: Conf,
    /// sequence names, by id
    pub names: Vec<Vec<u8>>,
    /// per sequence id
    pub refs: Vec<Ref>,
    /// records with no position (none in BED, GFF or VCF)
    pub n_no_coor: u64,
    ids: HashMap<Vec<u8>, i32>,
}

/// `hts_bin_first(l)`: the first bin number of level `l`.
#[inline]
pub(crate) fn bin_first(l: i32) -> i32 {
    ((1i32 << ((l << 1) + l)) - 1) / 7
}

/// `hts_bin_parent(b)`.
#[inline]
pub(crate) fn bin_parent(b: i32) -> i32 {
    (b - 1) >> 3
}

/// `hts_bin_level(bin)`.
pub(crate) fn bin_level(bin: i32) -> i32 {
    let (mut l, mut b) = (0, bin);
    while b != 0 {
        l += 1;
        b = bin_parent(b);
    }
    l
}

/// `hts_bin_bot(bin, n_lvls)`: the first bottom-level window of `bin`.
pub(crate) fn bin_bot(bin: i32, n_lvls: i32) -> i32 {
    let l = bin_level(bin);
    (bin - bin_first(l)) << ((n_lvls - l) * 3)
}

/// `hts_reg2bin`: the smallest bin holding `[beg, end)`.
pub(crate) fn reg2bin(beg: i64, end: i64, min_shift: i32, n_lvls: i32) -> i32 {
    let end = end - 1;
    let (mut l, mut s) = (n_lvls, min_shift);
    let mut t = bin_first(n_lvls);
    while l > 0 {
        if beg >> s == end >> s {
            return t + (beg >> s) as i32;
        }
        l -= 1;
        s += 3;
        t -= 1 << ((l << 1) + l);
    }
    0
}

/// Reads little-endian numbers from an index's bytes.
struct Bytes<'a> {
    b: &'a [u8],
    at: usize,
    what: &'a str,
}

impl<'a> Bytes<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        if self.b.len() - self.at < n {
            bail!("{}: the index ends early (truncated or not an index)", self.what);
        }
        let s = &self.b[self.at..self.at + n];
        self.at += n;
        Ok(s)
    }
    fn i32(&mut self) -> Result<i32> {
        Ok(i32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn u32(&mut self) -> Result<u32> {
        Ok(u32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn u64(&mut self) -> Result<u64> {
        Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
    fn count(&mut self, what: &str) -> Result<usize> {
        let n = self.i32()?;
        if n < 0 {
            bail!("{}: a negative number of {what} (corrupt index)", self.what);
        }
        Ok(n as usize)
    }
}

/// A `.tbi` or `.csi`'s whole contents, uncompressed.
fn inflate_file(path: &Path) -> Result<Vec<u8>> {
    let raw = std::fs::read(path).with_context(|| format!("cannot read {}", path.display()))?;
    let what = path.display().to_string();
    let mut d = libdeflater::Decompressor::new();
    let (mut out, mut block) = (Vec::new(), Vec::new());
    let mut at = 0;
    while let Some(size) = bgzf::block_size(&raw, at, &what)? {
        bgzf::inflate(&mut d, &raw, at, size, &mut block, &what)?;
        out.extend_from_slice(&block);
        at += size;
    }
    Ok(out)
}

impl Index {
    /// An index from its parts; `names` gives each sequence id's name.
    pub fn new(format: Format, min_shift: i32, depth: i32, conf: Conf, names: Vec<Vec<u8>>, refs: Vec<Ref>, n_no_coor: u64) -> Index {
        let mut ids = HashMap::with_capacity(names.len());
        for (i, n) in names.iter().enumerate() {
            // a name listed twice keeps its first id, as htslib's does
            ids.entry(n.clone()).or_insert(i as i32);
        }
        Index { format, min_shift, depth, conf, names, refs, n_no_coor, ids }
    }

    /// The number of real bins (the pseudo-bin is the next number).
    pub fn n_bins(&self) -> u32 {
        (((1u64 << (3 * self.depth + 3)) - 1) / 7) as u32
    }

    /// The pseudo-bin's number (`META_BIN`).
    pub fn meta_bin(&self) -> u32 {
        self.n_bins() + 1
    }

    /// The id of sequence `name`.
    pub fn id(&self, name: &[u8]) -> Option<i32> {
        self.ids.get(name).copied()
    }

    /// The index file next to `data`, as htslib looks for one: `DATA.csi`,
    /// else `DATA.tbi`.
    pub fn locate(data: &Path) -> Option<PathBuf> {
        [".csi", ".tbi"].iter().map(|e| PathBuf::from(format!("{}{e}", data.display()))).find(|p| p.is_file())
    }

    /// Reads a `.tbi` or `.csi` file written by mmbt, tabix, bcftools or
    /// anything else using htslib (a CSI index must carry tabix's column
    /// information, as tabix's do).
    pub fn read(path: impl AsRef<Path>) -> Result<Index> {
        let path = path.as_ref();
        let raw = inflate_file(path)?;
        let what = path.display().to_string();
        let mut b = Bytes { b: &raw, at: 0, what: &what };
        let magic = b.take(4).map_err(|_| anyhow::anyhow!("{what} is not a tabix or CSI index"))?;
        let (format, min_shift, depth, n_ref, meta): (Format, i32, i32, usize, &[u8]) = match magic {
            b"TBI\x01" => {
                let n_ref = b.count("sequences")?;
                let fixed = b.take(28)?;
                let l_nm = u32::from_le_bytes(fixed[24..28].try_into().unwrap()) as usize;
                let names = b.take(l_nm)?;
                (Format::Tbi, 14, 5, n_ref, &raw[b.at - 28 - names.len()..b.at])
            }
            b"CSI\x01" => {
                let (min_shift, depth) = (b.i32()?, b.i32()?);
                if !(1..=30).contains(&min_shift) || !(1..=9).contains(&depth) {
                    bail!("{what}: a CSI index with min_shift {min_shift} and depth {depth} is not one mmbt can use");
                }
                let l_aux = b.u32()? as usize;
                let aux = b.take(l_aux)?;
                let n_ref = b.count("sequences")?;
                (Format::Csi, min_shift, depth, n_ref, aux)
            }
            _ => bail!("{what} is not a tabix or CSI index"),
        };
        if meta.len() < 28 {
            bail!("{what}: invalid index header: no tabix column information (an index of a BAM or BCF file?)");
        }
        let int = |i: usize| i32::from_le_bytes(meta[i * 4..i * 4 + 4].try_into().unwrap());
        let conf = Conf { preset: int(0), sc: int(1), bc: int(2), ec: int(3), meta: int(4), skip: int(5) };
        let l_nm = int(6) as u32 as usize;
        if l_nm > meta.len() - 28 {
            bail!("{what}: invalid index header");
        }
        let mut names = Vec::new();
        let nm = &meta[28..28 + l_nm];
        let mut p = 0;
        while p < nm.len() {
            let e = memchr::memchr(0, &nm[p..]).map_or(nm.len(), |i| p + i);
            names.push(nm[p..e].to_vec());
            p = e + 1;
        }
        let index = Index::new(format, min_shift, depth, conf, names, Vec::new(), 0);
        let (n_bins, meta_bin) = (index.n_bins(), index.meta_bin());
        let mut seen = HashSet::default();
        let mut at = Vec::with_capacity(n_ref);
        let mut metas = Vec::with_capacity(n_ref);
        for _ in 0..n_ref {
            at.push(b.at);
            metas.push(Raw::check(&mut b, format, meta_bin, &mut seen)?);
        }
        // optional in the format
        let n_no_coor = b.u64().unwrap_or(0);
        let buf = Arc::new(raw);
        let refs = at
            .into_iter()
            .zip(metas)
            .map(|(at, meta)| Ref { data: OnceLock::new(), raw: Some(Raw { buf: buf.clone(), at, format, n_bins, depth, meta }) })
            .collect();
        Ok(Index { refs, n_no_coor, ..index })
    }

    /// The index file's bytes before compression, laid out as htslib's
    /// `hts_idx_save_as` lays them out.
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut o = Vec::new();
        self.write_bytes(&mut o).expect("writing to a Vec");
        o
    }

    /// Writes [`Index::to_bytes`] to `w`, a sequence at a time.
    fn write_bytes(&self, w: &mut dyn std::io::Write) -> std::io::Result<()> {
        let mut o = Vec::new();
        let i32le = |o: &mut Vec<u8>, v: i32| o.extend_from_slice(&v.to_le_bytes());
        let u64le = |o: &mut Vec<u8>, v: u64| o.extend_from_slice(&v.to_le_bytes());
        // tabix's meta block: the column configuration, then the names
        let mut meta = Vec::new();
        let c = &self.conf;
        let l_nm: usize = self.names.iter().map(|n| n.len() + 1).sum();
        for v in [c.preset, c.sc, c.bc, c.ec, c.meta, c.skip, l_nm as i32] {
            i32le(&mut meta, v);
        }
        for n in &self.names {
            meta.extend_from_slice(n);
            meta.push(0);
        }
        match self.format {
            Format::Tbi => {
                o.extend_from_slice(b"TBI\x01");
                i32le(&mut o, self.refs.len() as i32);
                o.extend_from_slice(&meta);
            }
            Format::Csi => {
                o.extend_from_slice(b"CSI\x01");
                i32le(&mut o, self.min_shift);
                i32le(&mut o, self.depth);
                o.extend_from_slice(&(meta.len() as u32).to_le_bytes());
                o.extend_from_slice(&meta);
                i32le(&mut o, self.refs.len() as i32);
            }
        }
        for r in &self.refs {
            i32le(&mut o, r.bins().len() as i32);
            for b in r.bins() {
                o.extend_from_slice(&b.bin.to_le_bytes());
                if self.format == Format::Csi {
                    u64le(&mut o, b.loff);
                }
                i32le(&mut o, b.chunks.len() as i32);
                for &(u, v) in &b.chunks {
                    u64le(&mut o, u);
                    u64le(&mut o, v);
                }
            }
            if self.format == Format::Tbi {
                i32le(&mut o, r.linear().len() as i32);
                for &x in r.linear() {
                    u64le(&mut o, x);
                }
            }
            if o.len() >= 1 << 20 {
                w.write_all(&o)?;
                o.clear();
            }
        }
        u64le(&mut o, self.n_no_coor);
        w.write_all(&o)
    }

    /// Writes the index to `path`, BGZF-compressed on `threads` threads,
    /// through a temporary file renamed into place, so a failed write
    /// leaves no index (and keeps an old one).
    pub fn write(&self, path: impl AsRef<Path>, threads: usize) -> Result<()> {
        let path = path.as_ref();
        let tmp = PathBuf::from(format!("{}.tmp{}", path.display(), std::process::id()));
        let res = (|| -> Result<()> {
            let f = std::fs::File::create(&tmp).with_context(|| format!("cannot create {}", tmp.display()))?;
            let mut w = mmft::io::bgzf::ParWriter::new(Box::new(f), threads.max(1), 6);
            self.write_bytes(&mut w)?;
            w.finish()?;
            std::fs::rename(&tmp, path).with_context(|| format!("cannot write {}", path.display()))
        })();
        if res.is_err() {
            let _ = std::fs::remove_file(&tmp);
        }
        res
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bin_arithmetic_is_htslibs() {
        assert_eq!(bin_first(5), 4681);
        assert_eq!(reg2bin(0, 1, 14, 5), 4681);
        assert_eq!(reg2bin(16383, 16385, 14, 5), 585);
        assert_eq!(reg2bin(0, 1 << 29, 14, 5), 0);
        // zero-length at 0 has end - 1 = -1, in no window: bin 0
        assert_eq!(reg2bin(0, 0, 14, 5), 0);
        assert_eq!(bin_level(4681), 5);
        assert_eq!(bin_bot(585, 5), 0);
        assert_eq!(bin_bot(586, 5), 8);
    }
}
