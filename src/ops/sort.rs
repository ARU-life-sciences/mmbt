//! `mmbt sort`, which prints what `bedtools sort -i F [-g G] [-header]`
//! prints.
//!
//! bedtools sort (2.31.1, `sortBed.cpp`) reads the file with its older
//! BED reader, puts each chromosome's records in a vector in file order,
//! sorts it with `std::sort` comparing starts only (`sortByStart`), and
//! prints the chromosomes in byte order of their names (a `std::map`), or
//! in the order of a genome file with `-g`/`-faidx`, where a chromosome the
//! file does not list is an error. Records with equal starts come out in
//! the order libstdc++'s introsort leaves them; [`crate::sort`] reproduces
//! it.
//!
//! Divergences, all on input bedtools reads oddly: mmbt reads the file
//! with the same rules as every other command (`crate::parse::bed`), so it
//! rejects a trailing tab or an empty column, which bedtools sort accepts,
//! and it reads `1e3` as 1000, which bedtools sort rejects on the first
//! line and reads as 1 further on.

use crate::chrom::{ChromId, Chroms};
use crate::ops::{pieces, put_header, put_line};
use crate::par;
use crate::parse::bed::{BedOpts, HeaderRule, read_bed_at};
use crate::rec::{Rec, Recs};
use crate::sort::order_by_start;
use crate::text::Text;
use anyhow::{Context, Result, bail};
use mmft::io::output::Out;
use std::path::{Path, PathBuf};
use std::sync::Mutex;

/// Options for [`sort`]: start from `SortOpts::default()` (by name,
/// [`crate::default_threads`] threads) and set what differs.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct SortOpts {
    /// order chromosomes as this file lists them (`-g`/`-faidx`)
    pub genome: Option<PathBuf>,
    /// print the header lines first (`-header`)
    pub header: bool,
    /// threads
    pub threads: usize,
}

impl Default for SortOpts {
    fn default() -> SortOpts {
        SortOpts { genome: None, header: false, threads: crate::default_threads() }
    }
}

/// Records grouped by chromosome id, in file order within each.
pub struct Grouped {
    /// the records, chromosome 0's first
    pub recs: Vec<Rec>,
    /// chromosome `c`'s records are `recs[offsets[c]..offsets[c + 1]]`
    pub offsets: Vec<usize>,
}

impl Grouped {
    /// The records of chromosome `c`.
    pub fn chrom(&self, c: ChromId) -> &[Rec] {
        &self.recs[self.offsets[c.idx()]..self.offsets[c.idx() + 1]]
    }
}

/// Groups `recs` by chromosome (ids below `n`), keeping file order.
pub fn group_by_chrom(recs: &Recs, n: usize) -> Grouped {
    let mut offsets = vec![0usize; n + 1];
    for r in recs.iter() {
        offsets[r.chrom.idx() + 1] += 1;
    }
    for i in 0..n {
        offsets[i + 1] += offsets[i];
    }
    let total = offsets[n];
    let mut pos = offsets.clone();
    let mut out: Vec<Rec> = Vec::with_capacity(total);
    let spare = out.spare_capacity_mut();
    for r in recs.iter() {
        let p = &mut pos[r.chrom.idx()];
        spare[*p].write(*r);
        *p += 1;
    }
    // every slot in 0..total was written exactly once: the counts add up
    // to `total`, and each chromosome's slots were filled in turn
    debug_assert!((0..n).all(|c| pos[c] == offsets[c + 1]));
    unsafe { out.set_len(total) };
    Grouped { recs: out, offsets }
}

/// For each chromosome, the order bedtools sort prints its records in:
/// `perm[offsets[c] + k]` is the index, within chromosome `c`'s records,
/// of the `k`th printed.
pub fn sort_order(g: &Grouped, text: &[u8], threads: usize) -> Vec<u32> {
    let n = g.offsets.len() - 1;
    let mut perm = vec![0u32; g.recs.len()];
    let mut slices: Vec<Option<Mutex<&mut [u32]>>> = Vec::with_capacity(n);
    let mut rest = perm.as_mut_slice();
    for c in 0..n {
        let (a, b) = rest.split_at_mut(g.offsets[c + 1] - g.offsets[c]);
        slices.push((!a.is_empty()).then(|| Mutex::new(a)));
        rest = b;
    }
    // biggest first, so that one long chromosome doesn't finish last
    let mut ids: Vec<usize> = (0..n).filter(|&c| slices[c].is_some()).collect();
    ids.sort_by_key(|&c| std::cmp::Reverse(g.offsets[c + 1] - g.offsets[c]));
    par::each(ids.len(), threads, |t| {
        let c = ids[t];
        let recs = g.chrom(ChromId(c as u32));
        let starts: Vec<u64> = recs.iter().map(|r| r.start).collect();
        let order = order_by_start(&starts, |i, j| {
            let (a, b) = (&recs[i as usize], &recs[j as usize]);
            a.line(text) == b.line(text)
        });
        let slot = slices[c].as_ref().expect("non-empty chromosome");
        slot.lock().unwrap_or_else(|e| e.into_inner()).copy_from_slice(&order);
    });
    perm
}

/// Chromosome names as `bedtools sort -g`/`-faidx` reads them: each
/// non-empty line up to its first tab. A FASTA (first byte `>`) is read
/// through its `.fai`. A name listed twice is an error.
pub fn read_names(path: &Path) -> Result<Vec<Box<[u8]>>> {
    let text = Text::load(path, 1)?;
    if text.first() == Some(&b'>') {
        let mut fai = path.as_os_str().to_owned();
        fai.push(".fai");
        let fai = PathBuf::from(fai);
        if !fai.is_file() {
            bail!("{} is a FASTA file without an index; make one with `mmft faidx {}`", path.display(), path.display());
        }
        return read_names(&fai);
    }
    let mut seen = Chroms::new();
    let mut names = Vec::new();
    for line in text.split(|&b| b == b'\n') {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if line.is_empty() {
            continue;
        }
        let name = &line[..memchr::memchr(b'\t', line).unwrap_or(line.len())];
        if seen.get(name).is_some() {
            bail!("chromosome \"{}\" is listed twice in {}", String::from_utf8_lossy(name), path.display());
        }
        seen.intern(name);
        names.push(name.into());
    }
    Ok(names)
}

/// The order chromosomes are printed in: byte order of their names, or
/// the order of `names`, which must list every chromosome with records.
pub fn chrom_order(chroms: &Chroms, g: &Grouped, names: Option<(&[Box<[u8]>], &Path)>) -> Result<Vec<ChromId>> {
    let present = |c: ChromId| g.offsets[c.idx() + 1] > g.offsets[c.idx()];
    match names {
        None => {
            let mut ids: Vec<ChromId> = (0..chroms.len() as u32).map(ChromId).filter(|&c| present(c)).collect();
            ids.sort_by(|&a, &b| chroms.name(a).cmp(chroms.name(b)));
            Ok(ids)
        }
        Some((names, path)) => {
            let mut listed = vec![false; chroms.len()];
            let mut ids = Vec::new();
            for n in names {
                if let Some(c) = chroms.get(n) {
                    listed[c.idx()] = true;
                    if present(c) {
                        ids.push(c);
                    }
                }
            }
            if let Some(c) = (0..chroms.len() as u32).map(ChromId).find(|&c| present(c) && !listed[c.idx()]) {
                bail!("chromosome \"{}\" is not in {}", String::from_utf8_lossy(chroms.name(c)), path.display());
            }
            Ok(ids)
        }
    }
}

/// Records per output piece.
const PIECE: usize = 1 << 16;

/// `bedtools sort`: reads `input` (`-` for stdin) and writes the sorted
/// records to `out`.
pub fn sort(input: impl AsRef<Path>, out: &mut Out, opts: &SortOpts) -> Result<()> {
    let input = crate::text::file_or_stdin(input.as_ref());
    let threads = opts.threads.max(1);
    let names = opts.genome.as_deref().map(read_names).transpose()?;
    let mut chroms = Chroms::new();
    let bed = read_bed_at(input, &mut chroms, BedOpts { strand: false, header: HeaderRule::Old }, threads)?;
    let text: &[u8] = &bed.text;
    let g = group_by_chrom(&bed.recs, chroms.len());
    let order = chrom_order(&chroms, &g, names.as_deref().zip(opts.genome.as_deref()))
        .with_context(|| format!("sorting {}", bed.name))?;
    let perm = sort_order(&g, text, threads);
    if opts.header {
        let mut h = Vec::new();
        put_header(&mut h, text, &bed.header);
        out.put(&h)?;
    }
    // output pieces: (chromosome, first, last) in printing order
    let mut jobs: Vec<(ChromId, usize, usize)> = Vec::new();
    for &c in &order {
        let n = g.offsets[c.idx() + 1] - g.offsets[c.idx()];
        jobs.extend(pieces(n, PIECE).into_iter().map(|(a, b)| (c, a, b)));
    }
    par::ordered(
        jobs.len(),
        threads,
        |i, buf| {
            let (c, a, b) = jobs[i];
            let base = g.offsets[c.idx()];
            let recs = g.chrom(c);
            for &k in &perm[base + a..base + b] {
                put_line(buf, text, &recs[k as usize]);
            }
        },
        |b| out.put(b),
    )?;
    Ok(())
}
