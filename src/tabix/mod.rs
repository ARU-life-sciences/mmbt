//! Tabix (`.tbi`) and CSI (`.csi`) indexes of BGZF-compressed BED, GFF and
//! VCF files: [`build()`] makes one as `tabix` does, and a [`Query`] prints
//! the records in a region with one, as `tabix FILE REGION` does (a VCF
//! record spans POS to its INFO/END, or to the end of REF).
//!
//! Both follow htslib 1.19 step by step (`tbx.c`, `hts.c`, `bgzf.c`): which
//! lines are records and where they begin and end, the virtual offsets of
//! the bins and of the linear index, the merging of small bins, even the
//! order of the bins in the file (htslib's hash table). So an index mmbt
//! writes holds, once decompressed, the bytes tabix writes, and a query
//! prints what tabix prints. mmbt differs from tabix in three places, each
//! where tabix goes wrong: `track` and `browser` lines at the top of a BED
//! file are header lines ([`IndexOpts::bed_header`]); a query passes over
//! the lines in its way that are not records (comments, lines that do not
//! parse; tabix stops there with an error); and the region `.` always
//! starts from the first record (tabix carries on from where the region
//! before it stopped, if the file has no header).
//!
//! ```no_run
//! use mmbt::tabix::{self, Index, IndexOpts, Preset, Query};
//!
//! // tabix -p bed peaks.bed.gz
//! let opts = IndexOpts::new(Preset::Bed);
//! let progress = mmio::log::progress("indexing", None, mmio::log::Unit::Bytes);
//! let (index, _summary) = tabix::build("peaks.bed.gz", &opts, &progress)?;
//! index.write("peaks.bed.gz.tbi", 4)?;
//!
//! // tabix peaks.bed.gz chr1:10,000-20,000
//! let data = std::fs::read("peaks.bed.gz")?;
//! let mut q = Query::new(&data, &index, "peaks.bed.gz");
//! let mut out = std::io::stdout().lock();
//! q.region("chr1:10,000-20,000", &mut out)?;
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod bgzf;
mod build;
mod index;
mod khash;
mod parse;
mod query;
mod region;

pub use build::{IndexOpts, Preset, Summary, build};
pub use index::{Bin, Format, Index, Ref};
pub use parse::Conf;
pub use query::{Outcome, Query, Target};

use anyhow::{Result, anyhow};
use std::path::{Path, PathBuf};

/// The index of BGZF file `data` (`DATA.csi`, else `DATA.tbi`, as htslib
/// looks), and its path. Warns if the index is older than the file, as
/// htslib does.
pub fn open_index(data: &Path) -> Result<(Index, PathBuf)> {
    let p = Index::locate(data).ok_or_else(|| {
        anyhow!("{0} has no index ({0}.tbi or {0}.csi): make one with `mmbt index {0}`", data.display())
    })?;
    let older = |a: &Path, b: &Path| -> Option<bool> {
        Some(std::fs::metadata(a).ok()?.modified().ok()? < std::fs::metadata(b).ok()?.modified().ok()?)
    };
    if older(&p, data) == Some(true) {
        mmio::log::warn!("the index {} is older than {}: if the file changed since, rebuild the index", p.display(), data.display());
    }
    Ok((Index::read(&p)?, p))
}
