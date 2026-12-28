//! `mmbt index` and `mmbt query` against tabix (htslib 1.19) on seeded
//! random BGZF files. Per case: both index the file or both refuse it (not
//! sorted, an end before its begin, past what the format holds); the two
//! index files are the same bytes once decompressed; mmbt reads either
//! index file and writes it back the same; and each tool, querying with
//! either index (on one thread and on three), prints what tabix prints
//! with its own.
//!
//! The files stress what an index depends on: BGZF blocks of every size,
//! empty blocks inside the data, records on 16 kb window and block
//! boundaries, zero-length and very long records, numbers tabix reads as
//! octal or hex, comments and lines that are not records, CRLF, no newline
//! at the end, GFF, CSI with several bin sizes, and region strings of
//! every form. VCF files add SNPs, indels, symbolic deletions and
//! insertions ending at INFO/END (written every way htslib reads or skips
//! it), breakends, long headers, `##contig` lengths that size a CSI index
//! (some written oddly, some shorter than the records), records past 2^32,
//! and the preset picked from a `.vcf.gz` name or from the data. Where mmbt
//! differs from tabix on purpose (DESIGN.md), the test checks that
//! instead: after a line that is not a record tabix stops with an error and
//! mmbt goes on (so tabix's output must begin mmbt's), and a leading
//! `track` line is a header line for mmbt.
//!
//! Skips when tabix 1.19 is not found (`MMBT_TABIX` names it);
//! `MMBT_TABIX_CASES` sets the number of cases (default 300).

use std::path::{Path, PathBuf};
use std::process::Command;

fn tabix() -> Option<PathBuf> {
    let p = std::env::var_os("MMBT_TABIX").map(PathBuf::from).unwrap_or_else(|| {
        PathBuf::from(
            "/software/spack_environments/default/00/opt/spack/linux-ubuntu22.04-x86_64_v3/gcc-13.1.0/htslib-1.19-hxpt23aut2vup2emn26mwq5se7zoxghr/bin/tabix",
        )
    });
    let out = Command::new(&p).arg("--version").output().ok()?;
    String::from_utf8_lossy(&out.stdout).contains("(htslib) 1.19").then_some(p)
}

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        if n == 0 { 0 } else { self.next() % n }
    }
    fn chance(&mut self, one_in: u64) -> bool {
        self.below(one_in) == 0
    }
    fn pick<'a, T>(&mut self, v: &'a [T]) -> &'a T {
        &v[self.below(v.len() as u64) as usize]
    }
}

/// `data` as BGZF in blocks of random sizes (`max` bytes at most; some
/// empty), then the end-of-file marker.
fn bgzf(data: &[u8], r: &mut Rng, max: usize) -> Vec<u8> {
    let mut c = libdeflater::Compressor::new(libdeflater::CompressionLvl::new(6).unwrap());
    let mut out = Vec::new();
    let mut block = |p: &[u8], out: &mut Vec<u8>| {
        let mut z = vec![0u8; c.deflate_compress_bound(p.len())];
        let n = c.deflate_compress(p, &mut z).unwrap();
        out.extend_from_slice(&[31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, b'B', b'C', 2, 0]);
        out.extend_from_slice(&((18 + n + 8 - 1) as u16).to_le_bytes());
        out.extend_from_slice(&z[..n]);
        let mut crc = libdeflater::Crc::new();
        crc.update(p);
        out.extend_from_slice(&crc.sum().to_le_bytes());
        out.extend_from_slice(&(p.len() as u32).to_le_bytes());
    };
    let mut at = 0;
    while at < data.len() {
        if r.chance(40) {
            block(b"", &mut out);
        }
        let n = (1 + r.below(max as u64) as usize).min(data.len() - at);
        block(&data[at..at + n], &mut out);
        at += n;
    }
    block(b"", &mut out);
    out
}

/// A BGZF file's data.
fn inflate(z: &[u8]) -> Vec<u8> {
    let mut d = libdeflater::Decompressor::new();
    let (mut out, mut at) = (Vec::new(), 0);
    while at < z.len() {
        let size = u16::from_le_bytes([z[at + 16], z[at + 17]]) as usize + 1;
        let isize = u32::from_le_bytes(z[at + size - 4..at + size].try_into().unwrap()) as usize;
        let mut b = vec![0u8; isize];
        d.deflate_decompress(&z[at + 18..at + size - 8], &mut b).unwrap();
        out.extend_from_slice(&b);
        at += size;
    }
    out
}

/// `n` with thousands separators.
fn commas(n: u64) -> String {
    let s = n.to_string();
    let mut o = String::new();
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i).is_multiple_of(3) {
            o.push(',');
        }
        o.push(c);
    }
    o
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Kind {
    Bed,
    Gff,
    Vcf,
}

struct Case {
    data: Vec<u8>,
    kind: Kind,
    /// no preset given: both tools pick it, from the name or the data
    detect: bool,
    /// the files are named `.vcf.gz`
    vcf_name: bool,
    /// CSI's min_shift
    csi: Option<u32>,
    regions: Vec<String>,
    header: bool,
    /// a leading track line (mmbt's header, tabix's unreadable record)
    track: bool,
    /// a VCF header with `##contig` lengths, which size a CSI index
    sized: bool,
}

const NAMES: &[&str] = &["chr1", "chr2", "chr10", "chrX", "scaffold_7", "a", "HLA-A*01:01", "x:1-5", "x", "chrUn_KI270742v1"];

fn make(r: &mut Rng) -> Case {
    let kind = match r.below(10) {
        0 | 1 => Kind::Gff,
        2..=4 => Kind::Vcf,
        _ => Kind::Bed,
    };
    let csi = r.chance(4).then(|| *r.pick(&[10u32, 12, 14, 16, 20]));
    let big = r.chance(8);
    let mut names: Vec<&str> = Vec::new();
    for _ in 0..1 + r.below(5) {
        let n = *r.pick(NAMES);
        if !names.contains(&n) {
            names.push(n);
        }
    }
    let mut lines: Vec<String> = Vec::new();
    let mut fileformat = false;
    let mut sized = false;
    if kind == Kind::Vcf {
        fileformat = !r.chance(10);
        if fileformat {
            lines.push("##fileformat=VCFv4.2".into());
        }
        if r.chance(2) {
            // lengths that size a CSI index: about right, shorter than the
            // records, long enough for more levels, or written oddly
            for n in &names {
                let len: u64 = match r.below(6) {
                    0 => 1000,
                    1 => 1 << 29,
                    2 => 1 << *r.pick(&[30u32, 33, 35, 36]),
                    _ => 250_000_000 + r.below(1000),
                };
                let line = match r.below(8) {
                    0 => format!("##contig=<ID={n}>"),
                    1 => format!("##contig=<ID={n}, length = {len}>"),
                    2 => format!("##contig=<ID=length{},length={len}>", r.below(9)),
                    _ => format!("##contig=<ID={n},length={len}>"),
                };
                sized |= line.contains("length");
                lines.push(line);
            }
        }
        lines.push("##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">".into());
        if r.chance(6) {
            // a header longer than a BGZF block
            for i in 0..r.below(3000) {
                lines.push(format!("##INFO=<ID=X{i},Number=1,Type=String,Description=\"{}\">", "d".repeat(r.below(80) as usize)));
            }
        }
        if r.chance(10) {
            lines.push(format!("##note={}", "n".repeat(70_000 + r.below(70_000) as usize)));
        }
        lines.push("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1".into());
    }
    for _ in 0..r.below(3) {
        lines.push(format!("#comment {}", r.below(100)));
    }
    let track = kind == Kind::Bed && r.chance(15);
    if track {
        lines.insert(0, "track name=t description=\"x\"".into());
    }
    let window = 1u64 << csi.unwrap_or(14);
    // one file in twelve has a fault that both tools must refuse: a record
    // out of order, an end before its begin, or a sequence that comes back
    // after another
    let fault = if r.chance(12) { 1 + r.below(3) } else { 0 };
    let mut seq: Vec<&str> = names.clone();
    if fault == 3 && seq.len() > 1 {
        seq.push(seq[0]);
    }
    let mut records = 0u64;
    let mut regions_at: Vec<(String, u64, u64)> = Vec::new();
    for name in seq {
        let n = if big { 1000 + r.below(4000) } else { r.below(60) };
        let gap = *r.pick(&[3u64, 100, 2000, 30_000, 400_000]);
        let mut s = r.below(200);
        if r.chance(60) {
            // past what a .tbi holds (2^29)
            s = (1 << 29) - r.below(3000);
        } else if r.chance(80) {
            // past 2^32: past a CSI index sized by short ##contig lengths
            s = (1 << 32) - r.below(3000);
        }
        for _ in 0..n {
            s += r.below(gap);
            if r.chance(6) {
                // a window boundary, or next to one
                s = (s / window + 1) * window - 1 + r.below(3);
            }
            records += 1;
            let faulty = fault > 0 && records == 1 + r.below(40);
            if faulty && fault == 1 {
                s = s.saturating_sub(5 + r.below(100));
            }
            let len = if r.chance(3) {
                *r.pick(&[0u64, 0, 1, 2, window - 1, window, window + 1, 8 * window, 50_000, 3_000_000])
            } else {
                r.below(3000)
            };
            let mut e = s + len;
            if faulty && fault == 2 {
                e = s.saturating_sub(1 + r.below(10));
            }
            let num = |r: &mut Rng, v: u64| -> String {
                if r.chance(300) {
                    format!("0{v:o}") // octal to tabix
                } else if r.chance(300) {
                    format!("0x{v:x}")
                } else {
                    v.to_string()
                }
            };
            let line = match kind {
                Kind::Gff => {
                    format!("{name}\tsrc\tgene\t{}\t{}\t.\t{}\t.\tID=g{}", num(r, s + 1), num(r, e), r.pick(&["+", "-"]), r.below(1000))
                }
                Kind::Vcf => {
                    let len = len.max(1);
                    let end = s + len;
                    let ty = r.below(10);
                    let (rf, alt, info): (String, String, String) = if ty < 3 {
                        ("C".into(), "T".into(), format!("DP={}", r.below(100)))
                    } else if ty < 5 && len <= 5000 {
                        ("A".repeat(len as usize), "A".into(), ".".into())
                    } else if ty < 8 {
                        let info = match r.below(9) {
                            0 => format!("END={}", num(r, end)),
                            1 => format!("SVTYPE=DEL;SVEND=7;END={end}"),
                            2 => format!("SVTYPE=DEL;END=.;SVLEN=-{len}"),
                            // at or before POS: ignored
                            3 => format!("SVTYPE=DEL;END={}", s.saturating_sub(r.below(5))),
                            // not END
                            4 => format!("SVEND={end}"),
                            5 => format!("SVTYPE=INS;END={}", s + 1),
                            6 => format!("END= {end}"),
                            7 => "END=x".to_string(),
                            _ => format!("SVTYPE=DEL;END={end};SVLEN=-{len}"),
                        };
                        ("N".into(), "<DEL>".into(), info)
                    } else {
                        ("N".into(), format!("N[{}:{}[", r.pick(NAMES), r.below(1_000_000)), "SVTYPE=BND".into())
                    };
                    // no REF and no END: tabix ends the record at 1, before
                    // its begin
                    let (rf, info) = if faulty && fault == 2 { (String::new(), ".".to_string()) } else { (rf, info) };
                    let mut l = format!("{name}\t{}\t.\t{rf}\t{alt}", num(r, s + 1));
                    match r.below(12) {
                        0 => {}
                        1 => l.push_str(&format!("\t50\tPASS\t{info}")),
                        _ => l.push_str(&format!("\t50\tPASS\t{info}\tGT\t0|1")),
                    }
                    l
                }
                Kind::Bed if r.chance(50) => format!("{name}\t{}", num(r, s)),
                Kind::Bed => {
                    let mut l = format!("{name}\t{}\t{}", num(r, s), num(r, e));
                    for _ in 0..r.below(4) {
                        l.push_str(&format!("\tf{}", r.below(1000)));
                    }
                    l
                }
            };
            lines.push(line);
            if r.chance(150) {
                lines.push(r.pick(&["# a comment", "", "not a record", "chr1\tx\t5"]).to_string());
            }
            regions_at.push((name.to_string(), s, e));
        }
    }
    let crlf = r.chance(10);
    let mut text = lines.join(if crlf { "\r\n" } else { "\n" });
    if !lines.is_empty() && !r.chance(8) {
        text.push_str(if crlf { "\r\n" } else { "\n" });
    }
    let max_block = if r.chance(2) { 0xff00 } else { *r.pick(&[1usize, 7, 64, 300, 3000]) };
    let data = bgzf(text.as_bytes(), r, max_block);
    let header = !track && r.chance(4);
    let mut regions = Vec::new();
    if !header && r.chance(10) {
        regions.push(".".into());
    }
    for _ in 0..1 + r.below(6) {
        let name = if r.chance(15) { "chrZZ".to_string() } else { r.pick(&names).to_string() };
        let quote = name.contains(':') && r.chance(2);
        let shown = if quote { format!("{{{name}}}") } else { name.clone() };
        // near a record, or anywhere
        let (b, e) = match regions_at.iter().filter(|x| x.0 == name).count() {
            0 => (r.below(1 << 20), r.below(1 << 20)),
            k => {
                let pick = regions_at.iter().filter(|x| x.0 == name).nth(r.below(k as u64) as usize).unwrap();
                let b = pick.1.saturating_sub(r.below(20_000));
                let span = *r.pick(&[10u64, 1000, 100_000, 5_000_000]);
                (b, b + r.below(span))
            }
        };
        let fmt = |r: &mut Rng, v: u64| if r.chance(3) { commas(v) } else { v.to_string() };
        let reg = match r.below(10) {
            0 => shown,
            1 => format!("{shown}:{}", fmt(r, b + 1)),
            2 => format!("{shown}:-{}", fmt(r, e)),
            3 => format!("{shown}:{}-{}", fmt(r, e + 1), fmt(r, b)), // usually empty
            4 => format!("{shown}:{}k-{}k", b / 1000, e / 1000 + 1),
            5 => format!("{shown}:0-{}", e),
            _ => format!("{shown}:{}-{}", fmt(r, b + 1), fmt(r, e)),
        };
        regions.push(reg);
    }
    let vcf_name = kind == Kind::Vcf && r.chance(3);
    let detect = vcf_name || (fileformat && r.chance(2));
    Case { data, kind, detect, vcf_name, csi, regions, header, track, sized }
}

struct Ran {
    ok: bool,
    out: Vec<u8>,
    err: String,
}

fn run(bin: &Path, args: &[String], dir: &Path) -> Ran {
    let o = Command::new(bin).args(args).current_dir(dir).output().expect("runs");
    Ran { ok: o.status.success(), out: o.stdout, err: String::from_utf8_lossy(&o.stderr).into_owned() }
}

enum Agreed {
    Compared(usize),
    /// mmbt's message
    BothRefused(String),
}

fn check(case: &Case, mmbt: &Path, tabix: &Path, dir: &Path) -> Result<Agreed, String> {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    // two copies: one gets tabix's index, the other mmbt's
    let (t, m) = if case.vcf_name { ("t.vcf.gz", "m.vcf.gz") } else { ("t.gz", "m.gz") };
    std::fs::write(dir.join(t), &case.data).unwrap();
    std::fs::write(dir.join(m), &case.data).unwrap();
    let s = |v: &[&str]| v.iter().map(|x| x.to_string()).collect::<Vec<_>>();
    let preset = match case.kind {
        Kind::Bed => "bed",
        Kind::Gff => "gff",
        Kind::Vcf => "vcf",
    };
    let mut ti = if case.detect { Vec::new() } else { s(&["-p", preset]) };
    let mut mi = s(&["-q", "index", m]);
    if !case.detect {
        mi.extend(s(&["--preset", preset]));
    }
    if let Some(ms) = case.csi {
        ti.extend(s(&["-C", "-m", &ms.to_string()]));
        mi.extend(s(&["--csi", "--min-shift", &ms.to_string()]));
    }
    ti.push(t.into());
    let (tr, mr) = (run(tabix, &ti, dir), run(mmbt, &mi, dir));
    if tr.ok != mr.ok {
        return Err(format!("indexing: tabix {} ({}), mmbt {} ({})", tr.ok, tr.err.trim(), mr.ok, mr.err.trim()));
    }
    if !tr.ok {
        let why = mr.err.lines().find(|l| l.contains("error")).unwrap_or("").to_string();
        return Ok(Agreed::BothRefused(why));
    }
    let ext = if case.csi.is_some() { ".csi" } else { ".tbi" };
    let (tx, mx) = (inflate(&std::fs::read(dir.join(format!("{t}{ext}"))).unwrap()), inflate(&std::fs::read(dir.join(format!("{m}{ext}"))).unwrap()));
    // reading an index and writing it again gives back its bytes
    for (f, x) in [(t, &tx), (m, &mx)] {
        let idx = mmbt::tabix::Index::read(dir.join(format!("{f}{ext}"))).map_err(|e| format!("reading {f}{ext}: {e}"))?;
        if idx.to_bytes() != *x {
            return Err(format!("{f}{ext}, read and written again, differs from the file"));
        }
    }
    if !case.track && tx != mx {
        let at = tx.iter().zip(&mx).position(|(a, b)| a != b).unwrap_or(tx.len().min(mx.len()));
        return Err(format!("the indexes differ from byte {at} (sizes {} and {})", tx.len(), mx.len()));
    }
    let mut lines = 0;
    // one thread, and three (blocks inflated ahead, together)
    for (data, label, j) in [(t, "tabix's index", "1"), (m, "mmbt's index", "3")] {
        let mut ta = Vec::new();
        let mut ma = s(&["-q", "query", data, "-j", j]);
        if case.header {
            ta.push("-h".to_string());
            ma.push("--header".into());
        }
        ta.push(data.into());
        for reg in &case.regions {
            ta.push(reg.clone());
            ma.push(reg.clone());
        }
        let (tq, mq) = (run(tabix, &ta, dir), run(mmbt, &ma, dir));
        if !mq.ok {
            return Err(format!("mmbt query with {label} failed: {}", mq.err.trim()));
        }
        if tq.ok {
            if tq.out != mq.out {
                let at = tq.out.iter().zip(&mq.out).position(|(a, b)| a != b).unwrap_or(tq.out.len().min(mq.out.len()));
                return Err(format!(
                    "query with {label}: outputs differ from byte {at} (tabix {} bytes, mmbt {}); regions {:?}",
                    tq.out.len(),
                    mq.out.len(),
                    case.regions
                ));
            }
            lines += tq.out.iter().filter(|&&b| b == b'\n').count();
        } else if !mq.out.starts_with(&tq.out) {
            // tabix stopped at a line that is not a record; mmbt went on
            return Err(format!("query with {label}: tabix failed ({}) and its output does not begin mmbt's", tq.err.trim()));
        }
    }
    Ok(Agreed::Compared(lines))
}

#[test]
fn index_and_query_match_tabix() {
    let Some(tabix) = tabix() else {
        eprintln!("skipped: tabix 1.19 not found (set MMBT_TABIX)");
        return;
    };
    let mmbt = Path::new(env!("CARGO_BIN_EXE_mmbt"));
    let base = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("diff_tabix");
    let n: u64 = std::env::var("MMBT_TABIX_CASES").ok().and_then(|v| v.parse().ok()).unwrap_or(300);
    let seed: u64 = std::env::var("MMBT_TABIX_SEED").ok().and_then(|v| v.parse().ok()).unwrap_or(1);
    let (mut compared, mut refused, mut lines) = (0, 0, 0);
    let mut fails = Vec::new();
    let mut reasons = std::collections::BTreeMap::new();
    // compared cases by kind: [all, CSI, preset picked by the tools, CSI
    // sized by ##contig lengths]
    let mut kinds: std::collections::BTreeMap<String, [u32; 4]> = std::collections::BTreeMap::new();
    for i in 0..n {
        let mut r = Rng(seed * 1_000_003 + i);
        let case = make(&mut r);
        match check(&case, mmbt, &tabix, &base) {
            Ok(Agreed::Compared(l)) => {
                compared += 1;
                lines += l;
                let k = kinds.entry(format!("{:?}", case.kind)).or_default();
                k[0] += 1;
                k[1] += case.csi.is_some() as u32;
                k[2] += case.detect as u32;
                k[3] += (case.csi.is_some() && case.sized) as u32;
            }
            Ok(Agreed::BothRefused(why)) => {
                refused += 1;
                let kind = ["past what this index can hold", "comes back after other sequences", "not sorted", "before the begin"]
                    .into_iter()
                    .find(|k| why.contains(k))
                    .unwrap_or(&why);
                *reasons.entry(kind.to_string()).or_insert(0) += 1;
            }
            Err(e) => {
                fails.push(format!("case {i} (seed {seed}): {e}"));
                if fails.len() == 5 {
                    break;
                }
            }
        }
    }
    let _ = std::fs::remove_dir_all(&base);
    eprintln!("tabix: {n} cases: {compared} compared ({lines} lines printed), {refused} refused by both, {} differ", fails.len());
    for (k, [all, csi, detect, sized]) in &kinds {
        let sized = if *sized > 0 { format!(", {sized} of them sized by ##contig lengths") } else { String::new() };
        eprintln!("  compared {k}: {all} ({csi} CSI{sized}, {detect} with the preset picked from the name or data)");
    }
    for (why, k) in &reasons {
        eprintln!("  refused {k}: {why}");
    }
    assert!(fails.is_empty(), "{} cases differ:\n{}", fails.len(), fails.join("\n"));
    assert!(compared * 100 >= n as usize * 70, "only {compared} of {n} cases were compared");
    assert!(lines > 0, "no query printed anything");
}
