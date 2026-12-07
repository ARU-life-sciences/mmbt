//! Differential testing against bedtools 2.31.1: random BED files and
//! options, the same invocation in mmbt and bedtools. Both must succeed or
//! both fail; when they succeed, stdout must be the same byte for byte.
//! Error messages and the stdout of failed runs are not compared.
//!
//! Shared by `tests/bedtools.rs` (a quick run under `cargo test`) and
//! `examples/fuzz_bedtools.rs` (long runs, as LSF arrays).
//!
//! The generator stays inside what bedtools reads consistently; the
//! divergences mmbt has on purpose are listed in DESIGN.md and are not
//! generated: a trailing tab or empty column, or scientific notation, for
//! `sort` (bedtools sort reads them oddly); whitespace-only lines for
//! `sort` (bedtools sort refuses them, mmbt skips them); blank or
//! whitespace-only lines among the first data lines (bedtools' type
//! checker errors there and skips them further on).

#![allow(dead_code)]

use std::path::{Path, PathBuf};
use std::process::Command;

/// The bedtools 2.31.1 binary: `$MMBT_BEDTOOLS`, else the farm's spack
/// build. `None` (tests skip) if neither is there or it is another
/// version.
pub fn bedtools() -> Option<PathBuf> {
    let p = std::env::var_os("MMBT_BEDTOOLS").map(PathBuf::from).unwrap_or_else(|| {
        PathBuf::from(
            "/software/spack_environments/default/00/opt/spack/linux-ubuntu22.04-x86_64_v3/gcc-11.4.0/bedtools2-2.31.1-izpw7trw7mlfs5pgyo77bhtez36slivo/bin/bedtools",
        )
    });
    let out = Command::new(&p).arg("--version").output().ok()?;
    String::from_utf8_lossy(&out.stdout).contains("v2.31.1").then_some(p)
}

pub struct Rng(pub u64);

impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    pub fn below(&mut self, n: u64) -> u64 {
        if n == 0 { 0 } else { self.next() % n }
    }
    pub fn pick<'a, T>(&mut self, v: &'a [T]) -> &'a T {
        &v[self.below(v.len() as u64) as usize]
    }
    pub fn chance(&mut self, one_in: u64) -> bool {
        self.below(one_in) == 0
    }
}

/// One test: files to write, then the two command lines (arguments, run
/// in the directory holding the files).
pub struct Case {
    pub files: Vec<(String, Vec<u8>)>,
    pub mmbt: Vec<String>,
    pub bedtools: Vec<String>,
}

/// What a run gave.
#[derive(Debug, PartialEq, Eq)]
pub struct Outcome {
    pub ok: bool,
    pub stdout: Vec<u8>,
}

fn run(bin: &Path, args: &[String], dir: &Path) -> (Outcome, String) {
    let o = Command::new(bin).args(args).current_dir(dir).output().expect("run");
    (Outcome { ok: o.status.success(), stdout: o.stdout }, String::from_utf8_lossy(&o.stderr).into_owned())
}

/// How a case agreed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Agreed {
    /// both succeeded and printed the same bytes (this many)
    Output(usize),
    /// both failed
    Failed,
}

/// Runs a case in `dir` (made and emptied here). `Err` describes a
/// difference.
pub fn check(case: &Case, mmbt: &Path, bedtools: &Path, dir: &Path) -> Result<Agreed, String> {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).expect("case dir");
    for (name, data) in &case.files {
        std::fs::write(dir.join(name), data).expect("write");
    }
    let (want, werr) = run(bedtools, &case.bedtools, dir);
    let (got, gerr) = run(mmbt, &case.mmbt, dir);
    // when bedtools fails, mmbt must fail too; its stdout then is not
    // compared (bedtools may have flushed part of its output, mmbt
    // checks everything before writing)
    if !want.ok && !got.ok {
        return Ok(Agreed::Failed);
    }
    if want == got {
        return Ok(Agreed::Output(want.stdout.len()));
    }
    let first_diff = |a: &[u8], b: &[u8]| {
        let al: Vec<&[u8]> = a.split(|&c| c == b'\n').collect();
        let bl: Vec<&[u8]> = b.split(|&c| c == b'\n').collect();
        let i = (0..al.len().max(bl.len())).find(|&i| al.get(i) != bl.get(i)).unwrap_or(0);
        format!(
            "line {}: bedtools {:?} / mmbt {:?}",
            i + 1,
            al.get(i).map(|l| String::from_utf8_lossy(l)),
            bl.get(i).map(|l| String::from_utf8_lossy(l))
        )
    };
    Err(format!(
        "bedtools {} | mmbt {}\n  bedtools ok={} ({} bytes) stderr: {}\n  mmbt ok={} ({} bytes) stderr: {}\n  {}",
        case.bedtools.join(" "),
        case.mmbt.join(" "),
        want.ok,
        want.stdout.len(),
        werr.lines().next().unwrap_or(""),
        got.ok,
        got.stdout.len(),
        gerr.lines().next().unwrap_or(""),
        first_diff(&want.stdout, &got.stdout)
    ))
}

/// What a generated file looks like.
struct Shape {
    ncols: usize,
    chroms: Vec<&'static str>,
    n: usize,
    /// starts are drawn from 0..range: small ranges give many ties
    range: u64,
    maxlen: u64,
    zero_len: u64,
    crlf: bool,
    /// whether a zero-length record may start at 0 (bedtools intersect
    /// cannot bin one in B and stops; mmbt accepts it)
    zero_at_origin: bool,
}

const CHROMS: [&str; 9] = ["chr1", "chr2", "chr10", "chrX", "scaffold_7", "c", "chrUn_KI270302v1", "chr1_alt", "Chr3"];

fn shape(r: &mut Rng, big: bool) -> Shape {
    let ncols = *r.pick(&[3, 3, 4, 4, 5, 6, 6, 6, 7, 12]);
    let k = 1 + r.below(5) as usize;
    let mut chroms: Vec<&str> = CHROMS.to_vec();
    for i in (1..chroms.len()).rev() {
        chroms.swap(i, r.below(i as u64 + 1) as usize);
    }
    chroms.truncate(k);
    let n = if big { 50 + r.below(4000) as usize } else { 1 + r.below(40) as usize };
    let range = *r.pick(&[3, 20, 200, 5000, 1_000_000, 5_000_000_000]);
    Shape {
        ncols,
        chroms,
        n,
        range,
        maxlen: *r.pick(&[0, 5, 50, 1000, 100_000]),
        zero_len: *r.pick(&[0, 0, 10, 3]),
        crlf: r.chance(15),
        zero_at_origin: true,
    }
}

/// A value for column `c` (0-based, 3 and up).
fn column(r: &mut Rng, c: usize, numeric_scores: bool, odd_numbers: bool) -> String {
    match c {
        3 => match r.below(4) {
            0 => r.pick(&["a", "b", "c", "gene1"]).to_string(),
            1 => format!("n{}", r.below(1000)),
            2 if numeric_scores => format!("{}", r.below(50)),
            _ => r.pick(&["a", "b"]).to_string(),
        },
        4 => {
            if !numeric_scores {
                return r.pick(&["x", "y", "."]).to_string();
            }
            match r.below(12) {
                0 if odd_numbers => r.pick(&["1e3", "-2.5", "+4", ".5", "1e-2", "-0"]).to_string(),
                1 => format!("{}.{}", r.below(100), r.below(1000)),
                2 => format!("-{}", r.below(100)),
                3 if odd_numbers => r.pick(&[".", "x", "NA"]).to_string(),
                4 => r.pick(&["0", "1", "1", "2"]).to_string(),
                _ => format!("{}", r.below(1000)),
            }
        }
        5 => r.pick(&["+", "-", "+", "-", "."]).to_string(),
        // thickStart and thickEnd: bedtools sort reads them with stoll in
        // the first record of a 12-column file, and crashes if they are
        // not numbers
        6 | 7 => format!("{}", r.below(10)),
        _ => format!("v{}", r.below(5)),
    }
}

/// A BED file: header lines, then records (sorted by chromosome, in a
/// random chromosome order, then start, if `sorted`), with comments and
/// empty lines here and there after the first few records, and lines of
/// spaces if `ws_lines` (bedtools sort refuses those; mmbt skips them).
/// Returns the text and the number of columns.
fn bed(r: &mut Rng, s: &Shape, sorted: bool, odd_numbers: bool, ws_lines: bool) -> (Vec<u8>, usize) {
    let numeric_scores = !r.chance(6);
    // a numeric blockCount (column 10) makes a 12-column file BED12 to
    // bedtools, which then wants it numeric on every line
    let bed12 = r.chance(2);
    let strand_first = r.chance(8);
    let mut recs: Vec<(usize, u64, u64, Vec<String>)> = (0..s.n)
        .map(|_| {
            let c = r.below(s.chroms.len() as u64) as usize;
            let st = r.below(s.range);
            let mut st = st;
            let len = if s.zero_len > 0 && r.chance(s.zero_len) { 0 } else { r.below(s.maxlen + 1) };
            if len == 0 && st == 0 && !s.zero_at_origin {
                st = 1;
            }
            let mut extra: Vec<String> = (3..s.ncols).map(|i| column(r, i, numeric_scores, odd_numbers)).collect();
            if bed12 && s.ncols == 12 {
                extra[6] = format!("{}", 1 + r.below(3));
            }
            (c, st, st + len, extra)
        })
        .collect();
    if strand_first && s.ncols >= 6 {
        // an odd strand on the first record changes what bedtools sees
        recs[0].3[2] = r.pick(&["x", "*", "."]).to_string();
    }
    if sorted {
        recs.sort_by_key(|x| (x.0, x.1));
        // now and then two records out of order, for the sort check
        if recs.len() > 2 && r.chance(12) {
            let i = r.below(recs.len() as u64 - 1) as usize;
            let j = if r.chance(2) { i + 1 } else { r.below(recs.len() as u64) as usize };
            recs.swap(i, j);
        }
    }
    let eol: &[u8] = if s.crlf { b"\r\n" } else { b"\n" };
    let mut t = Vec::new();
    for _ in 0..r.below(3) {
        t.extend_from_slice(r.pick(&[&b"#comment"[..], b"track name=x", b"browser position chr1", b"# x\ty"]));
        t.extend_from_slice(eol);
    }
    for (i, (c, st, en, extra)) in recs.iter().enumerate() {
        if i >= 6 {
            match r.below(40) {
                0 => t.extend_from_slice(eol),
                1 => t.extend_from_slice(b"#c\n"),
                2 if ws_lines => t.extend_from_slice(b"  \n"),
                _ => {}
            }
        }
        let fmt = |v: u64, r: &mut Rng| {
            if odd_numbers && r.chance(30) {
                if v.is_multiple_of(1000) && v > 0 { format!("{}e3", v / 1000) } else { format!("00{v}") }
            } else {
                v.to_string()
            }
        };
        let (a, b) = (fmt(*st, r), fmt(*en, r));
        t.extend_from_slice(format!("{}\t{a}\t{b}", s.chroms[*c]).as_bytes());
        for x in extra {
            t.push(b'\t');
            t.extend_from_slice(x.as_bytes());
        }
        t.extend_from_slice(eol);
    }
    if r.chance(10) && t.ends_with(b"\n") {
        t.pop();
        if t.ends_with(b"\r") {
            t.pop();
        }
    }
    (t, s.ncols)
}

const OPS: [&str; 23] = [
    "sum", "mean", "stdev", "sstdev", "median", "mode", "antimode", "min", "max", "absmin", "absmax", "count",
    "distinct", "count_distinct", "distinct_only", "distinct_sort_num", "distinct_sort_num_desc", "collapse",
    "concat", "freqasc", "freqdesc", "first", "last",
];

/// A random `merge` case.
pub fn merge_case(r: &mut Rng) -> Case {
    let big = r.chance(10);
    let s = shape(r, big);
    let (text, ncols) = bed(r, &s, true, true, true);
    let mut m = vec!["merge".to_string(), "in.bed".to_string()];
    let mut b = vec!["merge".to_string(), "-i".to_string(), "in.bed".to_string()];
    let both = |m: &mut Vec<String>, b: &mut Vec<String>, x: &[&str]| {
        m.extend(x.iter().map(|s| s.to_string()));
        b.extend(x.iter().map(|s| s.to_string()));
    };
    if r.chance(2) {
        let d = format!("{}", r.below(40) as i64 - 10);
        both(&mut m, &mut b, &["-d", &d]);
    }
    match r.below(10) {
        0 | 1 => both(&mut m, &mut b, &["-s"]),
        2 => both(&mut m, &mut b, &["-S", "+"]),
        3 => both(&mut m, &mut b, &["-S", "-"]),
        _ => {}
    }
    if r.chance(3) {
        m.push("--header".into());
        b.push("-header".into());
    }
    if !r.chance(3) {
        let k = 1 + r.below(3) as usize;
        let cols: Vec<String> = (0..k).map(|_| (1 + r.below(ncols as u64)).to_string()).collect();
        let ops: Vec<String> = (0..k).map(|_| r.pick(&OPS).to_string()).collect();
        // sometimes one column for several operations, or the reverse
        let (cols, ops) = match r.below(4) {
            0 => (cols[..1].to_vec(), ops),
            1 => (cols, ops[..1].to_vec()),
            _ => (cols, ops),
        };
        both(&mut m, &mut b, &["-c", &cols.join(","), "-o", &ops.join(",")]);
        if r.chance(4) {
            let d = *r.pick(&["|", ";", "::"]);
            m.extend(["--delim".into(), d.into()]);
            b.extend(["-delim".into(), d.into()]);
        }
        if r.chance(4) {
            let p = (1 + r.below(17)).to_string();
            m.extend(["--prec".into(), p.clone()]);
            b.extend(["-prec".into(), p]);
        }
    }
    Case { files: vec![("in.bed".into(), text)], mmbt: m, bedtools: b }
}

/// A random `sort` case.
pub fn sort_case(r: &mut Rng) -> Case {
    let big = r.chance(4);
    let s = shape(r, big);
    let (text, _) = bed(r, &s, false, false, false);
    let mut m = vec!["sort".to_string(), "in.bed".to_string()];
    let mut b = vec!["sort".to_string(), "-i".to_string(), "in.bed".to_string()];
    let mut files = vec![("in.bed".to_string(), text)];
    if r.chance(3) {
        // every chromosome in some order, maybe with others
        let mut names: Vec<&str> = s.chroms.clone();
        if r.chance(2) {
            names.push("chrM");
        }
        for i in (1..names.len()).rev() {
            names.swap(i, r.below(i as u64 + 1) as usize);
        }
        let with_len = r.chance(2);
        let g: String = names.iter().map(|n| if with_len { format!("{n}\t1000\n") } else { format!("{n}\n") }).collect();
        files.push(("g.txt".into(), g.into_bytes()));
        m.extend(["-g".into(), "g.txt".into()]);
        b.extend([r.pick(&["-g", "-faidx"]).to_string(), "g.txt".into()]);
    }
    if r.chance(3) {
        m.push("--header".into());
        b.push("-header".into());
    }
    Case { files, mmbt: m, bedtools: b }
}

/// The intersect output modes: mmbt's arguments, bedtools' options.
pub const INTERSECT_MODES: [(&[&str], &[&str]); 10] = [
    (&["intersect"], &[]),
    (&["intersect", "--whole"], &["-wa"]),
    (&["join"], &["-wa", "-wb"]),
    (&["join", "--part"], &["-wb"]),
    (&["join", "--bp"], &["-wo"]),
    (&["join", "--keep-unmatched"], &["-loj"]),
    (&["join", "--keep-unmatched", "--bp"], &["-wao"]),
    (&["filter"], &["-u"]),
    (&["filter", "--invert"], &["-v"]),
    (&["count"], &["-c"]),
];

/// A random `intersect`, `join`, `filter` or `count` case: two files on
/// mostly the same chromosomes and scale, so that records overlap, with
/// lengths that put B records in every bin level now and then.
pub fn intersect_case(r: &mut Rng) -> Case {
    let big = r.chance(8);
    let sa = shape(r, big);
    let big_b = big || r.chance(4);
    let mut sb = shape(r, big_b);
    if !r.chance(8) {
        sb.chroms = sa.chroms.clone();
    }
    if !r.chance(6) {
        sb.range = sa.range;
    }
    if r.chance(6) {
        // long records in every bin level; few of them, or every A record
        // hits every B record and the output runs to 100 MB
        sb.maxlen = *r.pick(&[1_000_000, 20_000_000]);
        sb.n = sb.n.min(100);
    }
    sb.zero_at_origin = false;
    let (sorted_a, sorted_b) = (r.chance(3), r.chance(3));
    let (ta, _) = bed(r, &sa, sorted_a, true, true);
    let (tb, _) = bed(r, &sb, sorted_b, true, true);
    let (mode_m, mode_b) = *r.pick(&INTERSECT_MODES);
    let mut m: Vec<String> = mode_m.iter().map(|s| s.to_string()).collect();
    m.extend(["a.bed".into(), "b.bed".into()]);
    let mut b: Vec<String> = ["intersect", "-a", "a.bed", "-b", "b.bed"].iter().map(|s| s.to_string()).collect();
    b.extend(mode_b.iter().map(|s| s.to_string()));
    let both = |m: &mut Vec<String>, b: &mut Vec<String>, x: &[&str]| {
        m.extend(x.iter().map(|s| s.to_string()));
        b.extend(x.iter().map(|s| s.to_string()));
    };
    const FRACS: [&str; 8] = ["0.1", "0.5", "1.0", "0.25", "0.333", "1e-9", "0.99", "0.6"];
    match r.below(10) {
        0 => {
            let f = *r.pick(&FRACS);
            both(&mut m, &mut b, &["-f", f]);
        }
        1 => {
            let f = *r.pick(&FRACS);
            both(&mut m, &mut b, &["-F", f]);
        }
        2 => {
            let f = *r.pick(&FRACS);
            both(&mut m, &mut b, &["-f", f, "-r"]);
        }
        3 => {
            let (f, g) = (*r.pick(&FRACS), *r.pick(&FRACS));
            both(&mut m, &mut b, &["-f", f, "-F", g]);
            if r.chance(2) {
                both(&mut m, &mut b, &["-e"]);
            }
        }
        _ => {}
    }
    match r.below(8) {
        0 => both(&mut m, &mut b, &["-s"]),
        1 => both(&mut m, &mut b, &["-S"]),
        _ => {}
    }
    let prints_hits = matches!(mode_b, [] | ["-wa"] | ["-wa", "-wb"] | ["-wb"] | ["-wo"] | ["-loj"] | ["-wao"]);
    if prints_hits && r.chance(4) {
        m.push("--sort-hits".into());
        b.push("-sortout".into());
    }
    if r.chance(3) {
        m.push("--header".into());
        b.push("-header".into());
    }
    Case { files: vec![("a.bed".into(), ta), ("b.bed".into(), tb)], mmbt: m, bedtools: b }
}
