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
    /// mmbt errors (parts of its message) allowed where bedtools succeeds:
    /// refusals of inputs bedtools gets wrong, set only where the
    /// generator made such an input (DESIGN.md lists them). `MMBT_STRICT=1`
    /// counts them as differences.
    pub refusals: Vec<&'static str>,
    /// environment for mmbt (`MMBT_CHUNK_BYTES`)
    pub env: Vec<(&'static str, String)>,
}

/// What a run gave.
#[derive(Debug, PartialEq, Eq)]
pub struct Outcome {
    pub ok: bool,
    pub stdout: Vec<u8>,
}

fn run(bin: &Path, args: &[String], dir: &Path, env: &[(&str, String)]) -> (Outcome, String) {
    let o = Command::new(bin).args(args).current_dir(dir).envs(env.iter().map(|(k, v)| (k, v))).output().expect("run");
    (Outcome { ok: o.status.success(), stdout: o.stdout }, String::from_utf8_lossy(&o.stderr).into_owned())
}

/// How a case agreed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Agreed {
    /// both succeeded and printed the same bytes (this many)
    Output(usize),
    /// both failed
    Failed,
    /// bedtools succeeded, mmbt refused as the case allows
    Refused,
}

/// Runs a case in `dir` (made and emptied here). `Err` describes a
/// difference.
pub fn check(case: &Case, mmbt: &Path, bedtools: &Path, dir: &Path) -> Result<Agreed, String> {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).expect("case dir");
    for (name, data) in &case.files {
        std::fs::write(dir.join(name), data).expect("write");
    }
    let (want, werr) = run(bedtools, &case.bedtools, dir, &[]);
    let (got, gerr) = run(mmbt, &case.mmbt, dir, &case.env);
    // when bedtools fails, mmbt must fail too; their stdout is then not
    // compared (each may have written part of its output: mmbt without
    // --sorted checks everything first, with --sorted it streams)
    if !want.ok && !got.ok {
        if std::env::var_os("MMBT_SHOW_FAILED").is_some() {
            eprintln!("both failed: bedtools: {}", werr.lines().find(|l| !l.trim().is_empty() && !l.contains("WARNING")).unwrap_or(""));
        }
        return Ok(Agreed::Failed);
    }
    let strict = std::env::var_os("MMBT_STRICT").is_some_and(|v| v == "1");
    if want.ok && !got.ok && !strict && case.refusals.iter().any(|m| gerr.contains(m)) {
        return Ok(Agreed::Refused);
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
        // the error, after the run log's start line and summary
        gerr.lines().rev().find(|l| l.starts_with("mmbt: ")).or_else(|| gerr.lines().last()).unwrap_or(""),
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
    /// whether empty and whitespace-only lines may come among the records
    blank_lines: bool,
    /// whether a sorted file may get two records swapped
    swaps: bool,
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
        blank_lines: true,
        swaps: true,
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
    let (t, n, _) = bed_swapped(r, s, sorted, odd_numbers, ws_lines);
    (t, n)
}

/// How two records were swapped in a sorted file.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Swap {
    None,
    /// on one chromosome
    Within,
    /// on two: the file's chromosome order may then differ from the other
    /// file's
    Across,
}

/// [`bed`], and whether (and how) it swapped two records of a sorted file.
fn bed_swapped(r: &mut Rng, s: &Shape, sorted: bool, odd_numbers: bool, ws_lines: bool) -> (Vec<u8>, usize, Swap) {
    let mut swapped = Swap::None;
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
        if recs.len() > 2 && r.chance(12) && s.swaps {
            let i = r.below(recs.len() as u64 - 1) as usize;
            let j = if r.chance(2) { i + 1 } else { r.below(recs.len() as u64) as usize };
            recs.swap(i, j);
            swapped = match (i == j, recs[i].0 == recs[j].0) {
                (true, _) => Swap::None,
                (false, true) => Swap::Within,
                (false, false) => Swap::Across,
            };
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
                0 if s.blank_lines => t.extend_from_slice(eol),
                1 => t.extend_from_slice(b"#c\n"),
                2 if ws_lines && s.blank_lines => t.extend_from_slice(b"  \n"),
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
    (t, s.ncols, swapped)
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
    Case { files: vec![("in.bed".into(), text)], mmbt: m, bedtools: b, refusals: Vec::new(), env: Vec::new() }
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
    Case { files, mmbt: m, bedtools: b, refusals: Vec::new(), env: Vec::new() }
}

/// An output mode and options for `intersect` and the like, run on
/// `a.bed` and `b.bed`, with `extra` (mmbt's, bedtools') arguments
/// after the mode: mmbt's and bedtools' command lines.
fn overlap_args(r: &mut Rng, extra: &[(&[&str], &[&str])]) -> (Vec<String>, Vec<String>) {
    let (mode_m, mode_b) = *r.pick(&INTERSECT_MODES);
    let mut m: Vec<String> = mode_m.iter().map(|s| s.to_string()).collect();
    m.extend(["a.bed".into(), "b.bed".into()]);
    let mut b: Vec<String> = ["intersect", "-a", "a.bed", "-b", "b.bed"].iter().map(|s| s.to_string()).collect();
    b.extend(mode_b.iter().map(|s| s.to_string()));
    for (x, y) in extra {
        m.extend(x.iter().map(|s| s.to_string()));
        b.extend(y.iter().map(|s| s.to_string()));
    }
    let both = |m: &mut Vec<String>, b: &mut Vec<String>, x: &[&str]| {
        m.extend(x.iter().map(|s| s.to_string()));
        b.extend(x.iter().map(|s| s.to_string()));
    };
    const FRACS: [&str; 8] = ["0.1", "0.5", "1.0", "0.25", "0.333", "1e-9", "0.99", "0.6"];
    match r.below(11) {
        // -e with -f alone: records that only touch pass
        10 => {
            let f = *r.pick(&FRACS);
            both(&mut m, &mut b, &["-f", f, "-e"]);
        }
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
    (m, b)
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
    let mut files = vec![("a.bed".into(), ta), ("b.bed".into(), tb)];
    // a genome file now and then: without --sorted both tools only check
    // that it has every chromosome
    let (m, b) = if r.chance(10) {
        let mut all: Vec<&'static str> = sa.chroms.iter().chain(&sb.chroms).copied().collect();
        all.sort_unstable();
        all.dedup();
        shuffle(r, &mut all);
        files.push(("g.txt".into(), genome_file(r, &all).0));
        overlap_args(r, &[(&["-g", "g.txt"], &["-g", "g.txt"])])
    } else {
        overlap_args(r, &[])
    };
    Case { files, mmbt: m, bedtools: b, refusals: Vec::new(), env: Vec::new() }
}

/// A genome file listing `chroms` in that order, as `name<TAB>length` or
/// `.fai` lines, sometimes with another chromosome, and now and then
/// without one of them (then the second value is true). Lengths are
/// random, mostly beyond the records: neither tool checks them.
fn genome_file(r: &mut Rng, chroms: &[&'static str]) -> (Vec<u8>, bool) {
    let mut g = chroms.to_vec();
    if r.chance(4) {
        let i = r.below(g.len() as u64 + 1) as usize;
        g.insert(i, *r.pick(&["chrM", "unplaced_9"]));
    }
    let missing = g.len() > 1 && r.chance(10);
    if missing {
        g.remove(r.below(g.len() as u64) as usize);
    }
    let mut t = String::new();
    for c in &g {
        let len = 1 + r.below(10_000_000_000);
        if r.chance(3) {
            t.push_str(&format!("{c}\t{len}\t{}\t60\t61\n", r.below(1000)));
        } else {
            t.push_str(&format!("{c}\t{len}\n"));
        }
    }
    (t.into_bytes(), missing)
}

/// Whether `text` has an empty or whitespace-only line (which ends a file
/// for bedtools' sweep).
fn has_blank_line(text: &[u8]) -> bool {
    let body = text.strip_suffix(b"\n").unwrap_or(text);
    body.split(|&c| c == b'\n').any(|l| l.iter().all(|&c| c == b' ' || c == b'\t' || c == b'\r'))
}

fn shuffle<T>(r: &mut Rng, v: &mut [T]) {
    for i in (1..v.len()).rev() {
        v.swap(i, r.below(i as u64 + 1) as usize);
    }
}

/// A random `--sorted` case (bedtools `-sorted`): A and B sorted by
/// chromosome, then start, in name order, in another order both share,
/// in two different orders, or in a genome file's order (`-g`); with the
/// ties and zero-length records where bedtools' sweep misses hits, and now
/// and then a blank line, which ends a file for the sweep.
pub fn sweep_case(r: &mut Rng) -> Case {
    let big = r.chance(8);
    let mut sa = shape(r, big);
    let big_b = big || r.chance(4);
    let mut sb = shape(r, big_b);
    if !r.chance(5) {
        sb.chroms = sa.chroms.clone();
    }
    if !r.chance(6) {
        sb.range = sa.range;
    }
    if r.chance(6) {
        sb.maxlen = *r.pick(&[1_000_000, 20_000_000]);
        sb.n = sb.n.min(100);
    }
    sa.blank_lines = r.chance(12);
    sb.blank_lines = r.chance(12);
    sa.swaps = r.chance(4);
    sb.swaps = r.chance(4);
    // the chromosome order: 0-11 by name, 12-13 another order in both, 14
    // two different orders, 15-19 a genome file's
    let kind = match r.below(20) {
        0..12 => 0,
        12..14 => 5,
        14 => 7,
        _ => 8,
    };
    let mut all: Vec<&'static str> = sa.chroms.iter().chain(&sb.chroms).copied().collect();
    all.sort_unstable();
    all.dedup();
    if kind >= 5 {
        shuffle(r, &mut all);
    }
    let mut order_b = all.clone();
    if kind == 7 {
        shuffle(r, &mut order_b);
    }
    let rank = |c: &str, o: &[&str]| o.iter().position(|x| *x == c).expect("listed");
    sa.chroms.sort_by_key(|c| rank(c, &all));
    sb.chroms.sort_by_key(|c| rank(c, &order_b));
    let (ta, _, swap_a) = bed_swapped(r, &sa, true, true, true);
    let (tb, _, swap_b) = bed_swapped(r, &sb, true, true, true);
    let mut refusals = Vec::new();
    if has_blank_line(&ta) || has_blank_line(&tb) {
        refusals.push("a blank line before this record");
    }
    // two orders, or a swap across chromosomes that makes one: bedtools
    // may then pass records unseen, and mmbt refuses where it may have
    if (5..8).contains(&kind) || swap_a == Swap::Across || swap_b == Swap::Across {
        refusals.push("never compares the records");
    }
    // -e with -f alone lets records that only touch count, and bedtools'
    // sweep then prints a freed B record (found by this generator)
    refusals.push("bedtools -sorted frees such a record");
    let mut files = vec![("a.bed".to_string(), ta), ("b.bed".to_string(), tb)];
    let (m, b) = if kind >= 8 {
        let (t, missing) = genome_file(r, &all);
        files.push(("g.txt".into(), t));
        // bedtools with -g stops reading a file once the other is used up,
        // and so may not see what mmbt refuses
        if swap_a != Swap::None || swap_b != Swap::None {
            refusals.push("not sorted");
        }
        if missing {
            refusals.push("is not in the genome file");
        }
        overlap_args(r, &[(&["--sorted", "-g", "g.txt"], &["-sorted", "-g", "g.txt"])])
    } else {
        overlap_args(r, &[(&["--sorted"], &["-sorted"])])
    };
    let (mut m, b) = (m, b);
    // the streaming path: on this thread or on several, in chunks of
    // anything from one line to all of it
    m.extend(["-j".to_string(), r.pick(&["1", "2", "4"]).to_string()]);
    let env = match r.below(4) {
        0 => Vec::new(),
        _ => vec![("MMBT_CHUNK_BYTES", r.pick(&["1", "13", "64", "300", "2000"]).to_string())],
    };
    Case { files, mmbt: m, bedtools: b, refusals, env }
}
