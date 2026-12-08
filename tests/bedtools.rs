//! mmbt against bedtools 2.31.1 on seeded random inputs (see
//! `tests/difftest/mod.rs`). Skips, with a message, when bedtools 2.31.1
//! is not found (`MMBT_BEDTOOLS` names it). `MMBT_DIFF_CASES` sets the
//! number of cases per command (default 300); longer runs go through
//! `examples/fuzz_bedtools.rs`.

mod difftest;

use difftest::{Agreed, Case, INTERSECT_MODES, Rng, bedtools, check, intersect_case, merge_case, sort_case, sweep_case};
use std::path::{Path, PathBuf};

fn cases() -> u64 {
    std::env::var("MMBT_DIFF_CASES").ok().and_then(|v| v.parse().ok()).unwrap_or(300)
}

/// Runs `cases()` cases from `make`; at least `min_output` percent must
/// compare a non-empty output (a check on the generator).
fn run(name: &str, seed: u64, make: fn(&mut Rng) -> Case, min_output: usize) {
    let Some(bt) = bedtools() else {
        eprintln!("skipped: bedtools 2.31.1 not found (set MMBT_BEDTOOLS)");
        return;
    };
    let mmbt = Path::new(env!("CARGO_BIN_EXE_mmbt"));
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("diff_{name}"));
    let n = cases();
    let mut fails = Vec::new();
    let (mut output, mut empty, mut failed, mut refused) = (0, 0, 0, 0);
    for i in 0..n {
        let mut r = Rng(seed + i);
        let case = make(&mut r);
        match check(&case, mmbt, &bt, &dir) {
            Ok(Agreed::Output(0)) => empty += 1,
            Ok(Agreed::Output(_)) => output += 1,
            Ok(Agreed::Failed) => failed += 1,
            Ok(Agreed::Refused) => refused += 1,
            Err(e) => {
                fails.push(format!("seed {}: {e}", seed + i));
                if fails.len() == 5 {
                    break;
                }
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    eprintln!(
        "{name}: {n} cases: {output} same output, {empty} both empty, {failed} both failed, {refused} refused by mmbt as allowed, {} differ",
        fails.len()
    );
    assert!(fails.is_empty(), "{} of {n} {name} cases differ:\n{}", fails.len(), fails.join("\n"));
    // the generator must mostly make inputs bedtools accepts
    assert!(output * 100 >= n as usize * min_output, "only {output} of {n} {name} cases compared output");
}

/// The cases, and each `--sorted` case again read as a stream of one-byte
/// chunks (a line each) on one thread and on three.
fn with_streams(cases: impl IntoIterator<Item = Case>) -> Vec<Case> {
    let mut all = Vec::new();
    for c in cases {
        if c.mmbt.iter().any(|a| a == "--sorted") {
            for j in ["1", "3"] {
                let mut v = Case {
                    files: c.files.clone(),
                    mmbt: c.mmbt.clone(),
                    bedtools: c.bedtools.clone(),
                    refusals: c.refusals.clone(),
                    env: vec![("MMBT_CHUNK_BYTES", "1".to_string())],
                };
                v.mmbt.extend(["-j".to_string(), j.to_string()]);
                all.push(v);
            }
        }
        all.push(c);
    }
    all
}

#[test]
fn merge_matches_bedtools() {
    run("merge", 1_000_000, merge_case, 70);
}

#[test]
fn sort_matches_bedtools() {
    run("sort", 2_000_000, sort_case, 70);
}

#[test]
fn intersect_matches_bedtools() {
    run("intersect", 3_000_000, intersect_case, 70);
}

#[test]
fn sweep_matches_bedtools() {
    // bedtools rightly fails on more of these (order errors)
    run("sweep", 4_000_000, sweep_case, 55);
}

/// Hand-picked inputs: each was a difference once, or is a rule worth
/// pinning down.
#[test]
fn fixed_cases_match_bedtools() {
    let Some(bt) = bedtools() else {
        eprintln!("skipped: bedtools 2.31.1 not found (set MMBT_BEDTOOLS)");
        return;
    };
    let mmbt = Path::new(env!("CARGO_BIN_EXE_mmbt"));
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("diff_fixed");
    let s = |v: &[&str]| v.iter().map(|x| x.to_string()).collect::<Vec<_>>();
    let merge = |text: &str, extra: &[&str]| {
        let mut m = s(&["merge", "in.bed"]);
        let mut b = s(&["merge", "-i", "in.bed"]);
        for x in extra {
            let (mx, bx) = match *x {
                "-header" => ("--header", "-header"),
                "-delim" => ("--delim", "-delim"),
                "-prec" => ("--prec", "-prec"),
                x => (x, x),
            };
            m.push(mx.into());
            b.push(bx.into());
        }
        Case { files: vec![("in.bed".into(), text.as_bytes().to_vec())], mmbt: m, bedtools: b, refusals: Vec::new(), env: Vec::new() }
    };
    let sort = |text: &str| Case {
        files: vec![("in.bed".into(), text.as_bytes().to_vec())],
        mmbt: s(&["sort", "in.bed"]),
        bedtools: s(&["sort", "-i", "in.bed"]),
        refusals: Vec::new(),
        env: Vec::new(),
    };
    // A against B in one output mode (an index into INTERSECT_MODES),
    // with more options for both
    let ix = |a: &str, b: &str, mode: usize, extra: &[&str]| {
        let (mm, bm) = INTERSECT_MODES[mode];
        let mut m = s(mm);
        m.extend(s(&["a.bed", "b.bed"]));
        let mut bt = s(&["intersect", "-a", "a.bed", "-b", "b.bed"]);
        bt.extend(s(bm));
        for x in extra {
            let (mx, bx) = match *x {
                "-header" => ("--header", "-header"),
                "-sortout" => ("--sort-hits", "-sortout"),
                "-sorted" => ("--sorted", "-sorted"),
                x => (x, x),
            };
            m.push(mx.into());
            bt.push(bx.into());
        }
        Case { files: vec![("a.bed".into(), a.as_bytes().to_vec()), ("b.bed".into(), b.as_bytes().to_vec())], mmbt: m, bedtools: bt, refusals: Vec::new(), env: Vec::new() }
    };
    let mut cases = vec![
        // zero-length records widen by a base each side
        merge("c\t5\t5\nc\t6\t8\nc\t10\t10\n", &[]),
        merge("c\t5\t5\nc\t6\t8\nc\t10\t10\n", &["-d", "-1"]),
        merge("c\t0\t0\nc\t0\t1\n", &[]),
        // a blank line ends the interval being built
        merge("c\t1\t5\nc\t2\t6\nc\t3\t7\nc\t4\t8\nc\t5\t9\nc\t6\t10\n\nc\t7\t11\n", &[]),
        // headers: "chr 1" is one, "chr\t1" never is
        merge("# x\nchr 1\nc\t1\t5\nc\t4\t9\n", &["-header"]),
        merge("browser\nc\t1\t5\n", &["-header"]),
        // stranded merges keep bedtools' order of output
        merge("c\t1\t10\ta\t0\t+\nc\t2\t3\tb\t0\t-\nc\t5\t20\tc\t0\t+\nc\t6\t8\td\t0\t-\nc\t30\t40\te\t0\t.\n", &["-s", "-c", "4", "-o", "collapse"]),
        merge("c\t1\t10\ta\t0\t+\nc\t2\t3\tb\t0\t-\nc\t5\t20\tc\t0\t+\n", &["-S", "-", "-c", "2,4", "-o", "collapse"]),
        // the first record decides whether there are strands
        merge("c\t1\t10\ta\t0\tx\nc\t2\t3\tb\t0\t-\n", &["-s"]),
        // numbers
        merge("c\t1\t10\ta\t1\nc\t2\t3\tb\t2\nc\t2\t3\tb\t2\n", &["-c", "5", "-o", "mean,stdev,sstdev,median"]),
        merge("c\t1\t10\ta\t1.5e3\nc\t2\t3\tb\tx\n", &["-c", "5", "-o", "sum,min,max"]),
        merge("c\t1\t10\ta\t1\nc\t2\t3\tb\t2\n", &["-c", "5", "-o", "mean", "-prec", "3"]),
        // fuzz seed 103019738: the reference build fuses the stdev sum into
        // an FMA (84.3023658558222; unfused: ...221)
        merge("c\t1\t10\ta\t101\nc\t2\t10\tb\t20\nc\t3\t10\tc\t225\n", &["-c", "5", "-o", "stdev,sstdev", "-prec", "15"]),
        merge("c\t1\t10\ta\t1\nc\t2\t3\tb\t2\n", &["-c", "4,5", "-o", "collapse", "-delim", "|"]),
        // leading zeros and e-notation print as numbers
        merge("c\t01\t0020\nc\t1e3\t2e3\n", &[]),
        // the sort check takes the starts as written, not widened
        merge("c\t5\t5\nc\t4\t9\n", &[]),
        merge("c\t4\t9\nc\t5\t5\nc\t4\t6\n", &[]),
        merge("a\t1\t5\nb\t1\t5\n\na\t2\t3\n", &["-s"]),
        // CRLF
        merge("c\t1\t5\r\nc\t3\t9\r\n", &["-c", "3", "-o", "collapse"]),
        sort("c\t5\t9\nb\t1\t2\nc\t5\t7\nc\t1\t3\n"),
        sort("c\t01\t5\nc\t1\t3\n"),
        sort("#h\nc\t5\t9\r\nb\t1\t2\r\n"),
        sort("c\t5\t9\n\nc\t1\t2\n\r\n"),
        // B records in three bin levels: bedtools reports the finest first
        ix("c\t0\t200000\n", "c\t0\t150000\tbig\nc\t16380\t16390\tacross\nc\t100000\t100001\tsmall\nc\t5\t6\tsmall2\n", 2, &[]),
        ix("c\t0\t200000\n", "c\t0\t150000\tbig\nc\t16380\t16390\tacross\nc\t100000\t100001\tsmall\nc\t5\t6\tsmall2\n", 2, &["-sortout"]),
        // -f is a float: 1/3 as a float equals 0.33333334 as a float
        ix("c\t0\t3\n", "c\t2\t10\n", 1, &["-f", "0.33333334"]),
        ix("c\t0\t3\n", "c\t2\t10\n", 1, &["-f", "0.3333334"]),
        ix("c\t0\t10\n", "c\t0\t4\n", 1, &["-f", "0.5", "-F", "1.0", "-e"]),
        ix("c\t0\t10\n", "c\t0\t6\n", 1, &["-f", "0.5", "-r"]),
        // strands: BED3 and BED4 may be stranded and match nothing; BED5
        // and bedGraph may not
        ix("c\t0\t10\n", "c\t1\t5\n", 0, &["-s"]),
        ix("c\t0\t10\t+\n", "c\t1\t5\t+\n", 0, &["-s"]),
        ix("c\t0\t10\ta\t1\n", "c\t1\t5\n", 0, &["-s"]),
        ix("c\t0\t10\ta\t1\t+\n", "c\t1\t5\t2.5\n", 0, &["-S"]),
        ix("c\t0\t10\ta\t0\t+\nc\t0\t10\ta\t0\t.\n", "c\t1\t5\tb\t0\t+\nc\t2\t6\tb\t0\t-\nc\t3\t7\tb\t0\t.\n", 2, &["-s"]),
        ix("c\t0\t10\ta\t0\t+\nc\t0\t10\ta\t0\t.\n", "c\t1\t5\tb\t0\t+\nc\t2\t6\tb\t0\t-\nc\t3\t7\tb\t0\t.\n", 2, &["-S"]),
        // a BED12 file wants columns 7, 8 and 10 numeric on every line
        ix("c\t0\t10\n", "c\t1\t5\tn\t0\t+\t1\t2\t0\t1\t4,\t0,\nc\t1\t5\tn\t0\t+\t1\t2\t0\tx\t4,\t0,\n", 0, &[]),
        ix("c\t0\t10\n", "c\t1\t5\tn\t0\t+\t1\t2\t0\t1\t4,\t0,\nc\t1\t5\tn\t0\t+\t-1e3\t2\t0\t1\t4,\t0,\n", 0, &[]),
        // headers come from A, even with nothing else to print
        ix("#h1\nc\t0\t10\n", "c\t1\t5\n", 8, &["-header"]),
        ix("#h1\n", "c\t1\t5\n", 0, &["-header"]),
        // leading zeros print as numbers on both sides
        ix("c\t01\t010\n", "c\t1e0\t05\tb\n", 2, &[]),
    ];
    // zero-length records in A, in B and in both, in every mode
    for (a, b) in [("c\t5\t5\tz\n", "c\t0\t10\tb\n"), ("c\t0\t10\ta\n", "c\t5\t5\tbz\n"), ("c\t5\t5\tz\n", "c\t5\t5\tbz\n"), ("c\t4\t5\n", "c\t5\t5\tbz\n"), ("c\t6\t7\n", "c\t5\t5\tbz\n"), ("c\t0\t0\n", "c\t0\t1\n")] {
        for mode in 0..INTERSECT_MODES.len() {
            cases.push(ix(a, b, mode, &[]));
        }
    }
    // the empty B record of -loj and -wao, for each type of B file
    for b in [
        "c\t1\t2", "c\t1\t2\tn", "c\t1\t2\t3.5", "c\t1\t2\tn\t5", "c\t1\t2\tn\tx", "c\t1\t2\tn\t5\t+", "c\t1\t2\tn\t5\tq",
        "c\t1\t2\tn\t5\t+\tp", "c\t1\t2\tn\t5\t+\tp\tq\tr\ts\tt", "c\t1\t2\tn\t5\t+\t1\t2\t0\t1\t1,\t0,", "c\t1\t2\tn\t5\t.\t3", "c\t1\t2\t+\t5\t-",
    ] {
        let b = format!("{b}\n");
        cases.push(ix("x\t0\t10\ta\t1\t+\n", &b, 5, &[]));
        cases.push(ix("x\t0\t10\ta\t1\t+\n", &b, 6, &[]));
    }
    // and for an empty B file
    cases.push(ix("x\t0\t10\n", "", 5, &[]));
    cases.push(ix("x\t0\t10\n", "#only a header\n", 6, &[]));
    // -e with -f alone: records that only touch count, but only where
    // bedtools looks for them: in the bins A's own span covers (A at
    // 16384 starts bin 1 of the finest level, so B ending there in bin 0
    // is not seen)
    for b in ["c\t0\t10\tl\nc\t20\t30\tr\nc\t15\t16\tin\nc\t100\t200\tfar\n", "c\t16300\t16384\tl\nc\t16400\t16500\tr\nc\t16390\t16395\tin\n"] {
        for a in ["c\t10\t20\n", "c\t16384\t16400\n"] {
            for mode in 0..INTERSECT_MODES.len() {
                cases.push(ix(a, b, mode, &["-f", "0.5", "-e"]));
            }
        }
    }
    // the sweep (--sorted): hits come in B's order, not by bin
    let (a1, b1) = ("c\t0\t100000\n", "c\t5\t200000\tbig\nc\t5\t10\ts1\nc\t6\t7\ts2\nc\t50000\t50010\ts3\n");
    cases.push(ix(a1, b1, 2, &["-sorted"]));
    cases.push(ix(a1, b1, 2, &["-sorted", "-sortout"]));
    // the hits the sweep misses: zero-length records against ones that
    // end where they are, and records that only touch with -e
    for (a, b, extra) in [
        ("c\t10\t20\nc\t10\t10\n", "c\t9\t10\n", &[][..]),
        ("c\t5\t9\n", "c\t9\t20\nc\t9\t9\n", &[]),
        ("c\t10\t20\n", "c\t0\t10\nc\t15\t16\nc\t20\t30\n", &["-f", "0.5", "-e"]),
    ] {
        for mode in 0..INTERSECT_MODES.len() {
            if extra.is_empty() || matches!(mode, 1 | 7 | 8 | 9) {
                let mut x = vec!["-sorted"];
                x.extend(extra);
                cases.push(ix(a, b, mode, &x));
            }
        }
    }
    // order errors: a chromosome of B's that A lacks (found at the end),
    // A in neither name order nor B's
    cases.push(ix("chr2\t0\t10\nchr10\t0\t10\n", "chr2\t5\t6\nchr5\t1\t2\nchr10\t5\t6\n", 0, &["-sorted"]));
    cases.push(ix("chr2\t0\t10\nchr1\t0\t10\n", "chr1\t5\t6\n", 2, &["-sorted"]));
    cases.push(ix("c\t5\t6\nc\t1\t2\n", "c\t1\t5\n", 0, &["-sorted"]));
    // a genome file sets the order; chromosomes it lacks are errors
    let g = "chr2\t100\nchr10\t100\nchr5\t100\nchr1\t100\n";
    let with_g = |mut c: Case, g: &str| {
        c.files.push(("g.txt".into(), g.as_bytes().to_vec()));
        c
    };
    cases.push(with_g(ix("chr2\t0\t10\nchr10\t0\t10\n", "chr2\t5\t6\nchr10\t5\t6\n", 2, &["-sorted", "-g", "g.txt"]), g));
    cases.push(with_g(ix("chr10\t0\t10\nchr2\t0\t10\n", "chr2\t5\t6\n", 2, &["-sorted", "-g", "g.txt"]), g));
    cases.push(with_g(ix("chr2\t0\t10\nchrX\t0\t10\n", "chr2\t5\t6\n", 0, &["-sorted", "-g", "g.txt"]), g));
    let cases = with_streams(cases);
    let mut fails = Vec::new();
    for (i, c) in cases.iter().enumerate() {
        if let Err(e) = check(c, mmbt, &bt, &dir) {
            fails.push(format!("case {i}: {e}"));
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    assert!(fails.is_empty(), "{} of {} fixed cases differ:\n{}", fails.len(), cases.len(), fails.join("\n"));
}

/// Where mmbt accepts what bedtools refuses (DESIGN.md lists these).
#[test]
fn accepted_where_bedtools_refuses() {
    let mmbt = env!("CARGO_BIN_EXE_mmbt");
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("diff_lenient");
    std::fs::create_dir_all(&dir).unwrap();
    let f = dir.join("in.bed");
    // bedtools sort: "less than 3 columns" for a line of spaces
    std::fs::write(&f, "c\t5\t9\n  \nc\t1\t2\n\t\n").unwrap();
    let o = std::process::Command::new(mmbt).arg("sort").arg(&f).output().unwrap();
    assert!(o.status.success());
    assert_eq!(o.stdout, b"c\t1\t2\nc\t5\t9\n");
    // bedtools intersect: "illegal bin number -1" for a zero-length B
    // record at 0, which it cannot put in its bins; mmbt widens it to
    // [-1, 1) as any other
    let b = dir.join("b.bed");
    std::fs::write(&f, "c\t0\t5\n").unwrap();
    std::fs::write(&b, "c\t0\t0\tz\n").unwrap();
    let o = std::process::Command::new(mmbt).arg("join").arg(&f).arg(&b).output().unwrap();
    assert!(o.status.success());
    assert_eq!(o.stdout, b"c\t0\t5\tc\t0\t0\tz\n");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Where bedtools succeeds with a wrong answer and mmbt refuses
/// (DESIGN.md lists these): each case must be refused with its message.
/// `MMBT_STRICT=1` turns refusals into differences, so this test then
/// has nothing to check.
#[test]
fn refused_where_bedtools_is_wrong() {
    let Some(bt) = bedtools() else {
        eprintln!("skipped: bedtools 2.31.1 not found (set MMBT_BEDTOOLS)");
        return;
    };
    let mmbt = Path::new(env!("CARGO_BIN_EXE_mmbt"));
    if std::env::var_os("MMBT_STRICT").is_some_and(|v| v == "1") {
        return;
    }
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("diff_refused");
    let s = |v: &[&str]| v.iter().map(|x| x.to_string()).collect::<Vec<_>>();
    // A against B with --sorted in one output mode, with more options,
    // and a genome file if `g` is not empty
    let sx = |a: &str, b: &str, g: &str, mode: usize, extra: &[&str], refusal: &'static str| {
        let (mm, bm) = INTERSECT_MODES[mode];
        let mut m = s(mm);
        m.extend(s(&["a.bed", "b.bed", "--sorted"]));
        let mut bt = s(&["intersect", "-a", "a.bed", "-b", "b.bed"]);
        bt.extend(s(bm));
        bt.push("-sorted".into());
        let mut files = vec![("a.bed".into(), a.as_bytes().to_vec()), ("b.bed".into(), b.as_bytes().to_vec())];
        if !g.is_empty() {
            m.extend(s(&["-g", "g.txt"]));
            bt.extend(s(&["-g", "g.txt"]));
            files.push(("g.txt".into(), g.as_bytes().to_vec()));
        }
        m.extend(s(extra));
        bt.extend(s(extra));
        Case { files, mmbt: m, bedtools: bt, refusals: vec![refusal], env: Vec::new() }
    };
    let blank_a = "a blank line before this record";
    let order = "never compares the records";
    let g = "chr2\t100\nchr10\t100\nchr5\t100\nchr1\t100\n";
    let bb = "c\t1\t5\nc\t10\t20\nc\t30\t40\n";
    let cases = [
        // A's chromosomes in neither name order nor B's: bedtools runs on
        // and never compares chr1 with chr1
        sx("chr2\t0\t10\nchr1\t0\t10\n", "chr1\t5\t6\n", "", 8, &[], order),
        sx("chr2\t0\t10\nchr1\t0\t10\n", "chr1\t5\t6\n", "", 9, &[], order),
        sx("chr2\t0\t10\nchr1\t0\t10\n", "chr1\t5\t6\n", "", 5, &[], order),
        // where bedtools may be wrong, refused even when it happens to be
        // right (reading as a stream, mmbt cannot tell): bedtools passes
        // B's chr1 by name before A reaches it; nothing there overlaps
        sx("chr2\t0\t10\nchr1\t0\t10\n", "chr1\t50\t60\n", "", 8, &[], order),
        // a blank line ends A (or B) for the sweep
        sx("#h\n\nc\t0\t6\nc\t20\t25\n", bb, "", 8, &[], blank_a),
        sx("\nc\t0\t6\nc\t9\t15\n", bb, "", 0, &[], blank_a),
        sx("c\t0\t6\n\n\nc\t9\t15\nc\t29\t31\n", bb, "", 9, &[], blank_a),
        sx("c\t0\t6\nc\t9\t15\nc\t29\t31\n", "#h\n\nc\t0\t6\nc\t9\t15\n", "", 0, &[], blank_a),
        sx("c\t0\t6\nc\t9\t15\nc\t29\t31\n", "c\t1\t5\n\nc\t10\t20\n", "", 8, &[], blank_a),
        // and refused on a chromosome B has records on after its blank
        // line, though here they overlap nothing
        sx("c\t0\t6\nd\t0\t5\n", "c\t1\t5\n\nc\t50\t60\nd\t100\t200\n", "", 8, &[], blank_a),
        // with a genome file bedtools stops once A is used up, and never
        // sees that the rest of B is out of order
        sx("chr2\t0\t10\n", "chr2\t5\t6\nchr10\t5\t6\nchr10\t1\t2\n", g, 0, &[], "not sorted"),
        sx("chr2\t0\t10\nchr10\t0\t10\n", "chr2\t5\t6\nchr5\t1\t2\nchr10\t5\t6\n", g, 0, &[], "the genome file"),
        // -e with -f alone: a B record that only touches A's start is
        // freed and another printed in its place
        sx("c\t10\t20\n", "c\t0\t10\tl\nc\t15\t16\tin\n", "", 2, &["-f", "0.5", "-e"], "frees such a record"),
    ];
    let cases = with_streams(cases);
    let mut fails = Vec::new();
    for (i, c) in cases.iter().enumerate() {
        match check(c, mmbt, &bt, &dir) {
            Ok(Agreed::Refused) => {}
            Ok(other) => fails.push(format!("case {i}: not refused ({other:?}): mmbt {}", c.mmbt.join(" "))),
            Err(e) => fails.push(format!("case {i}: {e}")),
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    assert!(fails.is_empty(), "{} of {} refusal cases fail:\n{}", fails.len(), cases.len(), fails.join("\n"));
}
