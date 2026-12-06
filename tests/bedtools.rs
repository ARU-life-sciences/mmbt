//! mmbt against bedtools 2.31.1 on seeded random inputs (see
//! `tests/difftest/mod.rs`). Skips, with a message, when bedtools 2.31.1
//! is not found (`MMBT_BEDTOOLS` names it). `MMBT_DIFF_CASES` sets the
//! number of cases per command (default 300); longer runs go through
//! `examples/fuzz_bedtools.rs`.

mod difftest;

use difftest::{Agreed, Case, Rng, bedtools, check, merge_case, sort_case};
use std::path::{Path, PathBuf};

fn cases() -> u64 {
    std::env::var("MMBT_DIFF_CASES").ok().and_then(|v| v.parse().ok()).unwrap_or(300)
}

fn run(name: &str, seed: u64, make: fn(&mut Rng) -> Case) {
    let Some(bt) = bedtools() else {
        eprintln!("skipped: bedtools 2.31.1 not found (set MMBT_BEDTOOLS)");
        return;
    };
    let mmbt = Path::new(env!("CARGO_BIN_EXE_mmbt"));
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("diff_{name}"));
    let n = cases();
    let mut fails = Vec::new();
    let (mut output, mut empty, mut failed) = (0, 0, 0);
    for i in 0..n {
        let mut r = Rng(seed + i);
        let case = make(&mut r);
        match check(&case, mmbt, &bt, &dir) {
            Ok(Agreed::Output(0)) => empty += 1,
            Ok(Agreed::Output(_)) => output += 1,
            Ok(Agreed::Failed) => failed += 1,
            Err(e) => {
                fails.push(format!("seed {}: {e}", seed + i));
                if fails.len() == 5 {
                    break;
                }
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    eprintln!("{name}: {n} cases: {output} same output, {empty} both empty, {failed} both failed, {} differ", fails.len());
    assert!(fails.is_empty(), "{} of {n} {name} cases differ:\n{}", fails.len(), fails.join("\n"));
    // the generator must mostly make inputs bedtools accepts
    assert!(output * 10 >= n as usize * 7, "only {output} of {n} {name} cases compared output");
}

#[test]
fn merge_matches_bedtools() {
    run("merge", 1_000_000, merge_case);
}

#[test]
fn sort_matches_bedtools() {
    run("sort", 2_000_000, sort_case);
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
        Case { files: vec![("in.bed".into(), text.as_bytes().to_vec())], mmbt: m, bedtools: b }
    };
    let sort = |text: &str| Case {
        files: vec![("in.bed".into(), text.as_bytes().to_vec())],
        mmbt: s(&["sort", "in.bed"]),
        bedtools: s(&["sort", "-i", "in.bed"]),
    };
    let cases = [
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
    ];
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
    let _ = std::fs::remove_dir_all(&dir);
}
