//! Long differential runs of mmbt against bedtools 2.31.1, with the
//! generator of `tests/bedtools.rs`.
//!
//! `fuzz_bedtools MMBT merge|sort|intersect|sweep SEED ITERS [KEEP_DIR]` runs cases SEED ..
//! SEED+ITERS-1 in a new directory under $TMPDIR (removed at the end) and
//! prints one line of counts. A difference is printed in full, and its
//! case is copied to KEEP_DIR/fail_SEED (default: the work directory,
//! then kept). Exit 1 if any differ.
//! As an LSF array, on a frozen binary:
//!
//! ```text
//! cargo build --release --example fuzz_bedtools
//! cp target/release/mmbt target/release/examples/fuzz_bedtools target/bench/
//! bq -a 1-8 -m 2G -t 4h -J mmbt_fuzz -- bash -c \
//!   'target/bench/fuzz_bedtools target/bench/mmbt merge $((LSB_JOBINDEX * 1000000)) 20000'
//! ```

#[path = "../tests/difftest/mod.rs"]
mod difftest;

use difftest::{Agreed, Rng, bedtools, check, intersect_case, merge_case, sort_case, sweep_case};
use std::path::PathBuf;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() < 5 {
        eprintln!("usage: fuzz_bedtools MMBT merge|sort|intersect|sweep SEED ITERS [KEEP_DIR]");
        std::process::exit(2);
    }
    // cases run in their own directory: the binary's path must be absolute
    let mmbt = std::fs::canonicalize(&a[1]).expect("MMBT");
    let make = match a[2].as_str() {
        "merge" => merge_case,
        "sort" => sort_case,
        "intersect" => intersect_case,
        "sweep" => sweep_case,
        c => {
            eprintln!("unknown command {c}");
            std::process::exit(2);
        }
    };
    let seed: u64 = a[3].parse().expect("SEED");
    let iters: u64 = a[4].parse().expect("ITERS");
    let tmp = std::env::var_os("TMPDIR").map(PathBuf::from).unwrap_or_else(|| "/tmp".into());
    let root = tmp.join(format!("mmbt_fuzz_{}_{seed}", std::process::id()));
    let keep_dir = a.get(5).map(PathBuf::from).unwrap_or_else(|| root.clone());
    let Some(bt) = bedtools() else {
        eprintln!("bedtools 2.31.1 not found (set MMBT_BEDTOOLS)");
        std::process::exit(2);
    };
    let work = root.join("case");
    let (mut output, mut empty, mut failed, mut refused, mut differ) = (0u64, 0u64, 0u64, 0u64, 0u64);
    for s in seed..seed + iters {
        let case = make(&mut Rng(s));
        match check(&case, &mmbt, &bt, &work) {
            Ok(Agreed::Output(0)) => empty += 1,
            Ok(Agreed::Output(_)) => output += 1,
            Ok(Agreed::Failed) => failed += 1,
            Ok(Agreed::Refused) => refused += 1,
            Err(e) => {
                differ += 1;
                println!("seed {s}: {e}");
                let keep = keep_dir.join(format!("fail_{s}"));
                std::fs::create_dir_all(&keep).expect("keep dir");
                for f in std::fs::read_dir(&work).expect("case dir").flatten() {
                    std::fs::copy(f.path(), keep.join(f.file_name())).expect("copy case");
                }
                println!("  kept in {}", keep.display());
            }
        }
    }
    let _ = std::fs::remove_dir_all(&work);
    if keep_dir != root || differ == 0 {
        let _ = std::fs::remove_dir_all(&root);
    }
    println!(
        "{} seeds {seed}..{}: {iters} cases, {output} same output, {empty} both empty, {failed} both failed, {refused} refused as allowed, {differ} differ",
        a[2],
        seed + iters - 1
    );
    std::process::exit(i32::from(differ > 0));
}
