//! Robustness and consistency fuzzing for the BED parser. Random BED-like
//! texts, then mutated: bytes flipped, inserted, deleted, lines cut,
//! separators doubled, numbers made huge. Each must parse without a panic
//! or hang, and give the same records or the same error (line and kind)
//! in 1 part as in 2, 3 and 7 parts.
//!
//! Build with the `fuzz` profile (release speed, panics unwind so they can
//! be caught and counted, overflow checks and debug assertions on):
//!
//! ```text
//! cargo build --profile fuzz --example fuzz_parse
//! target/fuzz/examples/fuzz_parse SEED ITERS [REPRO_DIR]
//! ```
//!
//! A failing case is written to REPRO_DIR (default `repro/parse`) as
//! `s<seed>_<iter>.bed` with a line in `failures.log`. A case running over
//! 30 s is reported as a hang (exit 3). Exit 0 if clean, 1 on any failure.

use mmbt::Chroms;
use mmbt::parse::bed::{BedOpts, ParseError, Parsed, parse_in_parts};
use std::panic::{self, AssertUnwindSafe};
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;
use std::time::{Duration, Instant};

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
}

const NUMBERS: [&str; 12] = [
    "0", "1", "00", "007", "4294967295", "4294967296", "9223372036854775807",
    "9223372036854775808", "18446744073709551615", "99999999999999999999", "-1", "+1",
];

/// A BED-like text of up to a few hundred lines.
fn text(r: &mut Rng) -> Vec<u8> {
    let cols = [3, 4, 6, 12][r.below(4) as usize];
    // half the texts use only good numbers (some odd but valid)
    let dirty = r.below(2) == 0;
    let pool: &[&str] = if dirty { &NUMBERS } else { &NUMBERS[..6] };
    let mut t = Vec::new();
    for _ in 0..r.below(300) {
        match r.below(30) {
            0 => t.extend_from_slice(b"#comment\n"),
            1 => t.extend_from_slice(b"track name=x\n"),
            2 => t.push(b'\n'),
            _ => {}
        }
        let pick = |r: &mut Rng| pool[r.below(pool.len() as u64) as usize].to_string();
        let s = if r.below(200) == 0 { pick(r) } else { r.below(1 << 30).to_string() };
        // in a clean text the end is always at or after the start
        let e = if dirty && r.below(200) == 0 { pick(r) } else { s.parse::<u64>().unwrap_or(0).saturating_add(r.below(1000)).to_string() };
        t.extend_from_slice(format!("chr{}\t{s}\t{e}", r.below(5)).as_bytes());
        for i in 3..cols {
            t.push(b'\t');
            t.extend_from_slice(if i == 5 { &b"+-.x"[r.below(4) as usize..][..1] } else { b"f" });
        }
        t.extend_from_slice(if r.below(10) == 0 { b"\r\n" } else { b"\n" });
    }
    t
}

/// Damages `t` a few times.
fn mutate(r: &mut Rng, t: &mut Vec<u8>) {
    for _ in 0..r.below(6) {
        let at = r.below(t.len() as u64 + 1) as usize;
        match r.below(8) {
            0 if at < t.len() => t[at] = (r.next() & 0xff) as u8,
            1 => t.insert(at, [b'\t', b'\n', b'\r', b' ', 0, b'#'][r.below(6) as usize]),
            2 if at < t.len() => {
                t.remove(at);
            }
            3 => t.truncate(at),
            4 => {
                let n = r.below(3000) as usize;
                t.splice(at..at, std::iter::repeat_n(b'9', n));
            }
            5 => {
                // a whole line copied elsewhere
                let a = r.below(t.len() as u64 + 1) as usize;
                let line: Vec<u8> = t[a..].iter().take_while(|&&b| b != b'\n').copied().collect();
                t.splice(at..at, line);
            }
            6 => {
                t.splice(at..at, *b"\t\t");
            }
            _ => {}
        }
    }
}

type Outcome = Result<(Vec<(Vec<u8>, mmbt::Rec)>, usize, Vec<(usize, usize)>), ParseError>;

fn run(t: &[u8], strand: bool, k: usize) -> Outcome {
    let mut c = Chroms::new();
    let p: Parsed = parse_in_parts(t, &mut c, BedOpts { strand, ..BedOpts::default() }, k)?;
    let recs = p.recs.iter().map(|r| (c.name(r.chrom).to_vec(), *r)).collect();
    Ok((recs, p.ncols, p.header))
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let seed: u64 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(1);
    let iters: u64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(10_000);
    let repro = PathBuf::from(args.get(3).map_or("repro/parse", |s| s.as_str()));

    // watchdog: a case that runs for 30 s is a hang
    let started = Arc::new(AtomicU64::new(0));
    let cur = Arc::new(AtomicU64::new(0));
    {
        let (started, cur) = (started.clone(), cur.clone());
        std::thread::spawn(move || {
            let t0 = Instant::now();
            loop {
                std::thread::sleep(Duration::from_secs(1));
                let s = started.load(Ordering::Relaxed);
                if s > 0 && t0.elapsed().as_secs() > s + 30 {
                    eprintln!("hang: seed {seed} iter {}", cur.load(Ordering::Relaxed));
                    std::process::exit(3);
                }
            }
        });
    }
    let t0 = Instant::now();
    let mut r = Rng(seed);
    let (mut failures, mut ok) = (0u64, 0u64);
    for i in 0..iters {
        let mut t = text(&mut r);
        if r.below(2) == 0 {
            mutate(&mut r, &mut t);
        }
        let strand = r.below(2) == 0;
        cur.store(i, Ordering::Relaxed);
        started.store(t0.elapsed().as_secs().max(1), Ordering::Relaxed);
        // panics inside a case are caught and counted, not printed
        let hook = panic::take_hook();
        panic::set_hook(Box::new(|_| {}));
        let res = panic::catch_unwind(AssertUnwindSafe(|| {
            let one = run(&t, strand, 1);
            for k in [2, 3, 7] {
                let other = run(&t, strand, k);
                if other != one {
                    return Err(format!("{k} parts differ from 1: {:?} vs {:?}", other.as_ref().err(), one.as_ref().err()));
                }
            }
            Ok(one.is_ok())
        }));
        panic::set_hook(hook);
        let why = match res {
            Ok(Ok(parsed)) => {
                ok += parsed as u64;
                continue;
            }
            Ok(Err(why)) => why,
            Err(p) => format!(
                "panic: {}",
                p.downcast_ref::<String>().cloned().or_else(|| p.downcast_ref::<&str>().map(|s| s.to_string())).unwrap_or_default()
            ),
        };
        failures += 1;
        let _ = std::fs::create_dir_all(&repro);
        let f = repro.join(format!("s{seed}_{i}.bed"));
        let _ = std::fs::write(&f, &t);
        use std::io::Write;
        if let Ok(mut log) = std::fs::OpenOptions::new().create(true).append(true).open(repro.join("failures.log")) {
            let _ = writeln!(log, "{}\tstrand={strand}\t{why}", f.display());
        }
        eprintln!("FAIL seed {seed} iter {i}: {why}");
    }
    println!(
        "seed {seed}: {iters} cases, {ok} parsed, {} errors, {failures} failures, {:.1} s",
        iters - ok - failures,
        t0.elapsed().as_secs_f64()
    );
    std::process::exit(if failures > 0 { 1 } else { 0 });
}
