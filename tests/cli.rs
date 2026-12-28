//! The mmbt command as a user runs it: stdout carries only the data, the
//! run log (mmio) goes to stderr, and the exit status says how it went.

use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

const BIN: &str = env!("CARGO_BIN_EXE_mmbt");
const VERSION: &str = env!("CARGO_PKG_VERSION");

/// A directory of its own for each test, with `a.bed` and `b.bed`.
fn dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join("cli").join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).expect("test dir");
    std::fs::write(d.join("a.bed"), "chr1\t20\t30\tx\t5\nchr1\t0\t10\ty\t7\nchr2\t5\t9\tz\tfoo\n").expect("a.bed");
    std::fs::write(d.join("b.bed"), "chr1\t5\t25\nchr2\t0\t6\n").expect("b.bed");
    d
}

/// Runs mmbt in `d` with `env` (and none of the caller's MM_ settings).
fn mmbt(d: &Path, args: &[&str], env: &[(&str, &str)]) -> Output {
    let mut c = Command::new(BIN);
    c.args(args).current_dir(d);
    for k in ["MM_LOG", "MM_PROGRESS", "MM_PROGRESS_EVERY", "MM_NO_PROVENANCE"] {
        c.env_remove(k);
    }
    c.envs(env.iter().copied()).output().expect("run mmbt")
}

fn text(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

#[test]
fn stdout_is_only_the_data() {
    let d = dir("stdout");
    let want = "chr1\t0\t10\ty\t7\nchr1\t20\t30\tx\t5\nchr2\t5\t9\tz\tfoo\n";
    for (args, env) in [
        (vec!["sort", "a.bed"], vec![]),
        (vec!["sort", "a.bed", "-q"], vec![]),
        (vec!["sort", "a.bed", "--verbose", "--verbose"], vec![]),
        (vec!["sort", "a.bed"], vec![("MM_LOG", "debug")]),
    ] {
        let o = mmbt(&d, &args, &env);
        assert!(o.status.success(), "{args:?}: {}", text(&o.stderr));
        assert_eq!(text(&o.stdout), want, "{args:?} {env:?}");
    }
}

#[test]
fn a_run_starts_and_ends_on_stderr() {
    let d = dir("start");
    let o = mmbt(&d, &["count", "a.bed", "b.bed", "-j", "2"], &[]);
    assert!(o.status.success());
    let err = text(&o.stderr);
    let lines: Vec<&str> = err.lines().collect();
    assert!(
        lines[0].starts_with(&format!("mmbt {VERSION} count · started ")) && lines[0].ends_with(" · 2 threads · a.bed (44 B), b.bed (19 B)"),
        "{err}"
    );
    assert!(lines.last().is_some_and(|l| l.starts_with("mmbt done in ") && l.contains("peak memory")), "{err}");
}

#[test]
fn quiet_runs_print_nothing() {
    let d = dir("quiet");
    for (args, env) in [
        (vec!["sort", "a.bed", "-q"], vec![]),
        (vec!["sort", "a.bed", "--quiet"], vec![]),
        (vec!["sort", "a.bed"], vec![("MM_LOG", "quiet")]),
        // the flag wins over MM_LOG
        (vec!["sort", "a.bed", "-q"], vec![("MM_LOG", "verbose")]),
    ] {
        let o = mmbt(&d, &args, &env);
        assert!(o.status.success());
        assert_eq!(text(&o.stderr), "", "{args:?} {env:?}");
    }
}

#[test]
fn errors_come_last_and_exit_1() {
    let d = dir("errors");
    for args in [vec!["count", "a.bed", "missing.bed"], vec!["count", "a.bed", "missing.bed", "-q"]] {
        let o = mmbt(&d, &args, &[]);
        assert_eq!(o.status.code(), Some(1));
        let err = text(&o.stderr);
        let lines: Vec<&str> = err.lines().collect();
        let n = lines.len();
        assert!(n >= 2 && lines[n - 2].starts_with("mmbt failed after "), "{args:?}: {err}");
        assert!(lines[n - 1].starts_with("mmbt: error: cannot open missing.bed"), "{args:?}: {err}");
    }
    // a BED error names the file and line
    std::fs::write(d.join("bad.bed"), "chr1\t5\t9\nchr1\tfive\t9\n").expect("bad.bed");
    let o = mmbt(&d, &["sort", "bad.bed", "-q"], &[]);
    assert_eq!(o.status.code(), Some(1));
    assert!(text(&o.stderr).lines().last().is_some_and(|l| l.starts_with("mmbt: error: bad.bed:2: ")), "{}", text(&o.stderr));
}

#[test]
fn warnings_go_through_the_log() {
    let d = dir("warn");
    std::fs::write(d.join("s.bed"), "chr1\t0\t10\ty\t7\nchr1\t20\t30\tx\tfoo\n").expect("s.bed");
    let o = mmbt(&d, &["merge", "s.bed", "-c", "5", "-o", "sum", "-q"], &[]);
    assert!(o.status.success());
    assert_eq!(text(&o.stdout), "chr1\t0\t10\t7\nchr1\t20\t30\t.\n");
    assert_eq!(
        text(&o.stderr),
        "mmbt: warning: a numeric operation met the non-numeric value \"foo\" and printed . for its interval, as bedtools does\n"
    );
}

#[test]
fn verbose_adds_details() {
    let d = dir("verbose");
    let o = mmbt(&d, &["join", "a.bed", "b.bed", "--verbose"], &[]);
    let err = text(&o.stderr);
    for want in ["read b.bed: 2 records (19 B)", "read a.bed: 3 records (44 B)", "indexed 2 records of b.bed"] {
        assert!(err.contains(want), "{want}: {err}");
    }
    // the same with --sorted, which streams
    let o = mmbt(&d, &["sort", "a.bed", "-q", "--output", "as.bed"], &[]);
    assert!(o.status.success());
    for j in ["1", "3"] {
        let o = mmbt(&d, &["join", "as.bed", "b.bed", "--sorted", "--verbose", "-j", j], &[]);
        let err = text(&o.stderr);
        assert!(err.contains("read b.bed: 2 records") && err.contains("read as.bed: 3 records"), "{err}");
    }
    // filter's -v is --invert, as bedtools' -v, not --verbose
    let o = mmbt(&d, &["filter", "a.bed", "b.bed", "-v", "-q"], &[]);
    assert!(o.status.success());
    assert_eq!(text(&o.stdout), "");
    assert_eq!(text(&o.stderr), "");
}

#[test]
fn a_file_written_is_a_step() {
    let d = dir("wrote");
    let o = mmbt(&d, &["sort", "a.bed", "--output", "s.bed"], &[]);
    assert!(o.status.success());
    assert!(text(&o.stderr).contains("] wrote s.bed (44 B)\n"), "{}", text(&o.stderr));
}

#[test]
fn the_log_file_has_everything() {
    let d = dir("logfile");
    let o = mmbt(&d, &["join", "a.bed", "b.bed", "-q", "--log", "run.log"], &[]);
    assert!(o.status.success());
    assert_eq!(text(&o.stderr), "");
    let log = std::fs::read_to_string(d.join("run.log")).expect("run.log");
    let lines: Vec<&str> = log.lines().collect();
    assert!(lines[0].starts_with("#mm {\"tool\":\"mmbt\",\"version\":\""), "{log}");
    assert!(log.contains("read a.bed: 3 records") && lines.last().is_some_and(|l| l.contains("mmbt done in ")), "{log}");
    // without the provenance record
    let o = mmbt(&d, &["join", "a.bed", "b.bed", "-q", "--log", "run2.log"], &[("MM_NO_PROVENANCE", "1")]);
    assert!(o.status.success());
    let log = std::fs::read_to_string(d.join("run2.log")).expect("run2.log");
    assert!(!log.starts_with("#mm"), "{log}");
}

#[test]
fn the_log_file_is_never_an_input_or_the_output() {
    let d = dir("logguard");
    let before = std::fs::read(d.join("a.bed")).expect("a.bed");
    let o = mmbt(&d, &["sort", "a.bed", "--log", "a.bed"], &[]);
    assert_eq!(o.status.code(), Some(2));
    assert_eq!(text(&o.stderr), "mmbt: error: --log a.bed is an input: give the run log a file of its own\n");
    let o = mmbt(&d, &["count", "b.bed", "./a.bed", "--log", "a.bed"], &[]);
    assert_eq!(o.status.code(), Some(2));
    assert_eq!(std::fs::read(d.join("a.bed")).expect("a.bed"), before);
    let o = mmbt(&d, &["sort", "a.bed", "--output", "s.bed", "--log", "s.bed"], &[]);
    assert_eq!(o.status.code(), Some(2));
    assert_eq!(text(&o.stderr), "mmbt: error: --log s.bed is the output: give the run log a file of its own\n");
}

#[test]
fn bedtools_lines_are_answered_before_the_log_starts() {
    let d = dir("hint");
    let o = mmbt(&d, &["intersect", "-a", "a.bed", "-b", "b.bed", "-wa", "-wb"], &[]);
    assert_eq!(o.status.code(), Some(2));
    let err = text(&o.stderr);
    assert!(err.starts_with("mmbt: `-a`, `-b`, `-wa` and `-wb` are bedtools' syntax"), "{err}");
    assert!(err.contains("    mmbt join a.bed b.bed\n"), "{err}");
}

#[test]
fn a_closed_pipe_ends_the_run_quietly() {
    let d = dir("pipe");
    let mut big = String::new();
    for i in 0..300_000u64 {
        big.push_str(&format!("chr1\t{i}\t{}\n", i + 5));
    }
    std::fs::write(d.join("big.bed"), big).expect("big.bed");
    let mut child = Command::new(BIN)
        .args(["sort", "big.bed", "-q", "-j", "2"])
        .current_dir(&d)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn");
    let mut first = [0u8; 100];
    child.stdout.take().expect("stdout").read_exact(&mut first).expect("some output");
    // stdout closed after 100 bytes, as `| head -c 100` does
    let mut err = String::new();
    child.stderr.take().expect("stderr").read_to_string(&mut err).expect("stderr");
    let status = child.wait().expect("wait");
    assert!(status.success(), "{status:?}: {err}");
    assert_eq!(err, "");
}

#[test]
fn index_then_query() {
    let d = dir("tabix");
    assert!(mmbt(&d, &["sort", "a.bed", "--output", "a.bed.gz"], &[]).status.success());
    let o = mmbt(&d, &["index", "a.bed.gz"], &[]);
    assert!(o.status.success(), "{}", text(&o.stderr));
    assert!(text(&o.stderr).contains("wrote a.bed.gz.tbi"), "{}", text(&o.stderr));
    assert!(d.join("a.bed.gz.tbi").exists());
    // an index is not replaced unless asked
    let o = mmbt(&d, &["index", "a.bed.gz"], &[]);
    assert_eq!(o.status.code(), Some(1));
    assert!(text(&o.stderr).contains("--force"), "{}", text(&o.stderr));
    assert!(mmbt(&d, &["index", "a.bed.gz", "--force", "--csi"], &[]).status.success());
    assert!(d.join("a.bed.gz.csi").exists());

    let o = mmbt(&d, &["query", "a.bed.gz", "chr1:1-15", "chr2"], &[]);
    assert!(o.status.success(), "{}", text(&o.stderr));
    assert_eq!(text(&o.stdout), "chr1\t0\t10\ty\t7\nchr2\t5\t9\tz\tfoo\n");
    // b.bed's lines as regions, in its order: chr1 5-25, chr2 0-6
    let o = mmbt(&d, &["query", "a.bed.gz", "--regions", "b.bed"], &[]);
    assert_eq!(text(&o.stdout), "chr1\t0\t10\ty\t7\nchr1\t20\t30\tx\t5\nchr2\t5\t9\tz\tfoo\n");
    let o = mmbt(&d, &["query", "a.bed.gz", "--list"], &[]);
    assert_eq!(text(&o.stdout), "chr1\nchr2\n");
    // a region tabix passes over is passed over, with a warning
    let o = mmbt(&d, &["query", "a.bed.gz", "chr3:1-10", "chr1:21"], &[]);
    assert!(o.status.success());
    assert_eq!(text(&o.stdout), "chr1\t20\t30\tx\t5\n");
    assert!(text(&o.stderr).contains("chr3 is not in the index"), "{}", text(&o.stderr));
}

#[test]
fn index_and_query_say_what_is_missing() {
    let d = dir("tabix_errors");
    // not BGZF: says how to make it
    let o = mmbt(&d, &["index", "a.bed"], &[]);
    assert_eq!(o.status.code(), Some(1));
    assert!(text(&o.stderr).contains("mmbt sort"), "{}", text(&o.stderr));
    // not sorted: says how to sort it
    std::fs::write(d.join("u.bed.gz"), bgzf(b"chr1\t50\t60\nchr1\t5\t9\n")).unwrap();
    let o = mmbt(&d, &["index", "u.bed.gz"], &[]);
    assert_eq!(o.status.code(), Some(1));
    assert!(text(&o.stderr).contains("not sorted"), "{}", text(&o.stderr));
    assert!(text(&o.stderr).contains("mmbt sort"), "{}", text(&o.stderr));
    assert!(!d.join("u.bed.gz.tbi").exists());
    // no index: says how to make one
    assert!(mmbt(&d, &["sort", "a.bed", "--output", "a.bed.gz"], &[]).status.success());
    let o = mmbt(&d, &["query", "a.bed.gz", "chr1"], &[]);
    assert_eq!(o.status.code(), Some(1));
    assert!(text(&o.stderr).contains("mmbt index a.bed.gz"), "{}", text(&o.stderr));
}

#[test]
fn vcf_index_then_query() {
    let d = dir("tabix_vcf");
    let head = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000000>\n##contig=<ID=chr2,length=5000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let recs = [
        "chr1\t100\tsnp\tC\tT\t50\tPASS\tDP=5",
        "chr1\t300\tdel\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=50000",
        "chr1\t400\tbad\tNA\t<DEL>\t.\tPASS\tEND=10",
        "chr2\t123\tbnd\tN\tN[chr1:500[\t.\tPASS\tSVTYPE=BND",
    ];
    let vcf = format!("{head}{}\n", recs.join("\n"));
    // not named .vcf.gz: VCF from its first line, as tabix tells
    std::fs::write(d.join("calls.gz"), bgzf(vcf.as_bytes())).unwrap();
    let o = mmbt(&d, &["index", "calls.gz", "--verbose"], &[]);
    assert!(o.status.success(), "{}", text(&o.stderr));
    let err = text(&o.stderr);
    assert!(err.contains("4 VCF records on 2 sequences"), "{err}");
    // END before POS: ignored, with a warning, as tabix does
    assert!(err.contains("INFO/END at or before their POS (the first is line 7)"), "{err}");
    // the deletion is found by its END, the bad END reaches POS plus REF
    let o = mmbt(&d, &["query", "calls.gz", "chr1:10000-20000", "chr1:401-401"], &[]);
    assert!(o.status.success(), "{}", text(&o.stderr));
    assert_eq!(text(&o.stdout), format!("{}\n{}\n{}\n", recs[1], recs[1], recs[2]));
    let o = mmbt(&d, &["query", "calls.gz", "--header", "chr2"], &[]);
    assert_eq!(text(&o.stdout), format!("{head}{}\n", recs[3]));
    // a CSI's levels come from the longest ##contig length: 6 for 1 Mb,
    // where BED (no lengths, so 100 Gb assumed) gets 8
    assert!(mmbt(&d, &["index", "calls.gz", "--csi"], &[]).status.success());
    let idx = mmbt::tabix::Index::read(d.join("calls.gz.csi")).unwrap();
    assert_eq!((idx.min_shift, idx.depth), (14, 6));
    assert_eq!(idx.conf, mmbt::tabix::Conf::VCF);
    // not sorted: says how to sort a VCF
    let vcf = format!("{head}{}\n{}\n", recs[1], recs[0]);
    std::fs::write(d.join("u.vcf.gz"), bgzf(vcf.as_bytes())).unwrap();
    let o = mmbt(&d, &["index", "u.vcf.gz"], &[]);
    assert_eq!(o.status.code(), Some(1));
    assert!(text(&o.stderr).contains("bcftools sort"), "{}", text(&o.stderr));
    // a ##contig length needing more CSI levels than htslib can count
    let vcf = format!("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1099511627776>\n{}\n", recs[0]);
    std::fs::write(d.join("long.vcf.gz"), bgzf(vcf.as_bytes())).unwrap();
    let o = mmbt(&d, &["index", "long.vcf.gz", "--csi", "--min-shift", "10"], &[]);
    assert_eq!(o.status.code(), Some(1));
    assert!(text(&o.stderr).contains("larger --min-shift"), "{}", text(&o.stderr));
    assert!(mmbt(&d, &["index", "long.vcf.gz", "--csi"], &[]).status.success());
}

/// `data` as one BGZF block and the end-of-file block.
fn bgzf(data: &[u8]) -> Vec<u8> {
    let mut c = libdeflater::Compressor::new(libdeflater::CompressionLvl::default());
    let mut out = Vec::new();
    for p in [data, b""] {
        let mut z = vec![0u8; c.deflate_compress_bound(p.len())];
        let n = c.deflate_compress(p, &mut z).unwrap();
        out.extend_from_slice(&[31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, b'B', b'C', 2, 0]);
        out.extend_from_slice(&((n + 25) as u16).to_le_bytes());
        out.extend_from_slice(&z[..n]);
        let mut crc = libdeflater::Crc::new();
        crc.update(p);
        out.extend_from_slice(&crc.sum().to_le_bytes());
        out.extend_from_slice(&(p.len() as u32).to_le_bytes());
    }
    out
}
