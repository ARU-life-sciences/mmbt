//! Column operations (`-c COLS -o OPS`), as bedtools 2.31.1's
//! `KeyListOps` computes and prints them over a group of records.
//!
//! Every value is the column's text in the record's line (column 1 the
//! chromosome, 2 and 3 the start and end as written). Numeric operations
//! read a value with `atof` if bedtools' `isNumeric` accepts it, and as
//! NaN otherwise; a NaN result prints as `.`. Numbers print with C++
//! `setprecision(prec)` (`%.{prec}g`, default 10), except
//! `distinct_sort_num`, which uses the stream default of 6.

use crate::fmt::fmt_g;
use crate::sort::std_sort;
use anyhow::{Result, bail};
use std::collections::BTreeMap;

/// One operation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[allow(missing_docs)]
pub enum Op {
    Sum,
    Mean,
    Stdev,
    Sstdev,
    Median,
    Mode,
    Antimode,
    Min,
    Max,
    Absmin,
    Absmax,
    Count,
    Distinct,
    CountDistinct,
    DistinctOnly,
    DistinctSortNum,
    DistinctSortNumDesc,
    Collapse,
    Concat,
    Freqasc,
    Freqdesc,
    First,
    Last,
}

impl Op {
    /// The operation called `name` on the command line.
    pub fn from_name(name: &str) -> Option<Op> {
        Some(match name {
            "sum" => Op::Sum,
            "mean" => Op::Mean,
            "stdev" => Op::Stdev,
            "sstdev" => Op::Sstdev,
            "median" => Op::Median,
            "mode" => Op::Mode,
            "antimode" => Op::Antimode,
            "min" => Op::Min,
            "max" => Op::Max,
            "absmin" => Op::Absmin,
            "absmax" => Op::Absmax,
            "count" => Op::Count,
            "distinct" => Op::Distinct,
            "count_distinct" => Op::CountDistinct,
            "distinct_only" => Op::DistinctOnly,
            "distinct_sort_num" => Op::DistinctSortNum,
            "distinct_sort_num_desc" => Op::DistinctSortNumDesc,
            "collapse" => Op::Collapse,
            "concat" => Op::Concat,
            "freqasc" => Op::Freqasc,
            "freqdesc" => Op::Freqdesc,
            "first" => Op::First,
            "last" => Op::Last,
            _ => return None,
        })
    }
}

/// Columns and operations, paired as bedtools pairs them.
#[derive(Clone, Debug)]
pub struct ColOps {
    /// (1-based column, operation), in output order
    pub ops: Vec<(usize, Op)>,
    /// separator for list operations (`-delim`, default `,`)
    pub delim: Vec<u8>,
    /// significant digits for numbers (`-prec`, default 10)
    pub prec: usize,
}

impl ColOps {
    /// Pairs `cols` (comma-separated column numbers) with `ops`
    /// (comma-separated names): one column takes every operation, one
    /// operation goes to every column, otherwise they pair in order and
    /// their counts must match.
    pub fn parse(cols: &str, ops: &str, delim: &str, prec: usize) -> Result<ColOps> {
        let cs: Vec<&str> = cols.split(',').collect();
        let os: Vec<&str> = ops.split(',').collect();
        if cs.len() > 1 && os.len() > 1 && cs.len() != os.len() {
            bail!(
                "{} columns given but {} operations: give one operation for every column, one column for every operation, or as many of each",
                cs.len(),
                os.len()
            );
        }
        let n = cs.len().max(os.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let c = cs[if cs.len() > 1 { i } else { 0 }];
            let o = os[if os.len() > 1 { i } else { 0 }];
            let col: usize = match c.trim().parse() {
                Ok(v) if v >= 1 => v,
                _ => bail!("{c:?} is not a column number (they start at 1)"),
            };
            let Some(op) = Op::from_name(o) else {
                bail!("{o:?} is not an operation (see --help)");
            };
            out.push((col, op));
        }
        Ok(ColOps { ops: out, delim: delim.as_bytes().to_vec(), prec })
    }

    /// The largest column asked for.
    pub fn max_col(&self) -> usize {
        self.ops.iter().map(|&(c, _)| c).max().unwrap_or(0)
    }
}

/// bedtools' `isNumeric`: only digits, `-`, `.`, `+`, `e` and `E`, and at
/// least one digit.
pub fn is_numeric(s: &[u8]) -> bool {
    let mut digit = false;
    for &c in s {
        if c.is_ascii_digit() {
            digit = true;
        } else if !matches!(c, b'-' | b'.' | b'+' | b'e' | b'E') {
            return false;
        }
    }
    digit
}

/// C's `atof` on a string of the characters `is_numeric` allows: the
/// longest prefix that is a decimal number, 0 if none.
pub fn atof(s: &[u8]) -> f64 {
    // plain integers of up to 15 digits are exact in a double
    let (neg, digits) = match s.first() {
        Some(b'-') => (true, &s[1..]),
        Some(b'+') => (false, &s[1..]),
        _ => (false, s),
    };
    if !digits.is_empty() && digits.len() <= 15 && digits.iter().all(u8::is_ascii_digit) {
        let v = digits.iter().fold(0u64, |a, &d| a * 10 + u64::from(d - b'0')) as f64;
        return if neg { -v } else { v };
    }
    atof_slow(s)
}

#[cold]
fn atof_slow(s: &[u8]) -> f64 {
    let mut i = 0;
    if i < s.len() && matches!(s[i], b'+' | b'-') {
        i += 1;
    }
    let int = s[i..].iter().take_while(|b| b.is_ascii_digit()).count();
    i += int;
    let mut frac = 0;
    if i < s.len() && s[i] == b'.' {
        frac = s[i + 1..].iter().take_while(|b| b.is_ascii_digit()).count();
        if int + frac > 0 {
            i += 1 + frac;
        }
    }
    if int + frac == 0 {
        return 0.0;
    }
    let mut end = i;
    if i < s.len() && matches!(s[i], b'e' | b'E') {
        let mut j = i + 1;
        if j < s.len() && matches!(s[j], b'+' | b'-') {
            j += 1;
        }
        let d = s[j..].iter().take_while(|b| b.is_ascii_digit()).count();
        if d > 0 {
            end = j + d;
        }
    }
    let t = std::str::from_utf8(&s[..end]).expect("ascii");
    // Rust's parser rejects a bare trailing point ("5."), which strtod reads
    let t = t.strip_suffix('.').unwrap_or(t);
    let t = if t.contains(".e") || t.contains(".E") { t.replacen('.', "", 1) } else { t.to_string() };
    t.parse().unwrap_or(0.0)
}

/// A group's values for one column, in group order.
type Vals<'a> = [&'a [u8]];

/// The numeric value bedtools reads: NaN (and a warning) if not numeric.
fn num(v: &[u8], bad: &mut Option<Vec<u8>>) -> f64 {
    if is_numeric(v) {
        atof(v)
    } else {
        // the first one, as bedtools warns about
        if bad.is_none() {
            *bad = Some(v.to_vec());
        }
        f64::NAN
    }
}

/// Appends `x` as bedtools prints a numeric result: `.` for NaN.
fn put_num(out: &mut Vec<u8>, x: f64, prec: usize) {
    if x.is_nan() {
        out.push(b'.');
    } else {
        fmt_g(out, x, prec);
    }
}

/// Values and how often each occurs, in byte order of the values (a
/// `std::map<string, int>`).
fn freq<'a>(vals: &Vals<'a>) -> BTreeMap<&'a [u8], i32> {
    let mut m = BTreeMap::new();
    for v in vals {
        *m.entry(*v).or_insert(0) += 1;
    }
    m
}

impl ColOps {
    /// Appends the operations' results over a group, tab-separated.
    /// `field(k, col)` gives record `k`'s column `col` (1-based) for `n`
    /// records. A non-numeric value met by a numeric operation is
    /// returned, for a warning.
    pub fn put<'a>(
        &self,
        out: &mut Vec<u8>,
        n: usize,
        field: impl Fn(usize, usize) -> &'a [u8],
        vals: &mut Vec<&'a [u8]>,
    ) -> Option<Vec<u8>> {
        let mut bad = None;
        for (i, &(col, op)) in self.ops.iter().enumerate() {
            if i > 0 {
                out.push(b'\t');
            }
            vals.clear();
            vals.extend((0..n).map(|k| field(k, col)));
            self.put_one(out, op, vals, &mut bad);
        }
        bad
    }

    fn put_one(&self, out: &mut Vec<u8>, op: Op, vals: &Vals, bad: &mut Option<Vec<u8>>) {
        let prec = self.prec;
        let d = &self.delim[..];
        let count = vals.len();
        // getMean divides by (float)getCount()
        let fcount = count as f32 as f64;
        let sum = |bad: &mut Option<Vec<u8>>| vals.iter().fold(0.0, |s, v| s + num(v, bad));
        match op {
            Op::Sum => {
                let s = sum(bad);
                put_num(out, s, prec);
            }
            Op::Mean => {
                let m = sum(bad) / fcount;
                put_num(out, m, prec);
            }
            Op::Stdev | Op::Sstdev => {
                let avg = sum(bad) / fcount;
                // the reference bedtools build (x86_64_v3, gcc's default
                // -ffp-contract=fast) fuses `sum += diff * diff` into one
                // FMA; builds for plain x86-64 round twice, and can differ
                // in the last digits at a high --prec
                let sq: f64 = vals.iter().fold(0.0, |s, v| {
                    let x = num(v, bad) - avg;
                    x.mul_add(x, s)
                });
                let div = if op == Op::Stdev { fcount } else { fcount - 1.0 };
                put_num(out, (sq / div).sqrt(), prec);
            }
            Op::Median => {
                let mut a: Vec<f64> = vals.iter().map(|v| num(v, bad)).collect();
                std_sort(&mut a, |x, y| x < y);
                let m = if count % 2 == 1 { a[count / 2] } else { (a[count / 2 - 1] + a[count / 2]) / 2.0 };
                put_num(out, m, prec);
            }
            Op::Min | Op::Max | Op::Absmin | Op::Absmax => {
                let abs = matches!(op, Op::Absmin | Op::Absmax);
                let get = |v: &&[u8], bad: &mut Option<Vec<u8>>| {
                    let x = num(v, bad);
                    if abs { x.abs() } else { x }
                };
                let mut m = get(&vals[0], bad);
                for v in vals.iter() {
                    let x = get(v, bad);
                    let take = if matches!(op, Op::Min | Op::Absmin) { x < m } else { x > m };
                    if take {
                        m = x;
                    }
                }
                put_num(out, m, prec);
            }
            Op::Count => out.extend_from_slice(itoa::Buffer::new().format(count as u32).as_bytes()),
            Op::CountDistinct => {
                out.extend_from_slice(itoa::Buffer::new().format(freq(vals).len()).as_bytes());
            }
            Op::Mode | Op::Antimode => {
                let m = freq(vals);
                let mut best: Option<(&[u8], i32)> = None;
                for (&k, &c) in &m {
                    let better = match best {
                        None => if op == Op::Mode { c > 0 } else { c < i32::MAX },
                        Some((_, b)) => if op == Op::Mode { c > b } else { c < b },
                    };
                    if better {
                        best = Some((k, c));
                    }
                }
                // std::map's begin() when nothing beat the start value
                let k = best.map_or_else(|| *m.keys().next().expect("a group has a record"), |(k, _)| k);
                out.extend_from_slice(k);
            }
            Op::Distinct => {
                for (i, k) in freq(vals).keys().enumerate() {
                    if i > 0 {
                        out.extend_from_slice(d);
                    }
                    out.extend_from_slice(k);
                }
            }
            Op::DistinctOnly => {
                // as bedtools: the delimiter goes before every value but
                // the map's first, printed or not
                for (i, (k, &c)) in freq(vals).iter().enumerate() {
                    if c > 1 {
                        continue;
                    }
                    if i > 0 {
                        out.extend_from_slice(d);
                    }
                    out.extend_from_slice(k);
                }
            }
            Op::DistinctSortNum | Op::DistinctSortNumDesc => {
                let mut a: Vec<f64> = vals.iter().map(|v| num(v, bad)).collect();
                if op == Op::DistinctSortNum {
                    std_sort(&mut a, |x, y| x < y);
                } else {
                    std_sort(&mut a, |x, y| x > y);
                }
                // std::unique: drop elements equal (==) to the one kept before
                let mut kept: Vec<f64> = Vec::with_capacity(a.len());
                for x in a {
                    if kept.last().is_none_or(|&l| l != x) {
                        kept.push(x);
                    }
                }
                for (i, x) in kept.into_iter().enumerate() {
                    if i > 0 {
                        out.extend_from_slice(d);
                    }
                    fmt_g(out, x, 6);
                }
            }
            Op::Collapse | Op::Concat => {
                for (i, v) in vals.iter().enumerate() {
                    if i > 0 && op == Op::Collapse {
                        out.extend_from_slice(d);
                    }
                    out.extend_from_slice(v);
                }
            }
            Op::Freqasc | Op::Freqdesc => {
                // a multimap keyed by count: equal counts keep map order
                let mut h: Vec<(i32, &[u8])> = freq(vals).into_iter().map(|(k, c)| (c, k)).collect();
                if op == Op::Freqasc {
                    h.sort_by_key(|&(c, _)| c);
                } else {
                    h.sort_by_key(|&(c, _)| std::cmp::Reverse(c));
                }
                for (i, (c, k)) in h.into_iter().enumerate() {
                    if i > 0 {
                        out.extend_from_slice(d);
                    }
                    out.extend_from_slice(k);
                    out.push(b':');
                    out.extend_from_slice(itoa::Buffer::new().format(c).as_bytes());
                }
            }
            Op::First => out.extend_from_slice(vals[0]),
            Op::Last => out.extend_from_slice(vals[count - 1]),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numeric_rules() {
        for s in ["1", "-1.5", "1e5", "+5", ".5", "5.", "1-2", "e5", "1.2.3"] {
            assert!(is_numeric(s.as_bytes()), "{s}");
        }
        for s in ["", "-", ".", "x1", " 1", "1 ", "inf", "nan", "0x10"] {
            assert!(!is_numeric(s.as_bytes()), "{s}");
        }
        let cases = [
            ("1", 1.0),
            ("-1.5", -1.5),
            ("1e5", 1e5),
            ("+5", 5.0),
            (".5", 0.5),
            ("5.", 5.0),
            ("1-2", 1.0),
            ("e5", 0.0),
            ("1.2.3", 1.2),
            ("1e", 1.0),
            ("1e+", 1.0),
            ("2.5e-1", 0.25),
            ("5.e1", 50.0),
            ("-.5e1", -5.0),
            ("--1", 0.0),
            ("..5", 0.0),
        ];
        for (s, v) in cases {
            assert_eq!(atof(s.as_bytes()), v, "{s}");
        }
    }

    fn run(cols: &str, ops: &str, vals: &[&str]) -> String {
        let c = ColOps::parse(cols, ops, ",", 10).unwrap();
        let mut out = Vec::new();
        let mut buf = Vec::new();
        c.put(&mut out, vals.len(), |k, _| vals[k].as_bytes(), &mut buf);
        String::from_utf8(out).unwrap()
    }

    #[test]
    fn operations() {
        // expected values from bedtools 2.31.1 merge on 2026-12-06
        assert_eq!(run("5", "mean,stdev", &["1", "2", "2"]), "1.666666667\t0.4714045208");
        assert_eq!(run("5", "absmin,absmax,sum", &["-1.5", "1"]), "1\t1.5\t-0.5");
        assert_eq!(run("4", "distinct_only", &["a", "a", "b"]), ",b");
        assert_eq!(run("4", "freqdesc,freqasc", &["b", "a", "b", "c"]), "b:2,a:1,c:1\ta:1,c:1,b:2");
        assert_eq!(run("4", "mode,antimode,count_distinct,count", &["b", "a", "b", "c"]), "b\ta\t3\t4");
        assert_eq!(run("4", "concat,first,last", &["b", "a", "c"]), "bac\tb\tc");
        assert_eq!(run("5", "median", &["3", "1", "2", "10"]), "2.5");
        assert_eq!(run("5", "distinct_sort_num,distinct_sort_num_desc", &["3", "1", "3", "0.1234567"]), "0.123457,1,3\t3,1,0.123457");
        assert_eq!(run("5", "sum", &["x", "1"]), ".");
        // as the reference bedtools build, with its fused multiply-add
        let c = ColOps::parse("5", "stdev", ",", 15).unwrap();
        let (mut out, mut buf) = (Vec::new(), Vec::new());
        let v = ["101", "20", "225"];
        c.put(&mut out, 3, |k, _| v[k].as_bytes(), &mut buf);
        assert_eq!(out, b"84.3023658558222");
    }

    #[test]
    fn pairing() {
        let c = ColOps::parse("5,4", "sum", ",", 10).unwrap();
        assert_eq!(c.ops, [(5, Op::Sum), (4, Op::Sum)]);
        let c = ColOps::parse("5", "sum,count", ",", 10).unwrap();
        assert_eq!(c.ops, [(5, Op::Sum), (5, Op::Count)]);
        assert!(ColOps::parse("5,4", "sum,count,max", ",", 10).is_err());
        assert!(ColOps::parse("0", "sum", ",", 10).is_err());
        assert!(ColOps::parse("5", "average", ",", 10).is_err());
    }
}
