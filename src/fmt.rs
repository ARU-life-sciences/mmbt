//! Numbers printed the way bedtools (C++ iostreams, C's printf) prints
//! them.

/// `x` as C's `printf("%.*g", prec, x)` writes it, which is also what a
/// C++ stream with `setprecision(prec)` and the default float format
/// writes: `prec` significant digits (0 counts as 1), fixed or scientific
/// by the exponent, trailing zeros removed; `inf`, `-inf`, `nan`.
#[inline]
pub fn fmt_g(out: &mut Vec<u8>, x: f64, prec: usize) {
    let p = prec.max(1);
    // whole numbers with at most p digits print as integers
    if x.fract() == 0.0 && x.abs() < 1e15 && !(x == 0.0 && x.is_sign_negative()) {
        let mut b = itoa::Buffer::new();
        let s = b.format(x as i64).as_bytes();
        if s.len() - usize::from(x < 0.0) <= p {
            out.extend_from_slice(s);
            return;
        }
    }
    if p <= 15 && (x.is_normal() || x == 0.0) && fmt_g_shortest(out, x, p) {
        return;
    }
    fmt_g_exact(out, x, p);
}

/// A fixed buffer for formatting without allocating.
struct Buf {
    b: [u8; 40],
    n: usize,
}

impl std::fmt::Write for Buf {
    fn write_str(&mut self, s: &str) -> std::fmt::Result {
        let e = self.n + s.len();
        if e > self.b.len() {
            return Err(std::fmt::Error);
        }
        self.b[self.n..e].copy_from_slice(s.as_bytes());
        self.n = e;
        Ok(())
    }
}

/// `%.{p}g` from the shortest decimal that reads back as `x` (fast), for
/// `p` up to 15 and normal `x`. With at most `p` digits that decimal is the
/// rounding of `x` to `p` digits (for `p` <= 15 a normal double's spacing
/// is below the spacing of `p`-digit decimals; not so for subnormals). With more, rounding its digits gives
/// the rounding of `x`, unless a `p`-digit midpoint lies between them,
/// which can only happen when the digits after the `p`th are a single 5;
/// then this returns false and the exact path decides.
fn fmt_g_shortest(out: &mut Vec<u8>, x: f64, p: usize) -> bool {
    use std::fmt::Write;
    let mut b = Buf { b: [0; 40], n: 0 };
    if write!(b, "{:e}", x.abs()).is_err() {
        return false;
    }
    let s = &b.b[..b.n];
    let e_at = s.iter().position(|&c| c == b'e').expect("an exponent");
    let mut exp: i32 = std::str::from_utf8(&s[e_at + 1..]).expect("ascii").parse().expect("a number");
    let mut d = [0u8; 24];
    let mut nd = 0;
    for &c in &s[..e_at] {
        if c != b'.' {
            d[nd] = c;
            nd += 1;
        }
    }
    if nd > p {
        let rest = &d[p..nd];
        if rest == b"5" {
            return false;
        }
        nd = p;
        if rest[0] >= b'5' {
            // round up, carrying
            let mut i = p;
            loop {
                if i == 0 {
                    // all nines: 10^(exp+1)
                    d[0] = b'1';
                    nd = 1;
                    exp += 1;
                    break;
                }
                i -= 1;
                if d[i] == b'9' {
                    d[i] = b'0';
                } else {
                    d[i] += 1;
                    break;
                }
            }
        }
    }
    while nd > 1 && d[nd - 1] == b'0' {
        nd -= 1;
    }
    let d = &d[..nd];
    if x.is_sign_negative() {
        out.push(b'-');
    }
    if exp < -4 || exp >= p as i32 {
        out.push(d[0]);
        if nd > 1 {
            out.push(b'.');
            out.extend_from_slice(&d[1..]);
        }
        out.push(b'e');
        out.push(if exp < 0 { b'-' } else { b'+' });
        let a = exp.unsigned_abs();
        if a < 10 {
            out.push(b'0');
        }
        out.extend_from_slice(itoa::Buffer::new().format(a).as_bytes());
    } else if exp < 0 {
        out.extend_from_slice(b"0.");
        out.extend(std::iter::repeat_n(b'0', (-exp - 1) as usize));
        out.extend_from_slice(d);
    } else {
        let int = exp as usize + 1;
        if nd <= int {
            out.extend_from_slice(d);
            out.extend(std::iter::repeat_n(b'0', int - nd));
        } else {
            out.extend_from_slice(&d[..int]);
            out.push(b'.');
            out.extend_from_slice(&d[int..]);
        }
    }
    true
}

/// `%.{p}g` by exact decimal conversion (slow, any `p`).
#[cold]
fn fmt_g_exact(out: &mut Vec<u8>, x: f64, p: usize) {
    use std::io::Write;
    if x.is_nan() {
        out.extend_from_slice(if x.is_sign_negative() { b"-nan" } else { b"nan" });
        return;
    }
    if x.is_infinite() {
        out.extend_from_slice(if x < 0.0 { b"-inf" } else { b"inf" });
        return;
    }
    // scientific with p significant digits gives the exponent after
    // rounding (Rust rounds exact ties to even, as glibc does)
    let mut sci = Vec::with_capacity(32);
    write!(sci, "{:.*e}", p - 1, x).expect("writing to a Vec");
    let e_at = sci.iter().rposition(|&b| b == b'e').expect("an exponent");
    let exp: i32 = std::str::from_utf8(&sci[e_at + 1..]).expect("ascii").parse().expect("a number");
    if exp < -4 || exp >= p as i32 {
        let mant = trim_zeros(&sci[..e_at]);
        out.extend_from_slice(mant);
        out.push(b'e');
        out.push(if exp < 0 { b'-' } else { b'+' });
        let a = exp.unsigned_abs();
        if a < 10 {
            out.push(b'0');
        }
        out.extend_from_slice(itoa::Buffer::new().format(a).as_bytes());
    } else {
        let mut fixed = Vec::with_capacity(32);
        let decimals = (p as i32 - 1 - exp) as usize;
        write!(fixed, "{:.*}", decimals, x).expect("writing to a Vec");
        out.extend_from_slice(trim_zeros(&fixed));
    }
}

/// Drops trailing zeros after a decimal point, and the point if nothing
/// follows it.
fn trim_zeros(s: &[u8]) -> &[u8] {
    if !s.contains(&b'.') {
        return s;
    }
    let mut n = s.len();
    while s[n - 1] == b'0' {
        n -= 1;
    }
    if s[n - 1] == b'.' {
        n -= 1;
    }
    &s[..n]
}

/// [`fmt_g`] as a `String`.
pub fn g(x: f64, prec: usize) -> String {
    let mut v = Vec::new();
    fmt_g(&mut v, x, prec);
    String::from_utf8(v).expect("ascii")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fast_paths_match_the_exact_path() {
        let mut r = 0x2545_f491_4f6c_dd1du64;
        let mut next = || {
            r ^= r << 13;
            r ^= r >> 7;
            r ^= r << 17;
            r
        };
        let mut vals: Vec<f64> = vec![
            0.0, -0.0, 0.5, 0.05, 0.15, 0.25, 0.35, 2.5, 1e15, 1e16, 999999.5, 9.9999999995, 0.000099999,
            123456789012345.0, -1.5, 5e-324, f64::MAX, f64::MIN_POSITIVE, 1.0 / 3.0, 2.0 / 3.0,
        ];
        for _ in 0..200_000 {
            let v = next();
            vals.push(match v % 5 {
                0 => f64::from_bits(v >> 1),
                1 => (v % 1_000_000) as f64 / (1 + (v >> 40) % 1000) as f64,
                2 => ((v % 20_000) as f64 - 10_000.0) / 8.0,
                3 => (v % 100_000_000_000) as f64 * 10f64.powi((v >> 50) as i32 % 30 - 15),
                _ => (v >> 11) as f64 / (1u64 << 53) as f64,
            });
        }
        for &x in &vals {
            if !x.is_finite() {
                continue;
            }
            for p in [1, 2, 3, 5, 6, 9, 10, 12, 15, 16, 17, 20] {
                let (mut a, mut b) = (Vec::new(), Vec::new());
                fmt_g(&mut a, x, p);
                fmt_g_exact(&mut b, x, p);
                assert_eq!(String::from_utf8(a).unwrap(), String::from_utf8(b).unwrap(), "{x:e} at {p}");
            }
        }
    }

    #[test]
    fn like_printf() {
        // values from Python's '%.*g' (the same correctly rounded,
        // ties-to-even conversion as glibc)
        let cases: &[(f64, usize, &str)] = &[
            (0.0, 10, "0"),
            (-0.0, 10, "-0"),
            (1.0, 10, "1"),
            (1.5, 10, "1.5"),
            (5.0 / 3.0, 10, "1.666666667"),
            (0.4714045207910317, 10, "0.4714045208"),
            (123456789012.0, 10, "1.23456789e+11"),
            (1234567890.0, 10, "1234567890"),
            (0.0001, 10, "0.0001"),
            (0.00001, 10, "1e-05"),
            (0.000123456, 3, "0.000123"),
            (1e100, 5, "1e+100"),
            (9.9999999, 5, "10"),
            (99999.5, 5, "1e+05"),
            (0.125, 2, "0.12"),
            (0.375, 2, "0.38"),
            (2.5, 1, "2"),
            (3.5, 1, "4"),
            (2.5, 0, "2"),
            (-1.5, 5, "-1.5"),
            (100.0, 1, "1e+02"),
            (100.0, 3, "100"),
            (1e-300, 6, "1e-300"),
            (5e-324, 6, "4.94066e-324"),
            (f64::INFINITY, 5, "inf"),
            (f64::NEG_INFINITY, 5, "-inf"),
            (f64::NAN, 5, "nan"),
            (6.02214076e23, 6, "6.02214e+23"),
        ];
        for &(x, p, want) in cases {
            assert_eq!(g(x, p), want, "{x} {p}");
        }
    }
}
