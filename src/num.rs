//! Parsing coordinates: unsigned decimal integers, eight digits at a time
//! (SWAR, as in Lemire's fast_float).

/// The largest coordinate accepted. bedtools keeps positions in an
/// `int64_t`, so anything larger is an error there too.
pub const MAX_COORD: u64 = i64::MAX as u64;

const ZEROS: u64 = 0x3030_3030_3030_3030;

/// Whether all eight bytes of `v` are ASCII digits.
#[inline(always)]
fn all_digits(v: u64) -> bool {
    // the high nibble of each byte must be 3, and stay 3 after adding 6
    // (so the byte is at most '9'); a carry out of a byte >= 0xfa can only
    // spoil a byte that is already wrong
    ((v & 0xf0f0_f0f0_f0f0_f0f0) | ((v.wrapping_add(0x0606_0606_0606_0606) & 0xf0f0_f0f0_f0f0_f0f0) >> 4))
        == 0x3333_3333_3333_3333
}

/// The value of eight ASCII digits, the first (most significant) in the
/// lowest byte, as they lie in memory.
#[inline(always)]
fn eight(v: u64) -> u64 {
    let v = v.wrapping_sub(ZEROS);
    let v = v.wrapping_mul(10).wrapping_add(v >> 8);
    ((v & 0x0000_00ff_0000_00ff)
        .wrapping_mul(100 + (1_000_000 << 32))
        .wrapping_add(((v >> 16) & 0x0000_00ff_0000_00ff).wrapping_mul(1 + (10_000 << 32))))
        >> 32
}

/// Up to eight bytes, left-padded with '0' to eight.
#[inline(always)]
fn load_padded(s: &[u8]) -> u64 {
    debug_assert!(s.len() <= 8);
    let mut b = [b'0'; 8];
    b[8 - s.len()..].copy_from_slice(s);
    u64::from_le_bytes(b)
}

/// Parses a coordinate: one or more ASCII digits (leading zeros allowed,
/// as bedtools allows them) with a value of at most [`MAX_COORD`]. `None`
/// for anything else: empty, a sign, spaces, any other byte, too large.
///
/// ```
/// use mmbt::num::parse_coord;
/// assert_eq!(parse_coord(b"1000"), Some(1000));
/// assert_eq!(parse_coord(b"007"), Some(7));
/// assert_eq!(parse_coord(b"+1"), None);
/// assert_eq!(parse_coord(b""), None);
/// ```
#[inline]
pub fn parse_coord(s: &[u8]) -> Option<u64> {
    let n = s.len();
    if (1..=8).contains(&n) {
        let v = load_padded(s);
        return all_digits(v).then(|| eight(v));
    }
    if (9..=16).contains(&n) {
        let (hi, lo) = s.split_at(n - 8);
        let a = load_padded(hi);
        let b = u64::from_le_bytes(lo.try_into().expect("eight bytes"));
        return (all_digits(a) & all_digits(b)).then(|| eight(a) * 100_000_000 + eight(b));
    }
    parse_long(s)
}

/// The eight bytes of `text` ending at `end` (`end >= 8`), as a
/// little-endian word, with the first `8 - n` (those before an `n`-byte
/// field) replaced by '0'.
#[inline(always)]
fn word_ending_at(text: &[u8], end: usize, n: usize) -> u64 {
    let w = u64::from_le_bytes(text[end - 8..end].try_into().expect("eight bytes"));
    // the field is the top n bytes; n is 1..=8, so the shift is 0..=56
    let keep = !0u64 << (8 * (8 - n));
    (w & keep) | (ZEROS & !keep)
}

/// The eight bytes of `text` from `start` (`start + 8 <= text.len()`), as
/// a little-endian word, the first `n` (an `n`-byte field, 1..=8) moved to
/// the top and the rest replaced by '0': the word [`word_ending_at`] gives.
#[inline(always)]
fn word_starting_at(text: &[u8], start: usize, n: usize) -> u64 {
    let w = u64::from_le_bytes(text[start..start + 8].try_into().expect("eight bytes"));
    // n is 1..=8, so the shift is 0..=56
    let pad = 8 * (8 - n as u32);
    (w << pad) | (ZEROS & !(!0u64 << pad))
}

/// [`parse_coord`] of `text[a..b]`, reading whole words from `text` around
/// the field instead of copying it, where the text allows (the words
/// ending at the field's end, else those starting at its start).
#[inline(always)]
pub fn parse_coord_in(text: &[u8], a: usize, b: usize) -> Option<u64> {
    let n = b - a;
    if (1..=8).contains(&n) {
        if b >= 8 {
            let v = word_ending_at(text, b, n);
            return all_digits(v).then(|| eight(v));
        }
        if a + 8 <= text.len() {
            let v = word_starting_at(text, a, n);
            return all_digits(v).then(|| eight(v));
        }
    } else if (9..=16).contains(&n) {
        if b >= 16 {
            let lo = u64::from_le_bytes(text[b - 8..b].try_into().expect("eight bytes"));
            let hi = word_ending_at(text, b - 8, n - 8);
            return (all_digits(hi) & all_digits(lo)).then(|| eight(hi) * 100_000_000 + eight(lo));
        }
        if a + 16 <= text.len() {
            let hi = word_starting_at(text, a, n - 8);
            let lo = u64::from_le_bytes(text[a + n - 8..a + n].try_into().expect("eight bytes"));
            return (all_digits(hi) & all_digits(lo)).then(|| eight(hi) * 100_000_000 + eight(lo));
        }
    }
    parse_coord(&text[a..b])
}

/// 17 digits or more (or none): rare, so plain checked arithmetic.
#[cold]
fn parse_long(s: &[u8]) -> Option<u64> {
    if s.is_empty() {
        return None;
    }
    let mut v: u64 = 0;
    for &c in s {
        let d = c.wrapping_sub(b'0');
        if d > 9 {
            return None;
        }
        v = v.checked_mul(10)?.checked_add(d as u64)?;
    }
    (v <= MAX_COORD).then_some(v)
}

/// A coordinate the way bedtools' `str2chrPos` reads one, for the fields
/// [`parse_coord`] rejects: `-` and digits (only `-0` is not negative),
/// or digits followed by an exponent, which `strtod` reads whole and the
/// cast truncates toward zero (`1e+05` is 100000, `15e-1` is 1, `1e-3` is
/// 0). Anything else, a negative value, or one that is not below 2^63 is
/// `None`, as bedtools rejects them. (On x86_64 the cast of a value at or
/// above 2^63 gives `INT64_MIN`, which bedtools then rejects as negative.)
/// Checked against bedtools 2.31.1 `merge` on 2026-12-06.
#[cold]
pub fn parse_coord_str2chrpos(s: &[u8]) -> Option<u64> {
    let (neg, rest) = match s.split_first() {
        Some((b'-', r)) => (true, r),
        _ => (false, s),
    };
    let digits = rest.iter().take_while(|b| b.is_ascii_digit()).count();
    if digits == rest.len() {
        if digits == 0 {
            // bedtools reads "-" (and "") as 0, but its type checker
            // rejects such a line at the top of a file: an error here
            return None;
        }
        let v = parse_long(rest)?;
        return (!neg || v == 0).then_some(v);
    }
    if digits == 0 || !matches!(rest[digits], b'e' | b'E') {
        return None;
    }
    // what strtod reads in full here is exactly a Rust float literal:
    // `-?D+[eE][+-]?D+`
    let v: f64 = std::str::from_utf8(s).ok()?.parse().ok()?;
    (v > -1.0 && v < 9_223_372_036_854_775_808.0).then(|| v.trunc().max(0.0) as u64)
}

/// Whether bedtools' `str2chrPos` reads `s` without stopping with
/// "illegal number": `-`, then digits (none is fine: it reads 0), or
/// digits and an exponent that `strtod` reads to the end (`1e3`, `-2E+5`;
/// any size). The value does not matter here; this is for the fields
/// bedtools converts but mmbt does not use (BED12 columns 7, 8 and 10).
pub fn str2chrpos_reads(s: &[u8]) -> bool {
    let rest = s.strip_prefix(b"-").unwrap_or(s);
    let d = rest.iter().take_while(|b| b.is_ascii_digit()).count();
    if d == rest.len() {
        return true;
    }
    if d == 0 || !matches!(rest[d], b'e' | b'E') {
        return false;
    }
    let exp = &rest[d + 1..];
    let exp = exp.strip_prefix(b"+").or_else(|| exp.strip_prefix(b"-")).unwrap_or(exp);
    !exp.is_empty() && exp.iter().all(u8::is_ascii_digit)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn str2chrpos_reads_as_bedtools() {
        for s in ["", "-", "0", "-5", "007", "1e3", "-1E+05", "1e400", "1e-3", "99999999999999999999"] {
            assert!(str2chrpos_reads(s.as_bytes()), "{s}");
        }
        for s in ["v0", "+1", " 1", "1 ", "1.5", ".5", "1e", "1e+", "e5", "-e5", "1e3x", "1.5e3", "0x10", "--1"] {
            assert!(!str2chrpos_reads(s.as_bytes()), "{s}");
        }
    }

    #[test]
    fn str2chrpos_forms() {
        let ok = [
            ("1e3", 1000),
            ("1E3", 1000),
            ("1e+05", 100_000),
            ("15e-1", 1),
            ("1e-3", 0),
            ("-0", 0),
            ("-00", 0),
            ("01e2", 100),
            ("2e0", 2),
            ("0e0", 0),
            ("-0e5", 0),
            ("-1e-3", 0),
            ("1e18", 1_000_000_000_000_000_000),
            ("9223372036854775807", MAX_COORD),
        ];
        for (s, v) in ok {
            assert_eq!(parse_coord_str2chrpos(s.as_bytes()), Some(v), "{s}");
        }
        for s in ["-", "", "-1", "+1", " 1", "1e", "1e+", "e5", "-e5", "1e3x", "1.5e3", "1e19", "1e400", "-1e3", "0x10", "9223372036854775808"] {
            assert_eq!(parse_coord_str2chrpos(s.as_bytes()), None, "{s}");
        }
    }

    /// The obvious implementation, to compare with.
    fn naive(s: &[u8]) -> Option<u64> {
        if s.is_empty() || !s.iter().all(u8::is_ascii_digit) {
            return None;
        }
        let v: u128 = std::str::from_utf8(s).ok()?.parse().ok()?;
        (v <= MAX_COORD as u128).then_some(v as u64)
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
    }

    #[test]
    fn boundaries() {
        for s in [
            "0", "9", "10", "99999999", "100000000", "4294967295", "4294967296",
            "9999999999999999", "10000000000000000", "9223372036854775807",
            "9223372036854775808", "18446744073709551615", "18446744073709551616",
            "00000000", "000000000", "0000000000000000000", "00000000000000000000",
            "0000000000000000001",
        ] {
            assert_eq!(parse_coord(s.as_bytes()), naive(s.as_bytes()), "{s}");
        }
        assert_eq!(parse_coord(b"9223372036854775807"), Some(MAX_COORD));
        assert_eq!(parse_coord(b"9223372036854775808"), None);
    }

    #[test]
    fn rejects_non_digits_at_every_position() {
        for n in 1..=20 {
            for pos in 0..n {
                for bad in [b'/', b':', b'+', b'-', b' ', b'\t', b'\r', b'a', 0, 0xff, 0xfa, 0x80] {
                    let mut s = vec![b'7'; n];
                    s[pos] = bad;
                    assert_eq!(parse_coord(&s), None, "{:?}", String::from_utf8_lossy(&s));
                }
            }
        }
    }

    #[test]
    fn random_digit_strings_match_naive() {
        let mut r = Rng(42);
        for _ in 0..200_000 {
            let n = 1 + (r.next() % 20) as usize;
            let s: Vec<u8> = (0..n).map(|_| b'0' + (r.next() % 10) as u8).collect();
            assert_eq!(parse_coord(&s), naive(&s), "{}", String::from_utf8_lossy(&s));
        }
    }

    #[test]
    fn in_text_matches_naive_at_every_offset() {
        // fields at every position of a text, so that words reach back
        // over other bytes (and to the start of the text)
        let mut r = Rng(11);
        for _ in 0..20_000 {
            let n = 1 + (r.next() % 20) as usize;
            let pre = (r.next() % 20) as usize;
            let mut t: Vec<u8> = (0..pre).map(|_| [b'\t', b'9', b'x', 0xff][(r.next() % 4) as usize]).collect();
            let a = t.len();
            t.extend((0..n).map(|_| match r.next() % 12 {
                0 => b'a',
                _ => b'0' + (r.next() % 10) as u8,
            }));
            let b = t.len();
            // and bytes after it, so that words also reach forward over
            // them (and up to the end of the text)
            let post = (r.next() % 20) as usize;
            t.extend((0..post).map(|_| [b'\t', b'9', b'x', 0xff][(r.next() % 4) as usize]));
            assert_eq!(parse_coord_in(&t, a, b), naive(&t[a..b]), "{:?}", &t[a..b]);
        }
    }

    #[test]
    fn random_bytes_match_naive() {
        let mut r = Rng(7);
        for _ in 0..200_000 {
            let n = (r.next() % 21) as usize;
            // mostly digits, with the occasional neighbour of '0'..'9'
            let s: Vec<u8> = (0..n)
                .map(|_| match r.next() % 16 {
                    0 => b'/',
                    1 => b':',
                    2 => (r.next() & 0xff) as u8,
                    _ => b'0' + (r.next() % 10) as u8,
                })
                .collect();
            assert_eq!(parse_coord(&s), naive(&s), "{:?}", s);
        }
    }
}
