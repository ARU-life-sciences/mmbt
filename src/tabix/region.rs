//! Region strings as tabix reads them (htslib 1.19's `hts_parse_region`
//! with `HTS_PARSE_THOUSANDS_SEP`): `chr1`, `chr1:1000`, `chr1:1,000-2k`,
//! `chr1:-500`, `{chr:with:colons}:1-10`; 1-based and inclusive.

/// `HTS_POS_MAX`
pub(crate) const POS_MAX: i64 = ((i32::MAX as i64) << 32) | i32::MAX as i64;

#[inline]
fn c_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// `hts_parse_decimal(s, &end, HTS_PARSE_THOUSANDS_SEP)`: the number, and
/// where it ended (0 if there were no digits). Takes commas between
/// digits, a fraction, an exponent or a k, M or G suffix.
fn decimal(s: &[u8]) -> (i64, usize) {
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    let mut i = 0;
    while c_space(at(i)) {
        i += 1;
    }
    let mut neg = false;
    if matches!(at(i), b'+' | b'-') {
        neg = at(i) == b'-';
        i += 1;
    }
    let (mut n, mut digits, mut decimals, mut e) = (0i64, 0, 0, 0i64);
    loop {
        let c = at(i);
        if c.is_ascii_digit() {
            digits += 1;
            n = n.wrapping_mul(10).wrapping_add((c - b'0') as i64);
            i += 1;
        } else if c == b',' {
            i += 1;
        } else {
            break;
        }
    }
    if at(i) == b'.' {
        i += 1;
        while at(i).is_ascii_digit() {
            decimals += 1;
            digits += 1;
            n = n.wrapping_mul(10).wrapping_add((at(i) - b'0') as i64);
            i += 1;
        }
    }
    match at(i) {
        b'e' | b'E' => {
            i += 1;
            let mut eneg = false;
            if matches!(at(i), b'+' | b'-') {
                eneg = at(i) == b'-';
                i += 1;
            }
            while at(i).is_ascii_digit() {
                e = e.wrapping_mul(10).wrapping_add((at(i) - b'0') as i64);
                i += 1;
            }
            if eneg {
                e = -e;
            }
        }
        b'k' | b'K' => {
            e += 3;
            i += 1;
        }
        b'm' | b'M' => {
            e += 6;
            i += 1;
        }
        b'g' | b'G' => {
            e += 9;
            i += 1;
        }
        _ => {}
    }
    e -= decimals;
    while e > 0 {
        n = n.wrapping_mul(10);
        e -= 1;
    }
    while e < 0 {
        n /= 10;
        e += 1;
    }
    (if neg { n.wrapping_neg() } else { n }, if digits > 0 { i } else { 0 })
}

/// What a region string names.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Parsed {
    /// a sequence id and a 0-based, half-open range (the begin may be -1,
    /// read as 0)
    Range(i32, i64, i64),
    /// nothing to print: an empty range, or a sequence not in the index
    Nothing(String),
    /// not a region (tabix logs an error and goes on)
    Bad(String),
}

/// `hts_parse_region`, with `id` looking names up in the index.
pub(crate) fn parse_region(s: &str, id: impl Fn(&[u8]) -> Option<i32>) -> Parsed {
    let sb = s.as_bytes();
    let mut s_len = sb.len();
    let mut off = 0;
    let mut quoted = 0;
    let colon: Option<usize>;
    if sb.first() == Some(&b'{') {
        let Some(close) = memchr::memchr(b'}', sb) else {
            return Parsed::Bad(format!("mismatching braces in \"{s}\""));
        };
        off = 1;
        s_len -= 1;
        colon = (sb.get(close + 1) == Some(&b':')).then_some(close + 1);
        quoted = 1;
    } else {
        colon = memchr::memrchr(b':', sb);
    }
    let body = &sb[off..off + s_len];
    let unknown = |n: &[u8]| Parsed::Nothing(format!("{} is not in the index", String::from_utf8_lossy(n)));
    let Some(colon) = colon else {
        let name = &body[..s_len - quoted];
        return match id(name) {
            Some(t) => Parsed::Range(t, 0, POS_MAX),
            None => unknown(name),
        };
    };
    if quoted == 0 {
        // the whole string may be a name with a colon in it
        if let Some(t) = id(body) {
            if id(&sb[..colon]).is_some() {
                return Parsed::Bad(format!(
                    "\"{s}\" is ambiguous: use {{{s}}} or {{{}}}{}",
                    &s[..colon],
                    &s[colon..]
                ));
            }
            return Parsed::Range(t, 0, POS_MAX);
        }
    }
    let name = &sb[off..colon - quoted];
    let Some(t) = id(name) else { return unknown(name) };
    let rest = &sb[colon + 1..];
    let (b, used) = decimal(rest);
    let beg = b.wrapping_sub(1);
    let mut h = used; // the "hyphen" pointer, from the colon
    let at = |i: usize| rest.get(i).copied().unwrap_or(0);
    if beg < 0 {
        if beg != -1 && at(h) == b'-' && !rest.is_empty() {
            return Parsed::Bad(format!("coordinates must be > 0 in \"{s}\""));
        }
        if at(h).is_ascii_digit() || at(h) == 0 || at(h) == b',' {
            // chr:-100 is chr:1-100
            let end = if beg == -1 { POS_MAX } else { -(beg + 1) };
            return Parsed::Range(t, 0, end);
        } else if beg < -1 {
            return Parsed::Bad(format!("unexpected \"{}\" after the region in \"{s}\"", String::from_utf8_lossy(&rest[h..])));
        }
    }
    let end = if at(h) == 0 {
        POS_MAX
    } else if at(h) == b'-' {
        let (e, used) = decimal(&rest[h + 1..]);
        h = h + 1 + used;
        if at(h) != 0 && at(h) != b',' {
            return Parsed::Bad(format!("unexpected \"{}\" after the region in \"{s}\"", String::from_utf8_lossy(&rest[h..])));
        }
        // chr:100- runs to the end
        if e == 0 { POS_MAX } else { e }
    } else {
        return Parsed::Bad(format!("unexpected \"{}\" after the region in \"{s}\"", String::from_utf8_lossy(&rest[h..])));
    };
    if beg >= end {
        return Parsed::Nothing(format!("\"{s}\" is an empty range"));
    }
    Parsed::Range(t, beg, end)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn regions_read_as_htslib_reads_them() {
        let names: Vec<&[u8]> = vec![b"chr1", b"chr2", b"HLA:1", b"x:1-5", b"x"];
        let id = |n: &[u8]| names.iter().position(|m| *m == n).map(|i| i as i32);
        let p = |s: &str| parse_region(s, id);
        assert_eq!(p("chr1"), Parsed::Range(0, 0, POS_MAX));
        assert_eq!(p("chr1:100"), Parsed::Range(0, 99, POS_MAX));
        assert_eq!(p("chr1:100-200"), Parsed::Range(0, 99, 200));
        assert_eq!(p("chr1:1,000-2k"), Parsed::Range(0, 999, 2000));
        assert_eq!(p("chr1:1.5k-2e3"), Parsed::Range(0, 1499, 2000));
        assert_eq!(p("chr1:-500"), Parsed::Range(0, 0, 500));
        assert_eq!(p("chr1:0-100"), Parsed::Range(0, -1, 100));
        assert_eq!(p("chr1:100-"), Parsed::Range(0, 99, POS_MAX));
        assert_eq!(p("chr1:"), Parsed::Range(0, 0, POS_MAX));
        assert_eq!(p("chr1:1-10,"), Parsed::Range(0, 0, 10));
        assert!(matches!(p("chr1:200-100"), Parsed::Nothing(_)));
        assert!(matches!(p("chr3:1-10"), Parsed::Nothing(_)));
        assert!(matches!(p("chr1:abc"), Parsed::Bad(_)));
        assert!(matches!(p("chr1:10-2x"), Parsed::Bad(_)));
        assert!(matches!(p("chr1:-5-10"), Parsed::Bad(_)));
        assert!(matches!(p("{chr1"), Parsed::Bad(_)));
        assert_eq!(p("HLA:1"), Parsed::Range(2, 0, POS_MAX));
        assert_eq!(p("HLA:1:5-6"), Parsed::Range(2, 4, 6));
        assert_eq!(p("{HLA:1}:5-6"), Parsed::Range(2, 4, 6));
        assert_eq!(p("{chr2}"), Parsed::Range(1, 0, POS_MAX));
        // both "x:1-5" and "x" are names
        assert!(matches!(p("x:1-5"), Parsed::Bad(_)));
        assert_eq!(p("{x}:1-5"), Parsed::Range(4, 0, 5));
        assert_eq!(p("{x:1-5}"), Parsed::Range(3, 0, POS_MAX));
    }
}
