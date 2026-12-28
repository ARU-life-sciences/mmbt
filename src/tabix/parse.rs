//! Which columns of a line hold the interval, and reading them the way
//! htslib 1.19's `tbx_parse1` does.

/// `TBX_UCSC`: the begin column is 0-based (BED), not 1-based.
pub const UCSC: i32 = 0x10000;
/// `TBX_VCF`: the end is the begin plus the length of REF (column 4), or
/// INFO's `END` (column 8).
pub const VCF: i32 = 2;

/// How tabix reads a line (htslib's `tbx_conf_t`, stored in every tabix
/// index): the format flags, the 1-based sequence, begin and end columns,
/// the comment character, and how many lines to skip at the top.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Conf {
    /// 0 for a 1-based begin column, `0x10000` (htslib's `TBX_UCSC`) for a
    /// 0-based one, 2 (`TBX_VCF`) for VCF (the SAM preset is not supported)
    pub preset: i32,
    /// column holding the sequence name
    pub sc: i32,
    /// column holding the begin
    pub bc: i32,
    /// column holding the end (0: none, the interval is one base)
    pub ec: i32,
    /// lines starting with this character are comments
    pub meta: i32,
    /// lines to skip at the top
    pub skip: i32,
}

impl Conf {
    /// `tabix -p bed`: 0-based, columns 1, 2 and 3.
    pub const BED: Conf = Conf { preset: UCSC, sc: 1, bc: 2, ec: 3, meta: b'#' as i32, skip: 0 };
    /// `tabix -p gff`: 1-based, columns 1, 4 and 5 (GFF3 and GTF).
    pub const GFF: Conf = Conf { preset: 0, sc: 1, bc: 4, ec: 5, meta: b'#' as i32, skip: 0 };
    /// `tabix -p vcf`: 1-based, columns 1 and 2; the end from REF or
    /// INFO/END.
    pub const VCF: Conf = Conf { preset: VCF, sc: 1, bc: 2, ec: 0, meta: b'#' as i32, skip: 0 };

    /// Whether the begin column is 0-based.
    pub fn zero_based(&self) -> bool {
        self.preset & UCSC != 0
    }

    /// Whether the end comes from REF and INFO/END (`TBX_VCF`).
    pub fn is_vcf(&self) -> bool {
        self.preset & 0xffff == VCF
    }

    /// The last column a record must be read up to.
    fn last_col(&self) -> i32 {
        let last = self.sc.max(self.bc).max(self.ec);
        if self.is_vcf() { last.max(8) } else { last }
    }
}

/// One line's interval as tabix reads it: the sequence name (a byte range
/// of the line) and the 0-based, half-open `[beg, end)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Intv {
    pub name: (usize, usize),
    pub beg: i64,
    pub end: i64,
}

/// C's `isspace` in the C locale.
#[inline]
fn c_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// C's `strtoll(s, &end, 0)` on a string that ends at its first NUL or
/// at the end of `s`: leading white space (which may run into the next
/// column), a sign, then octal after a leading `0`, hex after `0x`, else
/// decimal; out of range gives the nearest of `i64::MIN` and `i64::MAX`.
/// Returns the value and how many bytes were used, 0 if there was no
/// number.
pub fn strtoll(s: &[u8]) -> (i64, usize) {
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    let mut i = 0;
    // fast path: plain decimal, the usual case
    if let Some(&c) = s.first()
        && c.is_ascii_digit()
        && c != b'0'
    {
        let mut v: i64 = 0;
        while i < s.len() && s[i].is_ascii_digit() && i < 18 {
            v = v * 10 + (s[i] - b'0') as i64;
            i += 1;
        }
        if !at(i).is_ascii_digit() {
            return (v, i);
        }
        i = 0;
    }
    while c_space(at(i)) {
        i += 1;
    }
    let neg = match at(i) {
        b'-' => {
            i += 1;
            true
        }
        b'+' => {
            i += 1;
            false
        }
        _ => false,
    };
    let base: u64 = if at(i) == b'0' && at(i + 1) | 0x20 == b'x' && at(i + 2).is_ascii_hexdigit() {
        i += 2;
        16
    } else if at(i) == b'0' {
        8
    } else {
        10
    };
    let start = i;
    let limit: u64 = if neg { 1 << 63 } else { (1 << 63) - 1 };
    let (mut acc, mut over) = (0u64, false);
    loop {
        let d = match at(i) {
            c @ b'0'..=b'9' => (c - b'0') as u64,
            c @ b'a'..=b'f' => (c - b'a' + 10) as u64,
            c @ b'A'..=b'F' => (c - b'A' + 10) as u64,
            _ => break,
        };
        if d >= base {
            break;
        }
        match acc.checked_mul(base).and_then(|a| a.checked_add(d)) {
            Some(a) if a <= limit => acc = a,
            _ => over = true,
        }
        i += 1;
    }
    if i == start {
        return (0, 0);
    }
    let v = if over {
        if neg { i64::MIN } else { i64::MAX }
    } else if neg {
        (acc as i64).wrapping_neg()
    } else {
        acc as i64
    };
    (v, i)
}

/// [`strtoll`] of the column `line[b..i]`: a column of decimal digits
/// (not starting with 0, which C reads as octal) the usual way, eight at a
/// time; anything else as C does.
#[inline]
fn number(line: &[u8], b: usize, i: usize) -> (i64, usize) {
    if i > b
        && (line[b] != b'0' || i - b == 1)
        && let Some(v) = crate::num::parse_coord_in(line, b, i)
    {
        return (v as i64, i - b);
    }
    strtoll(&line[b..])
}

/// Set by [`parse1`]: a 1-based begin was 0 or less, and read as 0 (tabix
/// warns "Coordinate <= 0 detected").
pub const LOW: u8 = 1;
/// Set by [`parse1`]: a VCF record's INFO/END is at or before its begin,
/// and was ignored (tabix warns "VCF INFO/END=... is smaller than POS").
pub const BAD_END: u8 = 2;

/// `tbx_parse1`: the interval of `line` (without its newline), or `None`
/// for a line tabix cannot read as a record (no number where the begin
/// should be, too few columns). A NUL byte separates columns as a tab
/// does. Sets [`LOW`] and [`BAD_END`] in `warn` for what tabix warns of.
pub fn parse1(conf: &Conf, line: &[u8], warn: &mut u8) -> Option<Intv> {
    let len = line.len();
    let (mut b, mut id) = (0usize, 1i32);
    let (mut name, mut beg, mut end) = (None, -1i64, -1i64);
    let vcf = conf.is_vcf();
    let last = conf.last_col();
    loop {
        let i = memchr::memchr2(b'\t', 0, &line[b..]).map_or(len, |x| b + x);
        if id == conf.sc {
            name = Some((b, i));
        } else if id == conf.bc {
            let (v, used) = number(line, b, i);
            beg = v;
            if conf.bc <= conf.ec {
                end = beg;
            }
            if used == 0 {
                return None;
            }
            if !conf.zero_based() {
                beg = beg.wrapping_sub(1);
            } else if conf.bc <= conf.ec {
                end = end.wrapping_add(1);
            }
            if beg < 0 {
                *warn |= LOW;
                beg = 0;
            }
            if end < 1 {
                end = 1;
            }
        } else if vcf {
            if id == 4 {
                // REF: the end is the begin plus its length
                if b < i {
                    end = beg.wrapping_add((i - b) as i64);
                }
            } else if id == 8
                && let Some(v) = info_end(&line[b..i])
            {
                if v <= beg {
                    *warn |= BAD_END;
                } else {
                    end = v;
                }
            }
        } else if id == conf.ec {
            let (v, used) = number(line, b, i);
            end = v;
            if used == 0 {
                return None;
            }
        }
        // later columns change nothing for these presets
        if i >= len || id >= last {
            break;
        }
        b = i + 1;
        id += 1;
    }
    match name {
        Some(name) if beg >= 0 && end >= 0 => Some(Intv { name, beg, end }),
        _ => None,
    }
}

/// The `END` of a VCF INFO column `f`, found as `tbx_parse1` finds it: `f`
/// starts with `END=`, or holds `;END=` (so `SVEND=` alone is not it).
/// `None` if neither, or if the value starts with `.`; else the value as
/// C's `strtoll` reads it (0 if it is not a number).
fn info_end(f: &[u8]) -> Option<i64> {
    // built once: `memmem::find` builds a searcher on every call for an
    // INFO of 64 bytes or more, as most callers write
    static SEMI_END: std::sync::LazyLock<memchr::memmem::Finder<'static>> =
        std::sync::LazyLock::new(|| memchr::memmem::Finder::new(b";END="));
    let at = if f.starts_with(b"END=") { 4 } else { SEMI_END.find(f)? + 5 };
    if f.get(at) == Some(&b'.') {
        return None;
    }
    Some(strtoll(&f[at..]).0)
}

/// C's `strtoll(s, NULL, 10)` up to the end of `s`: leading white space, a
/// sign, decimal digits; out of range gives the nearest of `i64::MIN` and
/// `i64::MAX`; 0 if there is no number.
fn strtoll10(s: &[u8]) -> i64 {
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    let mut i = 0;
    while c_space(at(i)) {
        i += 1;
    }
    let neg = match at(i) {
        b'-' => {
            i += 1;
            true
        }
        b'+' => {
            i += 1;
            false
        }
        _ => false,
    };
    let limit: u64 = if neg { 1 << 63 } else { (1 << 63) - 1 };
    let (mut acc, mut over) = (0u64, false);
    while at(i).is_ascii_digit() {
        match acc.checked_mul(10).and_then(|a| a.checked_add((at(i) - b'0') as u64)) {
            Some(a) if a <= limit => acc = a,
            _ => over = true,
        }
        i += 1;
    }
    if over {
        if neg { i64::MIN } else { i64::MAX }
    } else if neg {
        (acc as i64).wrapping_neg()
    } else {
        acc as i64
    }
}

/// The length htslib's `adjust_max_ref_len_vcf` reads from a VCF header
/// line, to size a CSI index: for a line starting `##contig`, the number
/// after the first `length` that follows (past spaces and `=`), read as
/// `strtoll(.., 10)` reads it. `None` for other lines. The line ends at its
/// first NUL, as a C string does.
pub fn contig_len(line: &[u8]) -> Option<i64> {
    let line = &line[..memchr::memchr(0, line).unwrap_or(line.len())];
    let rest = line.strip_prefix(b"##contig")?;
    let mut p = memchr::memmem::find(rest, b"length")? + 6;
    while matches!(rest.get(p), Some(b' ' | b'=')) {
        p += 1;
    }
    Some(strtoll10(&rest[p..]))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn columns_read_as_strtoll_reads_them() {
        let mut fields: Vec<String> = Vec::new();
        for len in 1..=22 {
            for first in ["1", "9", "0"] {
                fields.push(format!("{first}{}", "7".repeat(len - 1)));
                fields.push(format!("{first}{}", "0".repeat(len - 1)));
            }
        }
        for f in ["9223372036854775807", "9223372036854775808", "0x1f", "010", "08", "-5", "+5", " 5", "5a", "", "a", "1e3"] {
            fields.push(f.to_string());
        }
        for f in &fields {
            for (pre, post) in [("", ""), ("chr1\t", "\tx"), ("c\t", "\0y"), ("", "\t")] {
                let line = format!("{pre}{f}{post}");
                let l = line.as_bytes();
                let b = pre.len();
                let i = memchr::memchr2(b'\t', 0, &l[b..]).map_or(l.len(), |x| b + x);
                assert_eq!(number(l, b, i), strtoll(&l[b..]), "{line:?}");
            }
        }
    }

    #[test]
    fn strtoll_is_cs() {
        let t = |s: &str| strtoll(s.as_bytes());
        assert_eq!(t("123\tx"), (123, 3));
        assert_eq!(t("0"), (0, 1));
        assert_eq!(t("010"), (8, 3));
        assert_eq!(t("09"), (0, 1));
        assert_eq!(t("0x1f\t"), (31, 4));
        assert_eq!(t("0xg"), (0, 1));
        assert_eq!(t("  -12abc"), (-12, 5));
        assert_eq!(t("+7"), (7, 2));
        assert_eq!(t("\t\t42"), (42, 4));
        assert_eq!(t("abc"), (0, 0));
        assert_eq!(t(""), (0, 0));
        assert_eq!(t("-"), (0, 0));
        assert_eq!(t("99999999999999999999"), (i64::MAX, 20));
        assert_eq!(t("-99999999999999999999"), (i64::MIN, 21));
        assert_eq!(t("9223372036854775807"), (i64::MAX, 19));
        assert_eq!(t("-9223372036854775808"), (i64::MIN, 20));
        assert_eq!(t("123456789012345678901"), (i64::MAX, 21));
        assert_eq!(t("1\x002"), (1, 1));
    }

    #[test]
    fn records_read_as_tabix_reads_them() {
        fn p<'a>(c: &Conf, s: &'a str) -> Option<(&'a str, i64, i64, bool)> {
            let mut warn = 0;
            parse1(c, s.as_bytes(), &mut warn).map(|v| (&s[v.name.0..v.name.1], v.beg, v.end, warn & LOW != 0))
        }
        assert_eq!(p(&Conf::BED, "chr1\t10\t20\tx"), Some(("chr1", 10, 20, false)));
        // two columns: a one-base interval
        assert_eq!(p(&Conf::BED, "chr1\t10"), Some(("chr1", 10, 11, false)));
        // zero-length, and an end before the begin, as written
        assert_eq!(p(&Conf::BED, "c\t5\t5"), Some(("c", 5, 5, false)));
        assert_eq!(p(&Conf::BED, "c\t5\t3"), Some(("c", 5, 3, false)));
        // an empty begin column reads the next column's number
        assert_eq!(p(&Conf::BED, "c\t\t7\t9"), Some(("c", 7, 7, false)));
        assert_eq!(p(&Conf::BED, "c\t-4\t9"), Some(("c", 0, 9, true)));
        assert_eq!(p(&Conf::BED, "c\tx\t9"), None);
        assert_eq!(p(&Conf::BED, "c"), None);
        assert_eq!(p(&Conf::BED, ""), None);
        assert_eq!(p(&Conf::BED, "track name=x"), None);
        assert_eq!(p(&Conf::BED, "c\t1\tx"), None);
        assert_eq!(p(&Conf::GFF, "c\tsrc\tgene\t100\t200\t.\t+"), Some(("c", 99, 200, false)));
        assert_eq!(p(&Conf::GFF, "c\tsrc\tgene\t0\t200"), Some(("c", 0, 200, true)));
        // a NUL separates columns
        assert_eq!(p(&Conf::BED, "c\x003\t4"), Some(("c", 3, 4, false)));
    }

    #[test]
    fn vcf_records_end_as_tabix_ends_them() {
        fn p(s: &str) -> Option<(i64, i64, u8)> {
            let mut warn = 0;
            parse1(&Conf::VCF, s.as_bytes(), &mut warn).map(|v| (v.beg, v.end, warn))
        }
        let rec = |pos: &str, r: &str, info: &str| format!("chr1\t{pos}\t.\t{r}\tA\t50\tPASS\t{info}\tGT\t0|1");
        // a SNP and a deletion: POS plus the length of REF
        assert_eq!(p(&rec("100", "C", ".")), Some((99, 100, 0)));
        assert_eq!(p(&rec("100", "CTTG", "DP=5")), Some((99, 103, 0)));
        // symbolic alleles end at INFO/END, at the start of INFO or after a ';'
        assert_eq!(p(&rec("100", "N", "END=500")), Some((99, 500, 0)));
        assert_eq!(p(&rec("100", "N", "SVTYPE=DEL;END=500;SVLEN=-400")), Some((99, 500, 0)));
        // SVEND= is not END=, but a later ;END= is
        assert_eq!(p(&rec("100", "N", "SVEND=500")), Some((99, 100, 0)));
        assert_eq!(p(&rec("100", "N", "SVEND=7;END=500")), Some((99, 500, 0)));
        // END=. is no END; END in hex, as strtoll(.., 0) reads it
        assert_eq!(p(&rec("100", "N", "END=.")), Some((99, 100, 0)));
        assert_eq!(p(&rec("100", "N", "END=0x200")), Some((99, 512, 0)));
        // an END at or before the begin is ignored, with a warning
        assert_eq!(p(&rec("100", "N", "END=99")), Some((99, 100, BAD_END)));
        assert_eq!(p(&rec("100", "NA", "END=x")), Some((99, 101, BAD_END)));
        assert_eq!(p(&rec("100", "N", "END=100")), Some((99, 100, 0)));
        // no REF: the end stays 1, as tabix leaves it
        assert_eq!(p("chr1\t100\t.\t\tA"), Some((99, 1, 0)));
        assert_eq!(p("chr1\t100"), Some((99, 1, 0)));
        assert_eq!(p("chr1\t0\t.\tA"), Some((0, 1, LOW)));
        assert_eq!(p("chr1\tx\t.\tA"), None);
        // INFO is the last column: it ends at the end of the line
        assert_eq!(p("c\t10\t.\tA\tG\t.\t.\tEND=20"), Some((9, 20, 0)));
    }

    #[test]
    fn contig_lengths_read_as_htslib_reads_them() {
        let l = |s: &str| contig_len(s.as_bytes());
        assert_eq!(l("##contig=<ID=chr1,length=248956422>"), Some(248956422));
        assert_eq!(l("##contig=<ID=chr1, length = 1000>"), Some(1000));
        assert_eq!(l("##contig=<length=010,ID=c>"), Some(10));
        // the first `length`, even inside the ID
        assert_eq!(l("##contig=<ID=length7,length=1000>"), Some(7));
        assert_eq!(l("##contig=<ID=chr1>"), None);
        assert_eq!(l("##contig=<ID=c,length=x>"), Some(0));
        assert_eq!(l("##contig=<ID=c,length=99999999999999999999>"), Some(i64::MAX));
        assert_eq!(l("##INFO=<ID=END,length=5>"), None);
        assert_eq!(l("#CHROM\tPOS"), None);
    }
}
