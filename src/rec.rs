//! A record: an interval and where its line is. 32 bytes, `Copy`, no
//! pointers, so millions of them sit in flat vectors.

use crate::chrom::ChromId;

/// Strand, from BED column 6 when it was asked for.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Strand {
    /// `.`, missing, anything but `+`/`-`, or not parsed
    #[default]
    Unknown,
    /// `+`
    Plus,
    /// `-`
    Minus,
}

const OFF_BITS: u32 = 56;
const OFF_MASK: u64 = (1 << OFF_BITS) - 1;
const STRAND_PLUS: u64 = 1 << OFF_BITS;
const STRAND_MINUS: u64 = 2 << OFF_BITS;
const ZERO_LEN: u64 = 4 << OFF_BITS;
const RENUMBER: u64 = 8 << OFF_BITS;
const AFTER_BLANK: u64 = 16 << OFF_BITS;

/// One interval: 0-based half-open `[start, end)` on `chrom`, and the
/// byte range of its line in the input text (without the line end or a
/// `\r` before it).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Rec {
    /// first base, 0-based
    pub start: u64,
    /// one past the last base
    pub end: u64,
    /// line offset (low 56 bits) and flags (high 8)
    pos: u64,
    /// line length in bytes
    pub len: u32,
    /// chromosome
    pub chrom: ChromId,
}

impl Rec {
    /// A record whose line is `len` bytes at offset `off` of its text.
    /// `renumber` says the line can't be printed as it is, because
    /// bedtools would print its numbers differently (leading zeros).
    #[inline(always)]
    pub fn new(
        chrom: ChromId,
        start: u64,
        end: u64,
        off: u64,
        len: u32,
        strand: Strand,
        renumber: bool,
    ) -> Rec {
        debug_assert!(off <= OFF_MASK && start <= end);
        let mut pos = off;
        pos |= match strand {
            Strand::Unknown => 0,
            Strand::Plus => STRAND_PLUS,
            Strand::Minus => STRAND_MINUS,
        };
        if start == end {
            pos |= ZERO_LEN;
        }
        if renumber {
            pos |= RENUMBER;
        }
        Rec { start, end, pos, len, chrom }
    }

    /// Offset of the line in its text.
    #[inline(always)]
    pub fn off(&self) -> u64 {
        self.pos & OFF_MASK
    }

    /// The line, from the text the record was parsed from.
    #[inline(always)]
    pub fn line<'t>(&self, text: &'t [u8]) -> &'t [u8] {
        let o = self.off() as usize;
        &text[o..o + self.len as usize]
    }

    /// Strand (Unknown unless it was parsed).
    #[inline(always)]
    pub fn strand(&self) -> Strand {
        if self.pos & STRAND_PLUS != 0 {
            Strand::Plus
        } else if self.pos & STRAND_MINUS != 0 {
            Strand::Minus
        } else {
            Strand::Unknown
        }
    }

    /// Whether `start == end` (bedtools widens these by a base each side
    /// for overlap tests).
    #[inline(always)]
    pub fn zero_len(&self) -> bool {
        self.pos & ZERO_LEN != 0
    }

    /// Whether bedtools would print this line's coordinates differently
    /// from the text (leading zeros), so it can't be copied as it is.
    #[inline(always)]
    pub fn renumber(&self) -> bool {
        self.pos & RENUMBER != 0
    }

    /// Whether a blank line (empty, or only whitespace) comes between
    /// this record and the one before it in the file. bedtools' newer
    /// reader returns "no record" for such a line, and `merge` takes that
    /// as the end of the input for the interval it is building, so a blank
    /// line splits a merged interval.
    #[inline(always)]
    pub fn after_blank(&self) -> bool {
        self.pos & AFTER_BLANK != 0
    }

    /// The same record, marked as coming after a blank line.
    #[inline(always)]
    pub fn with_after_blank(mut self) -> Rec {
        self.pos |= AFTER_BLANK;
        self
    }

    /// The start bedtools tests overlaps with: one less for a zero-length
    /// record (so `-1` is possible).
    #[inline(always)]
    pub fn wstart(&self) -> i64 {
        self.start as i64 - self.zero_len() as i64
    }

    /// The end bedtools tests overlaps with: one more for a zero-length
    /// record.
    #[inline(always)]
    pub fn wend(&self) -> i64 {
        self.end as i64 + self.zero_len() as i64
    }

    /// Length in bases.
    #[inline(always)]
    pub fn bases(&self) -> u64 {
        self.end - self.start
    }

    /// The same record with its line at offset `off` of another text (a
    /// copy of the line).
    #[inline(always)]
    pub fn with_off(mut self, off: u64) -> Rec {
        debug_assert!(off <= OFF_MASK);
        self.pos = (self.pos & !OFF_MASK) | off;
        self
    }

    /// The same record on another chromosome id (for remapping ids
    /// between tables).
    #[inline(always)]
    pub fn with_chrom(mut self, chrom: ChromId) -> Rec {
        self.chrom = chrom;
        self
    }
}

/// Records in file order, kept in the segments they were parsed in (one
/// per parsing thread), so that joining them never copies. Commands
/// regroup records by chromosome anyway.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct Recs {
    /// the segments, in order; none is empty
    pub segs: Vec<Vec<Rec>>,
}

impl Recs {
    /// From segments in order (empty ones are dropped).
    pub fn from_segs(segs: Vec<Vec<Rec>>) -> Recs {
        Recs { segs: segs.into_iter().filter(|s| !s.is_empty()).collect() }
    }

    /// The number of records.
    pub fn len(&self) -> usize {
        self.segs.iter().map(Vec::len).sum()
    }

    /// Whether there are none.
    pub fn is_empty(&self) -> bool {
        self.segs.is_empty()
    }

    /// Every record, in file order.
    pub fn iter(&self) -> impl Iterator<Item = &Rec> + '_ {
        self.segs.iter().flatten()
    }

    /// The records as one vector (a copy).
    pub fn to_vec(&self) -> Vec<Rec> {
        self.segs.concat()
    }

    /// Records `lo..hi` in file order.
    pub fn range(&self, lo: usize, hi: usize) -> impl Iterator<Item = &Rec> + '_ {
        let mut base = 0;
        self.segs
            .iter()
            .filter_map(move |s| {
                let (a, b) = (base, base + s.len());
                base = b;
                (lo < b && hi > a).then(|| &s[lo.max(a) - a..hi.min(b) - a])
            })
            .flatten()
    }
}

impl std::ops::Index<usize> for Recs {
    type Output = Rec;
    /// The `i`th record (walks the segments: for tests and odd lookups).
    fn index(&self, mut i: usize) -> &Rec {
        for s in &self.segs {
            if i < s.len() {
                return &s[i];
            }
            i -= s.len();
        }
        panic!("record index out of range");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small_and_flags_round_trip() {
        assert_eq!(std::mem::size_of::<Rec>(), 32);
        let r = Rec::new(ChromId(3), 5, 5, (1 << 56) - 1, 9, Strand::Minus, true);
        assert_eq!(r.off(), (1 << 56) - 1);
        assert_eq!(r.strand(), Strand::Minus);
        assert!(r.zero_len() && r.renumber());
        let r = Rec::new(ChromId(0), 1, 9, 0, 3, Strand::Plus, false);
        assert_eq!((r.strand(), r.zero_len(), r.renumber(), r.bases()), (Strand::Plus, false, false, 8));
        let r = r.with_chrom(ChromId(7));
        assert_eq!((r.chrom, r.strand(), r.off()), (ChromId(7), Strand::Plus, 0));
        assert!(!r.after_blank());
        let r = r.with_after_blank();
        assert!(r.after_blank() && r.strand() == Strand::Plus && r.off() == 0 && !r.renumber());
        let r = r.with_off(12345);
        assert!(r.after_blank() && r.strand() == Strand::Plus && r.off() == 12345 && r.len == 3);
        let z = Rec::new(ChromId(0), 0, 0, 0, 1, Strand::Unknown, false);
        assert_eq!((z.wstart(), z.wend(), r.wstart(), r.wend()), (-1, 1, 1, 9));
    }
}
