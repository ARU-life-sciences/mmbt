//! Chromosome names, interned once: every record carries a [`ChromId`]
//! (a `u32`), never a name.

use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

/// The id of a chromosome in a [`Chroms`] table.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct ChromId(pub u32);

impl ChromId {
    /// The id as an index into per-chromosome vectors.
    #[inline(always)]
    pub fn idx(self) -> usize {
        self.0 as usize
    }
}

/// A fast hasher for short byte strings (FxHash's word step, with a
/// splitmix64 finish so that names differing only in their last bytes
/// still differ in the low bits the table indexes by).
#[derive(Default, Clone, Copy)]
pub struct NameHasher(u64);

impl NameHasher {
    #[inline(always)]
    fn add(&mut self, w: u64) {
        self.0 = (self.0.rotate_left(5) ^ w).wrapping_mul(0x51_7c_c1_b7_27_22_0a_95);
    }
}

impl Hasher for NameHasher {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let (words, rest) = bytes.as_chunks::<8>();
        for w in words {
            self.add(u64::from_le_bytes(*w));
        }
        if !rest.is_empty() {
            let mut b = [0u8; 8];
            b[..rest.len()].copy_from_slice(rest);
            self.add(u64::from_le_bytes(b));
        }
    }
    #[inline]
    fn write_u8(&mut self, i: u8) {
        self.add(i as u64);
    }
    #[inline]
    fn write_usize(&mut self, i: usize) {
        self.add(i as u64);
    }
    #[inline]
    fn finish(&self) -> u64 {
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
}

/// `HashMap` keyed by names, with [`NameHasher`].
pub type NameMap<V> = HashMap<Box<[u8]>, V, BuildHasherDefault<NameHasher>>;

/// A table of chromosome names: ids are given in the order names are first
/// seen (a genome file's names first, when there is one), so they don't
/// depend on the number of threads.
#[derive(Default, Clone, Debug)]
pub struct Chroms {
    map: NameMap<u32>,
    names: Vec<Box<[u8]>>,
    lens: Vec<Option<u64>>,
}

impl Chroms {
    /// An empty table.
    pub fn new() -> Self {
        Self::default()
    }

    /// The number of chromosomes.
    pub fn len(&self) -> usize {
        self.names.len()
    }

    /// Whether there are none.
    pub fn is_empty(&self) -> bool {
        self.names.is_empty()
    }

    /// The id of `name`, if it is in the table.
    #[inline]
    pub fn get(&self, name: &[u8]) -> Option<ChromId> {
        self.map.get(name).map(|&i| ChromId(i))
    }

    /// The id of `name`, added to the table if new.
    #[inline]
    pub fn intern(&mut self, name: &[u8]) -> ChromId {
        if let Some(&i) = self.map.get(name) {
            return ChromId(i);
        }
        self.push(name, None)
    }

    /// Adds a new name (with its length, from a genome file).
    fn push(&mut self, name: &[u8], len: Option<u64>) -> ChromId {
        let i = u32::try_from(self.names.len()).expect("more than 2^32 chromosomes");
        let b: Box<[u8]> = name.into();
        self.map.insert(b.clone(), i);
        self.names.push(b);
        self.lens.push(len);
        ChromId(i)
    }

    /// Adds a chromosome with its length; false if the name was already
    /// there (the table is unchanged then).
    pub fn add_with_len(&mut self, name: &[u8], len: u64) -> bool {
        if self.map.contains_key(name) {
            return false;
        }
        self.push(name, Some(len));
        true
    }

    /// The name of `id`.
    #[inline]
    pub fn name(&self, id: ChromId) -> &[u8] {
        &self.names[id.idx()]
    }

    /// The length of `id`, if a genome file gave one.
    #[inline]
    pub fn length(&self, id: ChromId) -> Option<u64> {
        self.lens[id.idx()]
    }

    /// Every chromosome's rank in byte-wise order of names: the order of
    /// bedtools' `std::map<string, ...>` (C++ `string` compares as
    /// unsigned bytes, as Rust's `[u8]` does).
    pub fn lex_ranks(&self) -> Vec<u32> {
        let mut ids: Vec<u32> = (0..self.names.len() as u32).collect();
        ids.sort_unstable_by(|&a, &b| self.names[a as usize].cmp(&self.names[b as usize]));
        let mut rank = vec![0u32; ids.len()];
        for (r, &i) in ids.iter().enumerate() {
            rank[i as usize] = r as u32;
        }
        rank
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interns_in_first_seen_order() {
        let mut c = Chroms::new();
        assert_eq!(c.intern(b"chr2"), ChromId(0));
        assert_eq!(c.intern(b"chr1"), ChromId(1));
        assert_eq!(c.intern(b"chr2"), ChromId(0));
        assert_eq!(c.get(b"chr1"), Some(ChromId(1)));
        assert_eq!(c.get(b"chr3"), None);
        assert_eq!(c.name(ChromId(1)), b"chr1");
        assert_eq!(c.len(), 2);
        assert_eq!(c.length(ChromId(0)), None);
    }

    #[test]
    fn genome_lengths_and_duplicates() {
        let mut c = Chroms::new();
        assert!(c.add_with_len(b"a", 10));
        assert!(!c.add_with_len(b"a", 20));
        assert_eq!(c.length(ChromId(0)), Some(10));
        assert_eq!(c.intern(b"b"), ChromId(1));
        assert_eq!(c.length(ChromId(1)), None);
    }

    #[test]
    fn lex_ranks_are_bytewise() {
        let mut c = Chroms::new();
        for n in ["chr10", "chr2", "chr1", "Chr1", "chrX", "chr1_random"] {
            c.intern(n.as_bytes());
        }
        let r = c.lex_ranks();
        let mut by_rank: Vec<&[u8]> = vec![b""; c.len()];
        for i in 0..c.len() {
            by_rank[r[i] as usize] = c.name(ChromId(i as u32));
        }
        assert_eq!(
            by_rank,
            [&b"Chr1"[..], b"chr1", b"chr10", b"chr1_random", b"chr2", b"chrX"]
        );
    }

    #[test]
    fn many_similar_names() {
        // a draft assembly's scaffold names, differing only at the end
        let mut c = Chroms::new();
        for i in 0..200_000u32 {
            assert_eq!(c.intern(format!("scaffold_{i}").as_bytes()), ChromId(i));
        }
        for i in (0..200_000u32).step_by(997) {
            assert_eq!(c.get(format!("scaffold_{i}").as_bytes()), Some(ChromId(i)));
        }
    }

    #[test]
    fn hash_spreads_low_bits() {
        // names that differ only in their last byte must not share low bits
        let mut low = std::collections::HashSet::new();
        for i in 0..64u8 {
            let mut h = NameHasher::default();
            h.write(&[b's', b'c', b'a', b'f', b'f', b'o', b'l', b'd', b'_', b'1', b'0', b'0' + i]);
            low.insert(h.finish() & 0xff);
        }
        assert!(low.len() > 40, "{} distinct low bytes of 64", low.len());
    }
}
