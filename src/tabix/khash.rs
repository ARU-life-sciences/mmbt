//! htslib's hash table of bins (klib's `khash.h` as in htslib 1.19, an
//! integer-keyed map), ported line by line. htslib writes an index's bins
//! in the order of this table's buckets, which depends on every insertion
//! and resize along the way; doing the same insertions here gives the
//! same order, so an index mmbt writes is the bytes tabix writes.

const UPPER: f64 = 0.77;

#[inline]
fn isempty(f: &[u32], i: u32) -> bool {
    (f[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 2 != 0
}
#[inline]
fn isdel(f: &[u32], i: u32) -> bool {
    (f[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 1 != 0
}
#[inline]
fn iseither(f: &[u32], i: u32) -> bool {
    (f[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 3 != 0
}
#[inline]
fn set_isempty_false(f: &mut [u32], i: u32) {
    f[(i >> 4) as usize] &= !(2u32 << ((i & 0xf) << 1));
}
#[inline]
fn set_isboth_false(f: &mut [u32], i: u32) {
    f[(i >> 4) as usize] &= !(3u32 << ((i & 0xf) << 1));
}
#[inline]
fn set_isdel_true(f: &mut [u32], i: u32) {
    f[(i >> 4) as usize] |= 1u32 << ((i & 0xf) << 1);
}
fn fsize(m: u32) -> usize {
    if m < 16 { 1 } else { (m >> 4) as usize }
}
fn roundup32(mut x: u32) -> u32 {
    x = x.wrapping_sub(1);
    x |= x >> 1;
    x |= x >> 2;
    x |= x >> 4;
    x |= x >> 8;
    x |= x >> 16;
    x.wrapping_add(1)
}

/// `khash_t(bin)`: u32 keys (hashed as themselves) to values `V`.
pub(crate) struct KHash<V> {
    n_buckets: u32,
    size: u32,
    n_occupied: u32,
    upper_bound: u32,
    flags: Vec<u32>,
    keys: Vec<u32>,
    vals: Vec<V>,
}

impl<V: Default> KHash<V> {
    pub fn new() -> Self {
        KHash { n_buckets: 0, size: 0, n_occupied: 0, upper_bound: 0, flags: Vec::new(), keys: Vec::new(), vals: Vec::new() }
    }

    /// `kh_end`: one past the last bucket.
    pub fn end(&self) -> u32 {
        self.n_buckets
    }

    /// `kh_size`: the keys in the table.
    pub fn len(&self) -> u32 {
        self.size
    }

    /// `kh_exist`: whether bucket `x` holds a key.
    pub fn exist(&self, x: u32) -> bool {
        !iseither(&self.flags, x)
    }

    pub fn key(&self, x: u32) -> u32 {
        self.keys[x as usize]
    }

    #[cfg(test)]
    pub fn val(&self, x: u32) -> &V {
        &self.vals[x as usize]
    }

    pub fn val_mut(&mut self, x: u32) -> &mut V {
        &mut self.vals[x as usize]
    }

    /// `kh_get`: the bucket holding `key`, or [`KHash::end`].
    #[cfg(test)]
    pub fn get(&self, key: u32) -> u32 {
        if self.n_buckets == 0 {
            return 0;
        }
        let mask = self.n_buckets - 1;
        let mut i = key & mask;
        let last = i;
        let mut step = 0u32;
        while !isempty(&self.flags, i) && (isdel(&self.flags, i) || self.keys[i as usize] != key) {
            step += 1;
            i = (i + step) & mask;
            if i == last {
                return self.n_buckets;
            }
        }
        if iseither(&self.flags, i) { self.n_buckets } else { i }
    }

    /// `kh_resize`.
    fn resize(&mut self, new_n: u32) {
        let mut new_n = roundup32(new_n);
        if new_n < 4 {
            new_n = 4;
        }
        if self.size >= (new_n as f64 * UPPER + 0.5) as u32 {
            return; // requested size is too small
        }
        let mut new_flags = vec![0xaaaa_aaaau32; fsize(new_n)];
        if self.n_buckets < new_n {
            self.keys.resize(new_n as usize, 0);
            self.vals.resize_with(new_n as usize, V::default);
        }
        let new_mask = new_n - 1;
        for j in 0..self.n_buckets {
            if iseither(&self.flags, j) {
                continue;
            }
            let mut key = self.keys[j as usize];
            let mut val = std::mem::take(&mut self.vals[j as usize]);
            set_isdel_true(&mut self.flags, j);
            loop {
                // kick-out process, as in cuckoo hashing
                let mut step = 0u32;
                let mut i = key & new_mask;
                while !isempty(&new_flags, i) {
                    step += 1;
                    i = (i + step) & new_mask;
                }
                set_isempty_false(&mut new_flags, i);
                if i < self.n_buckets && !iseither(&self.flags, i) {
                    std::mem::swap(&mut key, &mut self.keys[i as usize]);
                    std::mem::swap(&mut val, &mut self.vals[i as usize]);
                    set_isdel_true(&mut self.flags, i);
                } else {
                    self.keys[i as usize] = key;
                    self.vals[i as usize] = val;
                    break;
                }
            }
        }
        if self.n_buckets > new_n {
            self.keys.truncate(new_n as usize);
            self.vals.truncate(new_n as usize);
        }
        self.flags = new_flags;
        self.n_buckets = new_n;
        self.n_occupied = self.size;
        self.upper_bound = (new_n as f64 * UPPER + 0.5) as u32;
    }

    /// `kh_put`: the bucket for `key`, and whether the key was absent (its
    /// value is then the caller's to set).
    pub fn put(&mut self, key: u32) -> (u32, bool) {
        if self.n_occupied >= self.upper_bound {
            if self.n_buckets > self.size << 1 {
                self.resize(self.n_buckets - 1); // clear "deleted" buckets
            } else {
                self.resize(self.n_buckets + 1); // expand
            }
        }
        let mask = self.n_buckets - 1;
        let mut x = self.n_buckets;
        let mut site = self.n_buckets;
        let mut i = key & mask;
        if isempty(&self.flags, i) {
            x = i;
        } else {
            let last = i;
            let mut step = 0u32;
            while !isempty(&self.flags, i) && (isdel(&self.flags, i) || self.keys[i as usize] != key) {
                if isdel(&self.flags, i) {
                    site = i;
                }
                step += 1;
                i = (i + step) & mask;
                if i == last {
                    x = site;
                    break;
                }
            }
            if x == self.n_buckets {
                x = if isempty(&self.flags, i) && site != self.n_buckets { site } else { i };
            }
        }
        if isempty(&self.flags, x) {
            self.keys[x as usize] = key;
            set_isboth_false(&mut self.flags, x);
            self.size += 1;
            self.n_occupied += 1;
            (x, true)
        } else if isdel(&self.flags, x) {
            self.keys[x as usize] = key;
            set_isboth_false(&mut self.flags, x);
            self.size += 1;
            (x, true)
        } else {
            (x, false)
        }
    }

    /// `kh_del`.
    #[cfg(test)]
    pub fn del(&mut self, x: u32) {
        if x != self.n_buckets && !iseither(&self.flags, x) {
            set_isdel_true(&mut self.flags, x);
            self.size -= 1;
            self.vals[x as usize] = V::default();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_map_that_keeps_khash_order() {
        let mut h: KHash<u32> = KHash::new();
        let mut want = std::collections::HashMap::new();
        let mut x = 7u32;
        for n in 0..5000u32 {
            x = x.wrapping_mul(1_103_515_245).wrapping_add(12345);
            let key = (x >> 8) % 40_000;
            let (b, absent) = h.put(key);
            assert_eq!(absent, !want.contains_key(&key));
            *h.val_mut(b) = n;
            want.insert(key, n);
            if n % 7 == 0 {
                let d = h.get(key);
                h.del(d);
                want.remove(&key);
            }
        }
        assert_eq!(h.len() as usize, want.len());
        for (k, v) in &want {
            let b = h.get(*k);
            assert!(b != h.end() && h.exist(b));
            assert_eq!(h.val(b), v);
        }
        assert_eq!(h.get(123_456), h.end());
        // small keys in a fresh table sit in bucket key & mask, in order
        let mut s: KHash<()> = KHash::new();
        for k in [3, 1, 2] {
            s.put(k);
        }
        let order: Vec<u32> = (0..s.end()).filter(|&b| s.exist(b)).map(|b| s.key(b)).collect();
        assert_eq!(order, [1, 2, 3]);
    }
}
