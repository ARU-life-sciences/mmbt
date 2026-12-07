//! Overlap queries over one chromosome's intervals: an implicit augmented
//! interval tree (the cgranges layout, Li 2019). The intervals are sorted
//! by start and the sorted array is read as a binary tree: a node at
//! index `i` is at level `k` = the number of trailing one bits of `i`,
//! its children are `i ± 2^(k-1)`, and each node keeps the largest end
//! in its subtree. No pointers: one flat array of 32-byte nodes.
//!
//! Coordinates are `i64`, half-open; a query `[qs, qe)` finds every
//! interval with `start < qe && qs < end`. Callers pass bedtools'
//! widened coordinates (a zero-length interval as `[s-1, e+1)`), so this
//! one test is bedtools' whole overlap rule.

/// One node: an interval, the largest end in its subtree, and what the
/// caller attached to it. 32 bytes, two to a cache line, so a step down
/// the tree reads one line.
#[derive(Debug, Clone, Copy)]
#[repr(C)]
pub struct Node {
    start: i64,
    end: i64,
    /// largest end in the subtree rooted here
    max: i64,
    data: u64,
}

impl Node {
    /// An interval `[start, end)` carrying `data`, which comes back with
    /// each hit.
    #[inline]
    pub fn new(start: i64, end: i64, data: u64) -> Node {
        Node { start, end, max: end, data }
    }
}

/// One chromosome's intervals, ready for queries.
#[derive(Debug, Default, Clone)]
pub struct Tree {
    nodes: Vec<Node>,
    /// the root's level
    root_level: u32,
}

impl Tree {
    /// A tree over intervals in any order, built in place.
    pub fn new(mut nodes: Vec<Node>) -> Tree {
        if !nodes.is_sorted_by_key(|n| n.start) {
            nodes.sort_unstable_by_key(|n| n.start);
        }
        let mut t = Tree { nodes, root_level: 0 };
        t.root_level = t.augment();
        t
    }

    /// The number of intervals.
    pub fn len(&self) -> usize {
        self.nodes.len()
    }

    /// Whether there are none.
    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }

    /// Fills the max-end column bottom up (cgranges' `cr_index_core`) and
    /// returns the root's level.
    fn augment(&mut self) -> u32 {
        let a = &mut self.nodes;
        let n = a.len();
        if n == 0 {
            return 0;
        }
        // leaves (even indices) keep their own end
        let mut last_i = 0usize;
        let mut last = 0i64;
        for i in (0..n).step_by(2) {
            last_i = i;
            last = a[i].end;
        }
        let mut k = 1u32;
        while (1usize << k) <= n {
            let x = 1usize << (k - 1);
            let i0 = (x << 1) - 1;
            let step = x << 2;
            let mut i = i0;
            while i < n {
                let el = a[i - x].max;
                let er = if i + x < n { a[i + x].max } else { last };
                a[i].max = a[i].end.max(el).max(er);
                i += step;
            }
            // last_i moves to its parent
            last_i = if (last_i >> k) & 1 == 1 { last_i - x } else { last_i + x };
            if last_i < n && a[last_i].max > last {
                last = a[last_i].max;
            }
            k += 1;
        }
        k - 1
    }

    /// Calls `hit(data, start, end)` for every interval overlapping
    /// `[qs, qe)`, in start order.
    #[inline]
    pub fn query(&self, qs: i64, qe: i64, mut hit: impl FnMut(u64, i64, i64)) {
        let a = &self.nodes[..];
        let n = a.len();
        if n == 0 {
            return;
        }
        // (node, level, whether its left subtree is done)
        let mut stack = [(0usize, 0u32, false); 64];
        let mut top = 1;
        stack[0] = ((1usize << self.root_level) - 1, self.root_level, false);
        while top > 0 {
            top -= 1;
            let (x, k, left_done) = stack[top];
            if k <= 3 {
                // a small subtree: scan it
                let i0 = x >> k << k;
                let i1 = (i0 + (1 << (k + 1)) - 1).min(n);
                for nd in &a[i0..i1] {
                    if nd.start >= qe {
                        break;
                    }
                    if qs < nd.end {
                        hit(nd.data, nd.start, nd.end);
                    }
                }
            } else if !left_done {
                let y = x - (1 << (k - 1));
                stack[top] = (x, k, true);
                top += 1;
                // the left child, unless nothing under it reaches qs
                if y >= n || a[y].max > qs {
                    stack[top] = (y, k - 1, false);
                    top += 1;
                }
            } else if x < n && a[x].start < qe {
                if qs < a[x].end {
                    hit(a[x].data, a[x].start, a[x].end);
                }
                stack[top] = (x + (1 << (k - 1)), k - 1, false);
                top += 1;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn brute(items: &[(i64, i64, u64)], qs: i64, qe: i64) -> Vec<u64> {
        let mut v: Vec<u64> = items.iter().filter(|&&(s, e, _)| s < qe && qs < e).map(|&(_, _, id)| id).collect();
        v.sort_unstable();
        v
    }

    #[test]
    fn finds_what_a_scan_finds() {
        let mut r = 0x1234_5678_9abc_def1u64;
        let mut next = |m: u64| {
            r ^= r << 13;
            r ^= r >> 7;
            r ^= r << 17;
            r % m
        };
        // every size up to 700 (a missed hit at 676 records was found by
        // the bedtools comparison: the rightmost node's parent was wrong),
        // then some larger ones
        let sizes: Vec<usize> = (0..=700).chain([1023, 1024, 1025, 4095, 5000, 20_000]).collect();
        for (round, &n) in sizes.iter().enumerate() {
            let span = [10, 100, 10_000][round % 3];
            let items: Vec<(i64, i64, u64)> = (0..n)
                .map(|i| {
                    let s = next(span) as i64 - 1;
                    let len = match next(4) {
                        0 => next(3) as i64 + 1,
                        1 => next(span) as i64 + 1,
                        _ => next(span / 10 + 1) as i64 + 1,
                    };
                    (s, s + len, i as u64)
                })
                .collect();
            let t = Tree::new(items.iter().map(|&(s, e, d)| Node::new(s, e, d)).collect());
            for _ in 0..if n > 1000 { 500 } else { 50 } {
                let qs = next(span + 20) as i64 - 10;
                let qe = qs + next(span / 5 + 2) as i64 + 1;
                let mut got = Vec::new();
                let mut prev = i64::MIN;
                t.query(qs, qe, |id, s, _| {
                    assert!(s >= prev, "hits in start order");
                    prev = s;
                    got.push(id);
                });
                got.sort_unstable();
                assert_eq!(got, brute(&items, qs, qe), "n {n} query {qs}..{qe}");
            }
        }
    }
}
