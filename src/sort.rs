//! Sorting that reproduces bedtools' orders exactly.
//!
//! bedtools sorts with `std::sort`, which is not stable: records that
//! compare equal (the same start, in `bedtools sort`) come out in whatever
//! order libstdc++'s introsort leaves them. To print the same bytes, this
//! module carries a line-for-line copy of that algorithm ([`std_sort`]),
//! and of the heap functions behind `std::priority_queue`
//! ([`StdPriorityQueue`]), which `bedtools merge -s` uses.
//!
//! The copy is from libstdc++'s `bits/stl_algo.h` and `bits/stl_heap.h`
//! (`__introsort_loop`, `__unguarded_partition_pivot`,
//! `__move_median_to_first`, `__final_insertion_sort`, `__adjust_heap`,
//! ...), which have been the same since GCC 4.9. Only the comparison
//! results and the moves matter, so it works on any `Copy` element.
//!
//! [`order_by_start`] is the fast path for `bedtools sort`: a radix sort,
//! and the introsort copy only for chromosomes where tied starts hold
//! different lines.

/// libstdc++'s `_S_threshold`.
const THRESHOLD: usize = 16;

/// `std::sort(v.begin(), v.end(), less)`, move for move as libstdc++ does
/// it. `less` must be a strict weak order for the result to be sorted (as
/// in C++); with NaN-style incomparable values it still terminates and
/// gives libstdc++'s answer.
pub fn std_sort<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], mut less: F) {
    let n = v.len();
    if n == 0 {
        return;
    }
    // std::__lg(n) * 2
    let depth = 2 * (usize::BITS - 1 - n.leading_zeros()) as usize;
    introsort_loop(v, 0, n, depth, &mut less);
    final_insertion_sort(v, 0, n, &mut less);
}

fn introsort_loop<T: Copy, F: FnMut(&T, &T) -> bool>(
    v: &mut [T],
    first: usize,
    mut last: usize,
    mut depth: usize,
    less: &mut F,
) {
    while last - first > THRESHOLD {
        if depth == 0 {
            // std::__partial_sort(first, last, last): a heap sort
            make_heap(v, first, last, less);
            sort_heap(v, first, last, less);
            return;
        }
        depth -= 1;
        let cut = unguarded_partition_pivot(v, first, last, less);
        introsort_loop(v, cut, last, depth, less);
        last = cut;
    }
}

fn unguarded_partition_pivot<T: Copy, F: FnMut(&T, &T) -> bool>(
    v: &mut [T],
    first: usize,
    last: usize,
    less: &mut F,
) -> usize {
    let mid = first + (last - first) / 2;
    move_median_to_first(v, first, first + 1, mid, last - 1, less);
    unguarded_partition(v, first + 1, last, first, less)
}

fn move_median_to_first<T: Copy, F: FnMut(&T, &T) -> bool>(
    v: &mut [T],
    result: usize,
    a: usize,
    b: usize,
    c: usize,
    less: &mut F,
) {
    if less(&v[a], &v[b]) {
        if less(&v[b], &v[c]) {
            v.swap(result, b);
        } else if less(&v[a], &v[c]) {
            v.swap(result, c);
        } else {
            v.swap(result, a);
        }
    } else if less(&v[a], &v[c]) {
        v.swap(result, a);
    } else if less(&v[b], &v[c]) {
        v.swap(result, c);
    } else {
        v.swap(result, b);
    }
}

fn unguarded_partition<T: Copy, F: FnMut(&T, &T) -> bool>(
    v: &mut [T],
    mut first: usize,
    mut last: usize,
    pivot: usize,
    less: &mut F,
) -> usize {
    loop {
        while less(&v[first], &v[pivot]) {
            first += 1;
        }
        last -= 1;
        while less(&v[pivot], &v[last]) {
            last -= 1;
        }
        if first >= last {
            return first;
        }
        v.swap(first, last);
        first += 1;
    }
}

fn final_insertion_sort<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], first: usize, last: usize, less: &mut F) {
    if last - first > THRESHOLD {
        insertion_sort(v, first, first + THRESHOLD, less);
        for i in first + THRESHOLD..last {
            unguarded_linear_insert(v, i, less);
        }
    } else {
        insertion_sort(v, first, last, less);
    }
}

fn insertion_sort<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], first: usize, last: usize, less: &mut F) {
    if first == last {
        return;
    }
    for i in first + 1..last {
        if less(&v[i], &v[first]) {
            let val = v[i];
            v.copy_within(first..i, first + 1);
            v[first] = val;
        } else {
            unguarded_linear_insert(v, i, less);
        }
    }
}

fn unguarded_linear_insert<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], mut last: usize, less: &mut F) {
    let val = v[last];
    let mut next = last - 1;
    while less(&val, &v[next]) {
        v[last] = v[next];
        last = next;
        next -= 1;
    }
    v[last] = val;
}

/// `std::make_heap(first, last, less)` on `v[first..last]`.
fn make_heap<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], first: usize, last: usize, less: &mut F) {
    let len = last - first;
    if len < 2 {
        return;
    }
    let mut parent = (len - 2) / 2;
    loop {
        let value = v[first + parent];
        adjust_heap(v, first, parent, len, value, less);
        if parent == 0 {
            return;
        }
        parent -= 1;
    }
}

/// `std::sort_heap(first, last, less)`.
fn sort_heap<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], first: usize, mut last: usize, less: &mut F) {
    while last - first > 1 {
        last -= 1;
        pop_heap_into(v, first, last, last, less);
    }
}

/// `std::__pop_heap(first, last, result)`: the top goes to `result`, and
/// what was at `result` is sifted into `[first, last)`.
fn pop_heap_into<T: Copy, F: FnMut(&T, &T) -> bool>(
    v: &mut [T],
    first: usize,
    last: usize,
    result: usize,
    less: &mut F,
) {
    let value = v[result];
    v[result] = v[first];
    adjust_heap(v, first, 0, last - first, value, less);
}

/// `std::__adjust_heap`.
fn adjust_heap<T: Copy, F: FnMut(&T, &T) -> bool>(
    v: &mut [T],
    first: usize,
    mut hole: usize,
    len: usize,
    value: T,
    less: &mut F,
) {
    let top = hole;
    let mut second = hole;
    while second < (len - 1) / 2 {
        second = 2 * (second + 1);
        if less(&v[first + second], &v[first + second - 1]) {
            second -= 1;
        }
        v[first + hole] = v[first + second];
        hole = second;
    }
    if len & 1 == 0 && second == (len - 2) / 2 {
        second = 2 * (second + 1);
        v[first + hole] = v[first + second - 1];
        hole = second - 1;
    }
    push_heap_inner(v, first, hole, top, value, less);
}

/// `std::__push_heap`.
fn push_heap_inner<T: Copy, F: FnMut(&T, &T) -> bool>(
    v: &mut [T],
    first: usize,
    mut hole: usize,
    top: usize,
    value: T,
    less: &mut F,
) {
    while hole > top {
        let parent = (hole - 1) / 2;
        if !less(&v[first + parent], &value) {
            break;
        }
        v[first + hole] = v[first + parent];
        hole = parent;
    }
    v[first + hole] = value;
}

/// `std::priority_queue<T, std::vector<T>, Less>`: the same pushes and
/// pops give the same `top` as libstdc++, ties included. The top is the
/// greatest element under `less`.
pub struct StdPriorityQueue<T, F> {
    v: Vec<T>,
    less: F,
}

impl<T: Copy, F: FnMut(&T, &T) -> bool> StdPriorityQueue<T, F> {
    /// An empty queue ordered by `less`.
    pub fn new(less: F) -> Self {
        StdPriorityQueue { v: Vec::new(), less }
    }

    /// `push`: `push_back` and `std::push_heap`.
    pub fn push(&mut self, x: T) {
        self.v.push(x);
        let n = self.v.len();
        push_heap_inner(&mut self.v, 0, n - 1, 0, x, &mut self.less);
    }

    /// `top`, or `None` when empty.
    pub fn top(&self) -> Option<&T> {
        self.v.first()
    }

    /// `pop`: `std::pop_heap` and `pop_back`.
    pub fn pop(&mut self) -> Option<T> {
        let n = self.v.len();
        if n == 0 {
            return None;
        }
        if n > 1 {
            pop_heap_into(&mut self.v, 0, n - 1, n - 1, &mut self.less);
        }
        self.v.pop()
    }

    /// The number of elements.
    pub fn len(&self) -> usize {
        self.v.len()
    }

    /// Whether there are none.
    pub fn is_empty(&self) -> bool {
        self.v.is_empty()
    }
}

/// Sorts `keys` by their high 32 bits, keeping the order of equal ones
/// (LSD radix sort on 11-bit digits; digits that are the same in every key
/// are skipped). `tmp` is scratch space.
fn radix_hi32(keys: &mut Vec<u64>, tmp: &mut Vec<u64>) {
    let n = keys.len();
    if n < 256 {
        // the low half is the input position, so a full sort is stable
        keys.sort_unstable();
        return;
    }
    const BITS: u32 = 11;
    const B: usize = 1 << BITS;
    let mut hist = vec![[0u32; B]; 3];
    for &k in keys.iter() {
        let h = (k >> 32) as u32;
        hist[0][(h & 0x7ff) as usize] += 1;
        hist[1][(h >> 11 & 0x7ff) as usize] += 1;
        hist[2][(h >> 22) as usize] += 1;
    }
    tmp.clear();
    tmp.resize(n, 0);
    for (pass, h) in hist.iter_mut().enumerate() {
        let shift = 32 + BITS * pass as u32;
        // a digit shared by every key: nothing to do
        if h.iter().any(|&c| c as usize == n) {
            continue;
        }
        let mut sum = 0u32;
        for c in h.iter_mut() {
            let x = *c;
            *c = sum;
            sum += x;
        }
        for &k in keys.iter() {
            let d = ((k >> shift) & 0x7ff) as usize;
            tmp[h[d] as usize] = k;
            h[d] += 1;
        }
        std::mem::swap(keys, tmp);
    }
}

/// The order `bedtools sort` gives one chromosome's records: their indices
/// in `starts` (which is in input order), as
/// `std::sort(recs, sortByStart)` leaves them. `same_line(i, j)` says
/// whether records `i` and `j` print the same bytes; tied starts whose
/// lines are all the same can then keep any order.
///
/// Fast path: a stable radix sort. Only if some tied starts hold
/// different lines is the introsort copy run, from input order.
pub fn order_by_start(starts: &[u64], same_line: impl Fn(u32, u32) -> bool) -> Vec<u32> {
    let n = starts.len();
    if n <= 1 {
        return (0..n as u32).collect();
    }
    // already strictly increasing: std::sort moves nothing that matters
    if starts.windows(2).all(|w| w[0] < w[1]) {
        return (0..n as u32).collect();
    }
    let small = n <= u32::MAX as usize && starts.iter().all(|&s| s <= u32::MAX as u64);
    if small {
        let mut keys: Vec<u64> = starts.iter().enumerate().map(|(i, &s)| s << 32 | i as u64).collect();
        let mut tmp = Vec::new();
        radix_hi32(&mut keys, &mut tmp);
        if real_ties(&keys, |k| k >> 32, |k| k as u32, &same_line) {
            keys = starts.iter().enumerate().map(|(i, &s)| s << 32 | i as u64).collect();
            std_sort(&mut keys, |a, b| a >> 32 < b >> 32);
        }
        keys.into_iter().map(|k| k as u32).collect()
    } else {
        let mut keys: Vec<u128> =
            starts.iter().enumerate().map(|(i, &s)| (s as u128) << 64 | i as u128).collect();
        keys.sort_unstable();
        if real_ties(&keys, |k| (k >> 64) as u64, |k| k as u32, &same_line) {
            keys = starts.iter().enumerate().map(|(i, &s)| (s as u128) << 64 | i as u128).collect();
            std_sort(&mut keys, |a, b| a >> 64 < b >> 64);
        }
        keys.into_iter().map(|k| k as u32).collect()
    }
}

/// Whether some run of equal starts in the stably sorted `keys` holds
/// lines that differ.
fn real_ties<K: Copy>(
    keys: &[K],
    start: impl Fn(K) -> u64,
    idx: impl Fn(K) -> u32,
    same_line: &impl Fn(u32, u32) -> bool,
) -> bool {
    let mut i = 0;
    while i < keys.len() {
        let s = start(keys[i]);
        let mut j = i + 1;
        while j < keys.len() && start(keys[j]) == s {
            if !same_line(idx(keys[i]), idx(keys[j])) {
                return true;
            }
            j += 1;
        }
        i = j;
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        }
        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }
    }

    #[test]
    fn std_sort_sorts() {
        let mut r = Rng(7);
        for n in (0..300).chain([1000, 5000, 20000]) {
            let range = 1 + r.below(n as u64 + 1);
            let v: Vec<u64> = (0..n).map(|_| r.below(range)).collect();
            let mut a = v.clone();
            std_sort(&mut a, |x, y| x < y);
            let mut b = v.clone();
            b.sort();
            assert_eq!(a, b, "n {n}");
        }
    }

    #[test]
    fn heap_sort_path_sorts() {
        // force depth 0 at once: the partial_sort path sorts on its own
        let mut r = Rng(9);
        for n in [17, 18, 31, 64, 100, 1001] {
            let v: Vec<u64> = (0..n).map(|_| r.below(50)).collect();
            let mut a = v.clone();
            let mut less = |x: &u64, y: &u64| x < y;
            make_heap(&mut a, 0, n, &mut less);
            sort_heap(&mut a, 0, n, &mut less);
            let mut b = v;
            b.sort();
            assert_eq!(a, b);
        }
    }

    // The tie order itself is checked against bedtools sort, which is
    // std::sort with ties, in tests/bedtools.rs.

    #[test]
    fn priority_queue_pops_in_order() {
        let mut r = Rng(3);
        let mut q = StdPriorityQueue::new(|a: &u64, b: &u64| a < b);
        let mut all = Vec::new();
        for _ in 0..500 {
            let x = r.below(100);
            q.push(x);
            all.push(x);
            if r.below(3) == 0 {
                let top = q.pop().unwrap();
                let m = *all.iter().max().unwrap();
                assert_eq!(top, m);
                let p = all.iter().position(|&y| y == m).unwrap();
                all.swap_remove(p);
            }
        }
        assert_eq!(q.len(), all.len());
    }

    #[test]
    fn radix_is_stable_and_sorted() {
        let mut r = Rng(11);
        for n in [0, 1, 255, 256, 1000, 70_000] {
            for range in [1u64, 7, 1 << 20, 1 << 32] {
                let starts: Vec<u64> = (0..n).map(|_| r.below(range)).collect();
                let mut keys: Vec<u64> = starts.iter().enumerate().map(|(i, &s)| s << 32 | i as u64).collect();
                let mut want = keys.clone();
                want.sort();
                radix_hi32(&mut keys, &mut Vec::new());
                assert_eq!(keys, want, "n {n} range {range}");
            }
        }
    }

    #[test]
    fn order_by_start_matches_std_sort() {
        let mut r = Rng(13);
        for case in 0..400 {
            let n = [1, 2, 16, 17, 40, 300, 5000][case % 7];
            let range = [1u64, 3, 100, 1 << 40][r.below(4) as usize];
            let starts: Vec<u64> = (0..n).map(|_| r.below(range)).collect();
            // lines differ unless `dup` says records share one
            let line: Vec<u64> = (0..n).map(|i| if r.below(2) == 0 { starts[i] } else { 1_000_000 + i as u64 }).collect();
            let got = order_by_start(&starts, |i, j| line[i as usize] == line[j as usize]);
            let mut want: Vec<(u64, u32)> = starts.iter().enumerate().map(|(i, &s)| (s, i as u32)).collect();
            std_sort(&mut want, |a, b| a.0 < b.0);
            // the same lines in the same order
            let g: Vec<u64> = got.iter().map(|&i| line[i as usize]).collect();
            let w: Vec<u64> = want.iter().map(|&(_, i)| line[i as usize]).collect();
            assert_eq!(g, w, "case {case}");
        }
    }
}
