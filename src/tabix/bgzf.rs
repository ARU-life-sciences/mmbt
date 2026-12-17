//! BGZF blocks, read the way htslib 1.19's `bgzf.c` reads them, because a
//! tabix index is a list of BGZF virtual offsets and both its writer and
//! its reader compare them: where a line ends (`bgzf_tell` after
//! `bgzf_getline`), and where reading starts again (`bgzf_seek`).
//!
//! A virtual offset is a block's byte offset in the file shifted 16 bits
//! left, OR an offset into that block's uncompressed data. A line that
//! ends with the last byte of a block is followed, in htslib, by the
//! start of the next block (offset 0), not by "the end of this block";
//! [`tell_after`] and [`Cursor`] do the same.

use anyhow::{Context, Result, bail};
use libdeflater::Decompressor;
use std::collections::HashMap;
use std::rc::Rc;

/// A BGZF block header is 18 bytes: gzip's 10, XLEN = 6, and one `BC`
/// subfield holding the block's size less one.
const HEADER: usize = 18;

/// The size, in bytes, of the BGZF block at `at`, as htslib's
/// `check_header` sees it; `None` at the end of the data. Anything else
/// there (another gzip member, other bytes, a truncated block) is an
/// error naming `what`.
pub(crate) fn block_size(data: &[u8], at: usize, what: &str) -> Result<Option<usize>> {
    if at >= data.len() {
        return Ok(None);
    }
    let h = &data[at..];
    if h.len() < HEADER {
        bail!("{what}: the data ends inside a BGZF block header at byte {at} (truncated?)");
    }
    let bgzf = h[0] == 31
        && h[1] == 139
        && h[2] == 8
        && h[3] & 4 != 0
        && u16::from_le_bytes([h[10], h[11]]) == 6
        && h[12] == b'B'
        && h[13] == b'C'
        && u16::from_le_bytes([h[14], h[15]]) == 2;
    if !bgzf {
        if at == 0 {
            bail!(
                "{what} is not BGZF-compressed (plain gzip or not compressed at all), so it cannot be indexed: write it with `mmbt sort IN --output OUT.bed.gz` or `bgzip`"
            );
        }
        bail!("{what}: the bytes at {at} are not a BGZF block (another kind of gzip member, or junk after the data)");
    }
    let size = u16::from_le_bytes([h[16], h[17]]) as usize + 1;
    if size < HEADER + 8 {
        bail!("{what}: invalid BGZF block length at byte {at}");
    }
    if h.len() < size {
        bail!("{what}: the data ends inside the BGZF block at byte {at} (truncated?)");
    }
    Ok(Some(size))
}

/// The uncompressed size of the block at `at` of `size` bytes (its ISIZE).
pub(crate) fn block_isize(data: &[u8], at: usize, size: usize) -> usize {
    let t = &data[at + size - 4..at + size];
    u32::from_le_bytes([t[0], t[1], t[2], t[3]]) as usize
}

/// Inflates the block at `at` of `size` bytes into `out` (resized to its
/// uncompressed size), checking its length and CRC32 as htslib does.
pub(crate) fn inflate(d: &mut Decompressor, data: &[u8], at: usize, size: usize, out: &mut Vec<u8>, what: &str) -> Result<()> {
    out.clear();
    inflate_onto(d, data, at, size, out, what)
}

/// [`inflate`], appending to `out`.
pub(crate) fn inflate_onto(d: &mut Decompressor, data: &[u8], at: usize, size: usize, out: &mut Vec<u8>, what: &str) -> Result<()> {
    let isize = block_isize(data, at, size);
    if isize > 65536 {
        bail!("{what}: the BGZF block at byte {at} says it holds {isize} bytes, more than a block can");
    }
    let t = &data[at + size - 8..at + size - 4];
    let crc = u32::from_le_bytes([t[0], t[1], t[2], t[3]]);
    let start = out.len();
    out.resize(start + isize, 0);
    let out = &mut out[start..];
    let cdata = &data[at + HEADER..at + size - 8];
    let n = d
        .deflate_decompress(cdata, out)
        .map_err(|e| anyhow::anyhow!("{e:?}"))
        .with_context(|| format!("{what}: cannot inflate the BGZF block at byte {at} (corrupt?)"))?;
    if n != isize {
        bail!("{what}: the BGZF block at byte {at} inflates to {n} bytes, not the {isize} it says");
    }
    let mut c = libdeflater::Crc::new();
    c.update(out);
    if c.sum() != crc {
        bail!("{what}: CRC32 checksum mismatch in the BGZF block at byte {at} (corrupt?)");
    }
    Ok(())
}

/// One block of a BGZF file: where it is, how big, and where its data
/// starts in the uncompressed stream.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Block {
    /// byte offset of the block in the file
    pub coff: u64,
    /// its size in the file
    pub csize: u32,
    /// the size of its data
    pub isize: u32,
    /// where its data starts in the uncompressed stream
    pub uoff: u64,
}

/// Every block of the BGZF data `data`, empty ones (the end-of-file
/// marker) included. Only headers and trailers are read.
/// `done(at)` is called after every [`RELEASE_EVERY`] bytes scanned.
pub(crate) fn blocks(data: &[u8], what: &str, mut done: impl FnMut(usize)) -> Result<Vec<Block>> {
    let mut out = Vec::with_capacity(data.len() / 16384 + 1);
    let (mut at, mut uoff) = (0usize, 0u64);
    let mut next = RELEASE_EVERY;
    while let Some(size) = block_size(data, at, what)? {
        if at >= next {
            done(at);
            next = at + RELEASE_EVERY;
        }
        let isize = block_isize(data, at, size);
        if isize > 65536 {
            bail!("{what}: the BGZF block at byte {at} says it holds {isize} bytes, more than a block can");
        }
        out.push(Block { coff: at as u64, csize: size as u32, isize: isize as u32, uoff });
        at += size;
        uoff += isize as u64;
    }
    Ok(out)
}

/// How often a file read in order gives back the pages it has read.
pub(crate) const RELEASE_EVERY: usize = 16 << 20;

/// Drops the pages of `map[from..to]` from the process's memory (on Linux;
/// elsewhere nothing): they stay in the page cache, and are read again if
/// touched. A file read once, in order, then counts for little in the
/// memory LSF measures (resident pages, mapped ones included), whatever
/// its size.
pub(crate) fn release(map: &memmap2::Mmap, from: usize, to: usize) {
    #[cfg(target_os = "linux")]
    if to > from && to <= map.len() {
        // SAFETY: `Mmap::map` maps the file shared and read-only, so a
        // dropped page touched again is read back from the file: the same
        // bytes, as long as the file is not changed while it is read, which
        // every reader of a map assumes (MADV_DONTNEED gives zeros only for
        // anonymous and private maps)
        let _ = unsafe { map.unchecked_advise_range(memmap2::UncheckedAdvice::DontNeed, from, to - from) };
    }
    #[cfg(not(target_os = "linux"))]
    let _ = (map, from, to);
}

/// What `bgzf_tell` returns after `bgzf_getline` has read a line whose
/// last byte (its newline, or its last character at the end of the data)
/// is at uncompressed offset `end - 1`. `k` is a block index at or before
/// that byte's block, moved forward as lines are read in order.
#[inline]
pub(crate) fn tell_after(blocks: &[Block], k: &mut usize, end: u64) -> u64 {
    let q = end - 1;
    while blocks[*k].uoff + blocks[*k].isize as u64 <= q {
        *k += 1;
    }
    let b = &blocks[*k];
    if q + 1 == b.uoff + b.isize as u64 {
        // the line took the block's last byte: htslib moves on to the
        // next block (which may be an empty one)
        (b.coff + b.csize as u64) << 16
    } else {
        b.coff << 16 | (end - b.uoff)
    }
}

/// The most blocks a [`Cursor`] inflates ahead at once, on several threads
/// (4 MB at most, well inside [`CACHE_BYTES`]).
pub(crate) const PREFETCH: usize = 64;

/// A [`Cursor`] over a map gives back the pages it has read once it has
/// read this many bytes since it last did.
const QUERY_RELEASE_EVERY: u64 = 4 << 20;

/// How much inflated data a [`Cursor`] keeps, so that a block read again
/// after a seek (the next region starts in a block the last one read) is
/// not inflated again. tabix keeps 10 MB too.
const CACHE_BYTES: usize = 10 << 20;

/// Reads lines from BGZF data the way htslib's `bgzf_seek`,
/// `bgzf_getline` and `bgzf_tell` do, single-threaded: the same virtual
/// offsets, the same passing over empty blocks, a trailing `\r` dropped.
/// Like htslib, it keeps the blocks it has inflated (up to
/// [`CACHE_BYTES`]), which changes nothing but the time.
pub(crate) struct Cursor<'a> {
    data: &'a [u8],
    /// the map `data` is, if it is one: pages read are given back
    map: Option<&'a memmap2::Mmap>,
    /// the span of the blocks read since pages were last given back, how
    /// many bytes they hold, and how many make the pages go back
    lo: u64,
    hi: u64,
    read: u64,
    every: u64,
    what: &'a str,
    d: Decompressor,
    block: Rc<Vec<u8>>,
    /// blocks with data, by file offset: the data, the offset after the
    /// block, and when it was last used
    cache: HashMap<u64, (Rc<Vec<u8>>, u64, u64)>,
    cached: usize,
    clock: u64,
    /// buffers of blocks dropped from the cache, to inflate into
    spare: Vec<Vec<u8>>,
    /// threads to inflate blocks ahead on; with more than one, a block not
    /// held is read with up to `ahead_n - 1` after it, as far as the block
    /// at `ahead_to`, and `ahead_n` doubles each time (a short read wastes
    /// little, a long one soon reads far ahead)
    threads: usize,
    ahead_to: u64,
    ahead_n: usize,
    ahead_at: u64,
    /// decompressors for the threads reading ahead
    ds: Vec<Decompressor>,
    /// htslib's `block_address`, `block_offset` and `block_length`
    address: u64,
    offset: usize,
    length: usize,
    /// the file position (`bgzf_htell`): just after the last block read
    pos: u64,
}

impl<'a> Cursor<'a> {
    pub fn new(data: &'a [u8], what: &'a str) -> Self {
        Cursor {
            data,
            map: None,
            lo: u64::MAX,
            hi: 0,
            read: 0,
            every: QUERY_RELEASE_EVERY,
            what,
            d: Decompressor::new(),
            block: Rc::default(),
            cache: HashMap::new(),
            cached: 0,
            clock: 0,
            spare: Vec::new(),
            threads: 1,
            ahead_to: 0,
            ahead_n: 1,
            ahead_at: u64::MAX,
            ds: Vec::new(),
            address: 0,
            offset: 0,
            length: 0,
            pos: 0,
        }
    }

    /// A cursor over a file's map, which gives back the pages it has read
    /// (see [`release`]) as it moves forward.
    pub fn over_map(map: &'a memmap2::Mmap, what: &'a str) -> Self {
        Cursor { map: Some(map), ..Cursor::new(map, what) }
    }

    /// Threads to inflate blocks ahead on (1: none ahead).
    pub fn set_threads(&mut self, n: usize) {
        self.threads = n.max(1);
    }

    pub fn threads(&self) -> usize {
        self.threads
    }

    /// Blocks up to the one at `to` (a file offset) are about to be read:
    /// read ahead as far as it, from one block on.
    pub(crate) fn read_ahead_to(&mut self, to: u64) {
        self.ahead_to = to;
        self.ahead_n = 1;
    }

    /// Adds to `out` the blocks from the one at `from` through the one at
    /// `to` (file offsets of block starts) not held already, until `out`
    /// holds `max`. Stops quietly at anything that is not a block: reading
    /// it later says what is wrong.
    pub(crate) fn block_starts(&self, from: u64, to: u64, max: usize, out: &mut Vec<u64>) {
        let mut at = from;
        while at <= to && out.len() < max {
            let Ok(Some(size)) = block_size(self.data, at as usize, self.what) else { break };
            if !self.cache.contains_key(&at) {
                out.push(at);
            }
            at += size as u64;
        }
    }

    /// Inflates the blocks at `starts` on the cursor's threads and keeps
    /// them, so that reading them later costs nothing. A block that fails
    /// is left for reading to report.
    pub(crate) fn prefetch(&mut self, starts: &[u64]) {
        if self.threads < 2 || starts.len() < 2 {
            return;
        }
        let (data, what) = (self.data, self.what);
        let parts = self.threads.min(starts.len());
        let per = starts.len().div_ceil(parts);
        // buffers and decompressors made here, not on the threads, so their
        // memory comes back to this thread's heap and is used again
        let mut work = Vec::with_capacity(parts);
        for part in starts.chunks(per) {
            let bufs: Vec<Vec<u8>> =
                part.iter().map(|_| self.spare.pop().unwrap_or_else(|| Vec::with_capacity(1 << 16))).collect();
            work.push((part, bufs, self.ds.pop().unwrap_or_default()));
        }
        let done: Vec<_> = std::thread::scope(|sc| {
            let hs: Vec<_> = work
                .into_iter()
                .map(|(part, mut bufs, mut d)| {
                    sc.spawn(move || {
                        let mut v = Vec::with_capacity(part.len());
                        for &at in part {
                            let Ok(Some(size)) = block_size(data, at as usize, what) else { break };
                            let mut b = bufs.pop().unwrap_or_default();
                            if inflate(&mut d, data, at as usize, size, &mut b, what).is_err() {
                                bufs.push(b);
                                break;
                            }
                            v.push((at, b, at + size as u64));
                        }
                        (v, bufs, d)
                    })
                })
                .collect();
            hs.into_iter().filter_map(|h| h.join().ok()).collect()
        });
        for (v, bufs, d) in done {
            self.ds.push(d);
            for b in bufs {
                if self.spare.len() < 4 {
                    self.spare.push(b);
                }
            }
            for (at, b, end) in v {
                if b.is_empty() {
                    continue;
                }
                self.passed(at, end);
                self.keep(at, Rc::new(b), end);
            }
        }
    }

    /// The block from `at` to `end` has been read: once the blocks read
    /// since pages were last given back hold [`QUERY_RELEASE_EVERY`]
    /// bytes, the pages of their whole span go back (blocks are kept
    /// inflated, so their pages are not needed again unless one is
    /// dropped and read again).
    fn passed(&mut self, at: u64, end: u64) {
        let Some(m) = self.map else { return };
        self.lo = self.lo.min(at);
        self.hi = self.hi.max(end);
        self.read += end - at;
        if self.read >= self.every {
            release(m, self.lo as usize, self.hi as usize);
            (self.lo, self.hi, self.read) = (u64::MAX, 0, 0);
        }
    }

    /// Keeps the block at `at` (ending at `end`), dropping the ones used
    /// longest ago past [`CACHE_BYTES`].
    fn keep(&mut self, at: u64, block: Rc<Vec<u8>>, end: u64) {
        self.clock += 1;
        self.cached += block.len();
        if let Some(old) = self.cache.insert(at, (block, end, self.clock)) {
            self.cached -= old.0.len();
        }
        while self.cached > CACHE_BYTES {
            let Some(oldest) = self.cache.iter().min_by_key(|e| e.1.2).map(|e| *e.0) else { break };
            let (b, _, _) = self.cache.remove(&oldest).unwrap();
            self.cached -= b.len();
            if let Ok(b) = Rc::try_unwrap(b)
                && self.spare.len() < 4
            {
                self.spare.push(b);
            }
        }
    }

    /// `bgzf_tell`.
    #[inline]
    pub fn tell(&self) -> u64 {
        self.address << 16 | (self.offset as u64 & 0xffff)
    }

    /// `bgzf_seek` to virtual offset `v`: nothing is read until the next
    /// line is.
    pub fn seek(&mut self, v: u64) {
        self.pos = v >> 16;
        self.length = 0;
        self.address = v >> 16;
        self.offset = (v & 0xffff) as usize;
    }

    /// `bgzf_read_block`: the next block with data, passing over empty
    /// ones. At the end of the data, `length` is 0 and the address is left
    /// as it was.
    fn read_block(&mut self) -> Result<()> {
        let mut at = self.pos;
        loop {
            // htslib's load_block_from_cache: only blocks with data are kept
            if let Some(e) = self.cache.get_mut(&at) {
                self.clock += 1;
                e.2 = self.clock;
                self.block = e.0.clone();
                self.pos = e.1;
                break;
            }
            if self.threads > 1 && at <= self.ahead_to && self.ahead_at != at {
                // read ahead: this block and the next ones needed, at once
                self.ahead_at = at;
                let mut v = Vec::new();
                self.block_starts(at, self.ahead_to, self.ahead_n, &mut v);
                self.ahead_n = (self.ahead_n * 2).min((self.threads * 16).min(PREFETCH));
                self.prefetch(&v);
                if self.cache.contains_key(&at) {
                    continue;
                }
            }
            let Some(size) = block_size(self.data, at as usize, self.what)? else {
                self.length = 0;
                return Ok(());
            };
            let mut b = self.spare.pop().unwrap_or_default();
            inflate(&mut self.d, self.data, at as usize, size, &mut b, self.what)?;
            self.pos = at + size as u64;
            self.passed(at, self.pos);
            if !b.is_empty() {
                let b = Rc::new(b);
                self.keep(at, b.clone(), self.pos);
                self.block = b;
                break;
            }
            self.spare.push(b);
            at = self.pos;
        }
        // after a seek (length 0) the offset in the block is kept
        if self.length != 0 {
            self.offset = 0;
        }
        self.address = at;
        self.length = self.block.len();
        Ok(())
    }

    /// `bgzf_getline(fp, '\n', line)`: the next line, without its newline
    /// or a `\r` before it; `false` at the end of the data.
    pub fn getline(&mut self, line: &mut Vec<u8>) -> Result<bool> {
        line.clear();
        let mut ended = false;
        let mut eof = false;
        loop {
            if self.offset >= self.length {
                self.read_block()?;
                if self.length == 0 {
                    eof = true;
                    break;
                }
            }
            if self.offset > self.length {
                bail!("{}: an index offset points past the end of its BGZF block (is the index stale?)", self.what);
            }
            let rest = &self.block[self.offset..self.length];
            let l = match memchr::memchr(b'\n', rest) {
                Some(i) => {
                    ended = true;
                    i
                }
                None => rest.len(),
            };
            line.extend_from_slice(&rest[..l]);
            self.offset += l + 1;
            if self.offset >= self.length {
                self.address = self.pos;
                self.offset = 0;
                self.length = 0;
            }
            if ended {
                break;
            }
        }
        if line.is_empty() && eof {
            return Ok(false);
        }
        if line.last() == Some(&b'\r') {
            line.pop();
        }
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    /// BGZF of `parts`, one block per part (empty parts give empty
    /// blocks), then the end-of-file marker.
    pub(crate) fn bgzf(parts: &[&[u8]]) -> Vec<u8> {
        let mut c = libdeflater::Compressor::new(libdeflater::CompressionLvl::default());
        let mut out = Vec::new();
        for p in parts.iter().chain(std::iter::once(&&b""[..])) {
            let mut z = vec![0u8; c.deflate_compress_bound(p.len())];
            let n = c.deflate_compress(p, &mut z).unwrap();
            let size = HEADER + n + 8;
            out.write_all(&[31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, b'B', b'C', 2, 0]).unwrap();
            out.write_all(&((size - 1) as u16).to_le_bytes()).unwrap();
            out.write_all(&z[..n]).unwrap();
            let mut crc = libdeflater::Crc::new();
            crc.update(p);
            out.write_all(&crc.sum().to_le_bytes()).unwrap();
            out.write_all(&(p.len() as u32).to_le_bytes()).unwrap();
        }
        out
    }

    #[test]
    fn tells_match_the_cursor() {
        // lines ending inside blocks, at a block's end, across blocks, an
        // empty block in the middle, no newline at the end
        let data = bgzf(&[b"ab\ncd", b"e\nfg\n", b"", b"h\r\nij\n", b"k"]);
        let bl = blocks(&data, "t", |_| {}).unwrap();
        let text: Vec<u8> = bl
            .iter()
            .flat_map(|b| {
                let mut v = Vec::new();
                inflate(&mut Decompressor::new(), &data, b.coff as usize, b.csize as usize, &mut v, "t").unwrap();
                v
            })
            .collect();
        assert_eq!(text, b"ab\ncde\nfg\nh\r\nij\nk");
        let mut c = Cursor::new(&data, "t");
        let mut line = Vec::new();
        let (mut k, mut start) = (0, 0u64);
        let mut lines = Vec::new();
        while c.getline(&mut line).unwrap() {
            let end = text[start as usize..].iter().position(|&b| b == b'\n').map_or(text.len() as u64, |i| start + i as u64 + 1);
            assert_eq!(c.tell(), tell_after(&bl, &mut k, end), "line {:?}", String::from_utf8_lossy(&line));
            lines.push(String::from_utf8(line.clone()).unwrap());
            start = end;
        }
        assert_eq!(lines, ["ab", "cde", "fg", "h", "ij", "k"]);
        // "fg\n" ends block 1: the next line starts at block 2 (empty)
        let mut k = 0;
        assert_eq!(tell_after(&bl, &mut k, 10), bl[2].coff << 16);
        // seeking back to a tell reads the same line again
        c.seek(bl[1].coff << 16 | 2);
        assert!(c.getline(&mut line).unwrap());
        assert_eq!(line, b"fg");
        c.seek(bl[2].coff << 16);
        assert!(c.getline(&mut line).unwrap());
        assert_eq!(line, b"h");
    }

    #[test]
    fn cached_blocks_read_as_fresh_ones() {
        // seeks back and forth over every line start: a cursor that has
        // read the blocks before (from its cache) and a new one must read
        // the same lines and tell the same offsets
        let data = bgzf(&[b"ab\ncd", b"e\nfg\n", b"", b"h\r\nij\n", b"k", b"", b"l\nm\n"]);
        let mut starts = vec![0u64];
        let mut c = Cursor::new(&data, "t");
        let mut line = Vec::new();
        while c.getline(&mut line).unwrap() {
            starts.push(c.tell());
        }
        let read2 = |c: &mut Cursor, v: u64| {
            c.seek(v);
            let mut out = Vec::new();
            let mut l = Vec::new();
            for _ in 0..2 {
                let more = c.getline(&mut l).unwrap();
                out.push((more, l.clone(), c.tell()));
            }
            out
        };
        for round in 0..3 {
            for (i, &v) in starts.iter().enumerate() {
                let v = if round == 1 { starts[starts.len() - 1 - i] } else { v };
                assert_eq!(read2(&mut c, v), read2(&mut Cursor::new(&data, "t"), v), "from {v:#x}");
            }
        }
        assert!(!c.cache.is_empty() && c.cache.values().all(|e| !e.0.is_empty()));
    }

    #[test]
    fn pages_given_back_read_the_same() {
        let parts: Vec<Vec<u8>> = (0..40).map(|i| format!("line {i} {}\n", "x".repeat(i * 97)).into_bytes()).collect();
        let refs: Vec<&[u8]> = parts.iter().map(|p| p.as_slice()).collect();
        let data = bgzf(&refs);
        let path = std::env::temp_dir().join(format!("mmbt_release_{}.gz", std::process::id()));
        std::fs::write(&path, &data).unwrap();
        let f = std::fs::File::open(&path).unwrap();
        let map = unsafe { memmap2::Mmap::map(&f) }.unwrap();
        let _ = std::fs::remove_file(&path);
        // every block given back as soon as it is passed, and all of it
        let mut c = Cursor::over_map(&map, "t");
        c.every = 1;
        release(&map, 0, map.len());
        let mut plain = Cursor::new(&data, "t");
        let (mut a, mut b) = (Vec::new(), Vec::new());
        for round in 0..2 {
            c.seek(0);
            plain.seek(0);
            loop {
                let (x, y) = (c.getline(&mut a).unwrap(), plain.getline(&mut b).unwrap());
                assert_eq!((x, &a, c.tell()), (y, &b, plain.tell()), "round {round}");
                if !x {
                    break;
                }
            }
        }
        assert_eq!(c.read, 0);
    }

    #[test]
    fn plain_gzip_and_junk_are_refused() {
        assert!(block_size(b"chr1\t1\t2\n not bgzf at all", 0, "x").unwrap_err().to_string().contains("not BGZF"));
        let mut d = bgzf(&[b"a\n"]);
        d.extend_from_slice(b"junk at the end of the file");
        assert!(blocks(&d, "x", |_| {}).unwrap_err().to_string().contains("not a BGZF block"));
    }
}
