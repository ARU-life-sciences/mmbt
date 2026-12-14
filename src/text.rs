//! Input text. A plain regular file is memory-mapped, and every record
//! borrows its line from the map. Compressed input (gzip, BGZF, zstd,
//! sniffed by mmft) and stdin are read whole into memory by [`Text`], or
//! in chunks of whole lines by [`Chunks`].

use anyhow::{Context, Result};
use mmft::io::input::{self, Compression};
use mmio::log::Unit;
use std::fs::File;
use std::io::{self, Read};
use std::ops::Deref;
use std::path::Path;

/// The whole text of an input, mapped or in memory.
pub enum Text {
    /// a plain regular file, memory-mapped
    Map(memmap2::Mmap),
    /// decompressed or read from a stream
    Owned(Vec<u8>),
}

impl Deref for Text {
    type Target = [u8];
    #[inline]
    fn deref(&self) -> &[u8] {
        match self {
            Text::Map(m) => m,
            Text::Owned(v) => v,
        }
    }
}

/// How an input is named in messages: its path, or "stdin".
pub fn display_name(path: Option<&Path>) -> String {
    match path {
        Some(p) if p.as_os_str() != "-" => p.display().to_string(),
        _ => "stdin".to_string(),
    }
}

/// `path`, or `None` for `-` (stdin).
pub(crate) fn file_or_stdin(path: &Path) -> Option<&Path> {
    (path.as_os_str() != "-").then_some(path)
}

fn is_stdin(path: Option<&Path>) -> bool {
    path.is_none_or(|p| p.as_os_str() == "-")
}

/// The size of `path` if it is a plain (uncompressed) regular file, whose
/// bytes are then the bytes read from it: a progress total.
pub(crate) fn plain_size(path: Option<&Path>) -> Option<u64> {
    let p = path.filter(|_| !is_stdin(path))?;
    let meta = std::fs::metadata(p).ok()?;
    let plain = meta.is_file() && input::file_compression(p).ok()? == Compression::Plain;
    plain.then_some(meta.len())
}

/// The path mmft takes: `-` for stdin.
fn mmft_path(path: Option<&Path>) -> &Path {
    path.unwrap_or(Path::new("-"))
}

impl Text {
    /// The text of `path` (`-` for stdin). A plain regular file is mapped
    /// (it must not be changed while it is read, as with any tool that
    /// maps files); anything else is decompressed on `threads` threads
    /// where the format allows.
    pub fn load(path: impl AsRef<Path>, threads: usize) -> Result<Text> {
        Text::load_at(file_or_stdin(path.as_ref()), threads)
    }

    /// [`Text::load`], with `None` for stdin.
    pub(crate) fn load_at(path: Option<&Path>, threads: usize) -> Result<Text> {
        if let Some(p) = path.filter(|_| !is_stdin(path)) {
            let f = File::open(p).with_context(|| format!("cannot open {}", p.display()))?;
            let meta = f.metadata().with_context(|| format!("cannot read {}", p.display()))?;
            if meta.is_file() {
                if meta.len() == 0 {
                    return Ok(Text::Owned(Vec::new()));
                }
                if input::file_compression(p)? == Compression::Plain {
                    // Safety: a read-only map; as in mmft and other tools
                    // that map their input, the file is assumed not to be
                    // truncated while it is read
                    let m = unsafe { memmap2::Mmap::map(&f) }
                        .with_context(|| format!("cannot map {}", p.display()))?;
                    #[cfg(unix)]
                    let _ = m.advise(memmap2::Advice::Sequential);
                    return Ok(Text::Map(m));
                }
            }
        }
        let (src, _) = input::open(mmft_path(path), threads)?;
        // the bytes as decompressed: the total is unknown (mmft decodes
        // gzip from a map, so the compressed bytes cannot be counted)
        let progress = mmio::log::progress(format!("reading {}", display_name(path)), None, Unit::Bytes);
        let mut v = Vec::new();
        progress
            .reader(src)
            .read_to_end(&mut v)
            .with_context(|| format!("cannot read {}", display_name(path)))?;
        progress.finish();
        Ok(Text::Owned(v))
    }

    /// Text already in memory.
    pub fn from_vec(v: Vec<u8>) -> Text {
        Text::Owned(v)
    }
}

/// Reads a stream in chunks that each end at a line end (the last chunk
/// may lack its final newline), so chunks can be parsed independently.
#[doc(hidden)]
pub struct Chunks {
    src: Box<dyn Read + Send>,
    carry: Vec<u8>,
    size: usize,
    eof: bool,
}

impl Chunks {
    /// Chunks of about `size` bytes from `path` (`None` or `-` for
    /// stdin), decompressed as [`Text::load`] does, the bytes read added to
    /// `progress`.
    pub fn open(path: Option<&Path>, threads: usize, size: usize, progress: &mmio::log::Progress) -> Result<Chunks> {
        let (src, _) = input::open(mmft_path(path), threads)?;
        Ok(Chunks::from_reader(Box::new(progress.reader(src)), size))
    }

    /// Chunks of about `size` bytes from any reader.
    pub fn from_reader(src: Box<dyn Read + Send>, size: usize) -> Chunks {
        Chunks { src, carry: Vec::new(), size: size.max(1), eof: false }
    }

    /// Fills `buf` (cleared first) with the next chunk of whole lines;
    /// false when the input is finished. A line longer than the chunk size
    /// makes a longer chunk.
    pub fn next_into(&mut self, buf: &mut Vec<u8>) -> io::Result<bool> {
        buf.clear();
        buf.append(&mut self.carry);
        // grown for a line longer than the chunk size, for this chunk only
        let mut size = self.size;
        loop {
            if self.eof {
                return Ok(!buf.is_empty());
            }
            let want = size.max(buf.len() + 1);
            let have = buf.len();
            buf.resize(want, 0);
            let mut n = have;
            // fill to the chunk size, or to the end of the input
            while n < want {
                match self.src.read(&mut buf[n..]) {
                    Ok(0) => {
                        self.eof = true;
                        break;
                    }
                    Ok(k) => n += k,
                    Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                    Err(e) => return Err(e),
                }
            }
            buf.truncate(n);
            if self.eof {
                return Ok(!buf.is_empty());
            }
            // keep whole lines; the rest starts the next chunk
            if let Some(i) = memchr::memrchr(b'\n', &buf[have..]) {
                self.carry.extend_from_slice(&buf[have + i + 1..]);
                buf.truncate(have + i + 1);
                return Ok(true);
            }
            // no line end yet: read more into this chunk
            size = size.max(buf.len() * 2);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A reader handing out a few bytes at a time, as pipes do.
    struct Dribble(Vec<u8>, usize, usize);
    impl Read for Dribble {
        fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
            let n = self.2.min(out.len()).min(self.0.len() - self.1);
            out[..n].copy_from_slice(&self.0[self.1..self.1 + n]);
            self.1 += n;
            Ok(n)
        }
    }

    fn chunks_of(data: &[u8], size: usize, step: usize) -> Vec<Vec<u8>> {
        let mut c = Chunks::from_reader(Box::new(Dribble(data.to_vec(), 0, step)), size);
        let mut out = Vec::new();
        let mut buf = Vec::new();
        while c.next_into(&mut buf).unwrap() {
            out.push(buf.clone());
        }
        out
    }

    #[test]
    fn chunks_are_whole_lines_and_lose_nothing() {
        let mut data = Vec::new();
        for i in 0..500 {
            data.extend_from_slice(format!("chr{}\t{}\t{}\n", i % 7, i, i * 3 + 1).as_bytes());
        }
        for size in [1, 2, 7, 16, 100, 4096, 1 << 20] {
            for step in [1, 3, 64, 1 << 16] {
                let cs = chunks_of(&data, size, step);
                assert_eq!(cs.concat(), data, "size {size} step {step}");
                for c in &cs {
                    assert_eq!(c.last(), Some(&b'\n'), "size {size} step {step}");
                }
            }
        }
    }

    #[test]
    fn a_long_line_grows_only_its_own_chunk() {
        // a 5,000-byte line among 20-byte ones, in chunks of 64 bytes
        let short = b"chr1\t100000\t2000000\n";
        let mut data = short.repeat(10);
        data.extend_from_slice(&[b'x'; 4999]);
        data.push(b'\n');
        data.extend_from_slice(&short.repeat(30));
        let cs = chunks_of(&data, 64, 1 << 16);
        assert_eq!(cs.concat(), data);
        let after = cs.iter().position(|c| c.len() > 4999).expect("the long line's chunk") + 1;
        assert!(cs[after..].iter().all(|c| c.len() <= 64 + short.len()), "{:?}", cs.iter().map(|c| c.len()).collect::<Vec<_>>());
    }

    #[test]
    fn last_line_without_newline() {
        let data = b"a\t1\t2\nb\t3\t4";
        for size in [1, 4, 100] {
            let cs = chunks_of(data, size, 2);
            assert_eq!(cs.concat(), data);
            // only the last chunk may end without a newline
            assert!(cs.last().unwrap().ends_with(b"b\t3\t4"));
            for c in &cs[..cs.len() - 1] {
                assert_eq!(c.last(), Some(&b'\n'));
            }
        }
        assert!(chunks_of(b"", 10, 1).is_empty());
    }
}
