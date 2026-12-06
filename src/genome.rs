//! Genome files: chromosome names and lengths, in the order that defines
//! "sorted" when one is given. A `.fai`, a `chrom<TAB>length` file, or a
//! FASTA with a `.fai` beside it.

use crate::chrom::Chroms;
use crate::num::parse_coord;
use crate::text::Text;
use anyhow::{Context, Result, bail};
use std::path::{Path, PathBuf};

/// Reads a genome file into a new [`Chroms`] table, in file order with
/// lengths. A FASTA (first byte `>`) is read through its `.fai`.
pub fn read_genome(path: &Path) -> Result<Chroms> {
    let text = Text::load(Some(path), 1)?;
    if text.first() == Some(&b'>') {
        let fai = fai_path(path);
        if !fai.is_file() {
            bail!(
                "{} is a FASTA file without an index; make one with `mmft faidx {}`",
                path.display(),
                path.display()
            );
        }
        return read_genome(&fai);
    }
    parse_genome(&text, &path.display().to_string())
}

/// `x.fa` -> `x.fa.fai`.
fn fai_path(fasta: &Path) -> PathBuf {
    let mut s = fasta.as_os_str().to_owned();
    s.push(".fai");
    PathBuf::from(s)
}

/// Parses genome-file text: per line, a name, then a tab (or spaces) and
/// the length; further columns (a `.fai`'s) are ignored. Empty lines and
/// `#` lines are skipped.
pub fn parse_genome(text: &[u8], name: &str) -> Result<Chroms> {
    let mut c = Chroms::new();
    for (i, line) in text.split(|&b| b == b'\n').enumerate() {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if line.is_empty() || line[0] == b'#' {
            continue;
        }
        let mut f = line.split(|&b| b == b'\t' || b == b' ').filter(|f| !f.is_empty());
        let chrom = f.next().expect("line is not empty");
        let len = f
            .next()
            .and_then(parse_coord)
            .with_context(|| format!("{name}:{}: expected a name and a length", i + 1))?;
        if !c.add_with_len(chrom, len) {
            bail!(
                "{name}:{}: chromosome {} is listed twice",
                i + 1,
                String::from_utf8_lossy(chrom)
            );
        }
    }
    Ok(c)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chrom::ChromId;

    #[test]
    fn fai_and_two_column() {
        let c = parse_genome(b"chr2\t300\t6\t60\t61\nchr1\t100\t400\t60\t61\n", "g").unwrap();
        assert_eq!(c.len(), 2);
        assert_eq!(c.name(ChromId(0)), b"chr2");
        assert_eq!(c.length(ChromId(1)), Some(100));
        let c = parse_genome(b"# comment\n\na 5\r\nb\t7", "g").unwrap();
        assert_eq!((c.length(ChromId(0)), c.length(ChromId(1))), (Some(5), Some(7)));
    }

    #[test]
    fn errors_name_the_line() {
        let e = parse_genome(b"a\t5\nb\tx\n", "g.txt").unwrap_err().to_string();
        assert!(e.starts_with("g.txt:2:"), "{e}");
        let e = parse_genome(b"a\t5\na\t6\n", "g.txt").unwrap_err().to_string();
        assert!(e.contains("g.txt:2:") && e.contains("twice"), "{e}");
        assert!(parse_genome(b"a\n", "g").is_err());
    }
}
