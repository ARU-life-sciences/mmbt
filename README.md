# mmbt

mmbt is a command-line tool and Rust library that sorts, merges and intersects intervals in BED
files as bedtools 2.31.1 does. It indexes and queries BED, GFF and VCF as tabix does. Its output
is theirs, byte for byte: the same lines in the same order, the same number formatting, the same
hits bedtools misses with `-sorted`. It is 5 to 12 times faster than bedtools on one thread, and with
`--sorted` it uses about as little memory.

## Install

```sh
cargo install mmbt                        # the mmbt command
cargo add mmbt --no-default-features      # the library, without the command's dependencies
```

Binaries for Linux and Windows (x86_64) and macOS (Apple Silicon and Intel) are on the
[releases page](https://github.com/ARU-life-sciences/mmbt/releases). Building needs Rust 1.88 or
later. libdeflate and zstd (for the default `zstd` feature) are built from C.

## Usage

```sh
mmbt sort peaks.bed > peaks.sorted.bed                       # bedtools sort -i peaks.bed
mmbt merge peaks.sorted.bed -d 100 -c 5 -o mean > merged.bed # bedtools merge -i ... -d 100 -c 5 -o mean
mmbt join genes.bed repeats.bed > pairs.bed                  # bedtools intersect -a genes.bed -b repeats.bed -wa -wb
mmbt count genes.bed repeats.bed --sorted > counts.bed       # ... -c -sorted: both files sorted
mmbt filter genes.bed repeats.bed --invert > free.bed        # ... -v: genes that overlap no repeat
mmbt sort repeats.bed --output repeats.bed.gz                # sorted BGZF, ready to index
mmbt index repeats.bed.gz                                    # repeats.bed.gz.tbi, as tabix -p bed
mmbt query repeats.bed.gz chr1:10,000-20,000                 # the records in a region, as tabix
```

| mmbt | prints what this bedtools 2.31.1 command prints |
|---|---|
| `mmbt sort F [-g G]` | `bedtools sort -i F [-g G]` |
| `mmbt merge F [-d N] [-s \| -S +] [-c 4,5 -o collapse,mean]` | `bedtools merge -i F ...` (all 23 operations) |
| `mmbt intersect A B` | `bedtools intersect -a A -b B` |
| `mmbt intersect A B --whole` | `... -wa` |
| `mmbt join A B` | `... -wa -wb` |
| `mmbt join A B --part` | `... -wb` |
| `mmbt join A B --bp` | `... -wo` |
| `mmbt join A B --keep-unmatched [--bp]` | `... -loj` (`-wao`) |
| `mmbt filter A B [--invert]` | `... -u` (`-v`) |
| `mmbt count A B` | `... -c` |

| mmbt | does what this tabix (htslib 1.19) command does |
|---|---|
| `mmbt index F [--csi] [--min-shift N]` | `tabix -p bed F [-C] [-m N]` (`-p gff` for `.gff`, `.gff3`, `.gtf` names, `-p vcf` for `.vcf` names or VCF data) |
| `mmbt query F [--header] REGION...` | `tabix [-h] F REGION...` |
| `mmbt query F --list` | `tabix -l F` |

The overlap commands (`intersect`, `join`, `filter`, `count`) all take `-f`, `-F`, `-r`, `-e`,
`-s` and `-S` as bedtools does. They take `--sorted` for `-sorted`, `--sort-hits` for `-sortout`,
`--header` for `-header`, and `-g` for a genome file. `mmbt COMMAND --help` gives the options with
examples. A bedtools command line typed by habit is answered with its mmbt form rather than
misread.

Inputs are BED (0-based, half-open), plain, gzip, BGZF or zstd, recognised from their bytes; `-`
reads stdin. `-j` sets the threads (default: the cores of an LSF job, else up to 8).

Without `--sorted`, B is held in memory and the hits of each A record come in bedtools' (bin)
order; `--sort-hits` orders them by position. With `--sorted`, both files are read as streams, as
bedtools' `-sorted` does, and hits come in B's order.

### Library

Each command is a function that writes what the bedtools command line prints.

```rust
use mmbt::{IntersectOpts, Mode, Out, intersect};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // bedtools intersect -a genes.bed -b repeats.bed -wa -wb -sorted > hits.bed
    let mut opts = IntersectOpts::new(Mode::Join);
    opts.sorted = true;
    let mut out = Out::open("hits.bed", 4)?;
    intersect("genes.bed", "repeats.bed", &mut out, &opts)?;
    out.finish()?;
    Ok(())
}
```

`sort` and `merge` work the same way, with `SortOpts` and `MergeOpts`; `mmbt::tabix` builds and
reads tabix and CSI indexes and queries a file by region. The BED parser is available on its own
(`mmbt::parse::bed`, `mmbt::read_bed`). API docs: [docs.rs/mmbt](https://docs.rs/mmbt).

## Output

- **stdout** carries only the data: the lines bedtools or tabix would print, with no header or
  provenance line of mmbt's own. `--output FILE` writes them to FILE instead (BGZF if the name
  ends in `.gz`). The columns are bedtools'
  ([intersect](https://bedtools.readthedocs.io/en/latest/content/tools/intersect.html)).
- **Indexes:** `mmbt index F` writes `F.tbi`, or `F.csi` with `--csi` (for chromosomes longer
  than 2^29 bases). It is the index tabix writes, the same bytes once decompressed, so tabix,
  bcftools and IGV read it.
- **stderr** says what mmbt is doing: a start line, progress on runs of more than 2 s, and a
  summary with the time, CPU and peak memory (to size an LSF job's memory from).

  ```text
  $ mmbt join as.bed bs.bed --sorted -j 6 > hits.bed
  mmbt 0.2.0 join · started 2026-12-14 00:49:32 UTC · 6 threads · as.bed (37.8 MB), bs.bed (388 MB)
  mmbt done in 1.4s · CPU 4.1s (2.9 cores) · peak memory 210 MB
  ```

  `-q` keeps only warnings and errors, `--verbose` adds details, `--log FILE` keeps everything, and
  `MM_LOG=quiet|normal|verbose|debug` sets the level for a pipeline. There is no `-v` for this:
  `filter -v` is `--invert`, as in bedtools.
- **Errors** come last on stderr, as `mmbt: error: FILE:LINE: ...`, saying what is wrong and what
  to change. The exit status is 0 when done, 1 on an error, and 2 for a wrong command line.

## Performance

| Task (data) | bedtools 2.31.1 or tabix 1.19 | mmbt, 1 thread | mmbt, 6 threads |
|---|---|---|---|
| `sort` synth | 26.1 s | 5.0 s | 1.6 s |
| `merge` dust | 12.0 s | 2.5 s | 0.92 s |
| `merge -c 5,4 -o mean,collapse` synth | 21.1 s | 3.6 s | 1.1 s |
| `intersect` synth | 47.8 s | 5.2 s | 2.6 s |
| `count` synth | 39.1 s | 3.2 s | 1.7 s |
| `join --sorted` synth | 9.3 s | 1.3 s | 0.44 s |
| `count --sorted` synth | 3.8 s | 0.73 s | 0.27 s |
| `index` synth | 2.11 s | 1.57 s | 0.55 s |
| `index --csi` dust | 7.58 s | 2.32 s | 1.04 s |
| `query` synth, 1,000 regions of 10 kb | 0.161 s | 0.150 s | 0.070 s |

synth is 10M random BED6 lines on 24 chromosomes; for the overlap commands A is 1M lines and B
10M. dust is the 14.3M low-complexity intervals (`mmft dust`) of the *Adonis annua* assembly
GCA_964200825.2 (14.1 Gb). Times are the mean of 3 runs (5 for tabix) on 6 cores; with
`--sorted`, mmbt needed 5-24 MB on one thread where bedtools needed 13-134 MB. Scripts are in
`benches/`; [docs/benchmarks.md](docs/benchmarks.md) has every row, with memory.

**Correctness.** Every output above is byte-identical to bedtools' or tabix's. Every command is
compared with bedtools 2.31.1 on random inputs built to hit its corner cases. `cargo test` runs 300
cases per command; `examples/fuzz_bedtools.rs` ran over a million `--sorted` cases and over two
million for the other commands, and the last runs found no difference. `index` and `query` are
compared with tabix (htslib 1.19) the same way. [docs/testing.md](docs/testing.md) has the details.

## Limitations

- BED input only for the bedtools commands (no GFF, VCF or BAM), and no `-split`.
- One B file: no `-names`, `-filenames` or `-C`.
- Of bedtools' other commands, no `subtract`, `complement`, `closest`, `coverage`, `window`, ...
- With `--sorted`, the hits bedtools' sweep misses (some next to zero-length records) are missed
  too.
- Where bedtools' sweep may give a wrong answer and still exit 0 (the two files order chromosomes
  differently, or a blank line ends one of them early), mmbt stops with a message instead.
- mmbt differs from tabix where tabix goes wrong. `track` and `browser` lines at the top of a BED
  file are header lines. A query passes over lines that are not records, where tabix stops. The
  region `.` always starts from the first record.
- After an error (exit status 1), part of the output may already be written, as with bedtools.

## More

- [docs/details.md](docs/details.md): the command line in full, with the message a bedtools
  command line gets, and which files `--sorted` never refuses.
- [DESIGN.md](DESIGN.md): how each behaviour of bedtools and tabix was found and matched, every
  place mmbt differs on purpose, and the performance log.

## Citation and related tools

There is no paper: cite the repository and the version used.

- [bedtools](https://github.com/arq5x/bedtools2): Quinlan and Hall (2010), *Bioinformatics* 26:841,
  [doi:10.1093/bioinformatics/btq033](https://doi.org/10.1093/bioinformatics/btq033). mmbt matches
  2.31.1.
- [tabix](https://github.com/samtools/htslib), in HTSlib: Li (2011), *Bioinformatics* 27:718,
  [doi:10.1093/bioinformatics/btq671](https://doi.org/10.1093/bioinformatics/btq671); Bonfield et
  al. (2021), *GigaScience* 10:giab007,
  [doi:10.1093/gigascience/giab007](https://doi.org/10.1093/gigascience/giab007). mmbt matches
  htslib 1.19.
- [cgranges](https://github.com/lh3/cgranges): the layout of mmbt's interval index.
- [bedder-rs](https://github.com/quinlan-lab/bedder-rs): a Rust sweep over sorted interval files.
- [mmft](https://crates.io/crates/mmft) reads the inputs and writes BGZF;
  [mm-io](https://github.com/ARU-life-sciences/mmio) writes the run log.

## Licence

MIT.
