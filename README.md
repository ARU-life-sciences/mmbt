# mmbt

A minimal, fast interval toolkit in Rust. Each command prints what the matching bedtools 2.31.1
command line prints, byte for byte: the same lines in the same order, the same number formatting,
the same hits bedtools misses with `-sorted`. It is several times faster than bedtools, and with
`--sorted` it uses about as little memory as bedtools does.

```sh
cargo install mmbt    # the mmbt command
cargo add mmbt        # the library
```

Binaries for Linux (x86_64), macOS (Apple Silicon and Intel) and Windows are attached to each
[GitHub release](https://github.com/ARU-life-sciences/mmbt/releases).

## Command line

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
| `mmbt index F [--csi] [--min-shift N]` | `tabix -p bed F [-C] [-m N]` (`-p gff` for `.gff`, `.gff3`, `.gtf` names) |
| `mmbt query F REGION...` | `tabix F REGION...` |
| `mmbt query F --header REGION...` | `tabix -h F REGION...` |
| `mmbt query F --list` | `tabix -l F` |

The overlap commands (`intersect`, `join`, `filter`, `count`) all take `-f`, `-F`, `-r`, `-e`,
`-s` and `-S` as bedtools does, `--sorted` for `-sorted`, `--sort-hits` for `-sortout`, `--header`
for `-header`, and `-g` for a genome file. `mmbt COMMAND --help` gives the options with examples.

- Inputs are BED (0-based, half-open), plain, gzip, BGZF or zstd, recognised from their bytes;
  `-` reads stdin. Output goes to stdout, or to `--output FILE` (BGZF if the name ends in `.gz`).
- `-j` sets the threads (default: `$LSB_DJOB_NUMPROC` in an LSF job, else up to 8).
- stdout carries only the data. stderr says what mmbt is doing, as every mm* tool does: a start
  line, progress on runs of more than 2 s, and a summary with the time, CPU and peak memory (the
  number to size an LSF job's memory from):

  ```text
  $ mmbt join as.bed bs.bed --sorted -j 6 > hits.bed
  mmbt 0.2.0 join · started 2026-12-14 00:49:32 UTC · 6 threads · as.bed (37.8 MB), bs.bed (388 MB)
  mmbt done in 1.4s · CPU 4.1s (2.9 cores) · peak memory 210 MB
  ```

  `-q` keeps stderr to warnings and errors, `--verbose` adds details (records read, the index),
  `--log FILE` writes everything to FILE, and `MM_LOG=quiet|normal|verbose|debug` sets the level
  for a whole pipeline. (mmbt has no `-v` for this: `filter -v` is `--invert`, as in bedtools.)
- Errors come last on stderr, as `mmbt: error: FILE:LINE: ...`, saying what is wrong and what to
  change. The exit status is 0 when done, 1 on an error (part of the output may already be
  written, as with bedtools), and 2 for a wrong command line.
- A bedtools command line typed by habit is answered with its mmbt form rather than misread:

  ```text
  $ mmbt intersect -a a.bed -b b.bed -wa -wb -sorted
  mmbt: `-a`, `-b`, `-wa`, `-wb` and `-sorted` are bedtools' syntax, not mmbt's: ... The same output from mmbt:

      mmbt join a.bed b.bed --sorted
  ```

`mmbt index` writes the index tabix writes: the same bytes once decompressed, so tabix, bcftools,
IGV and other htslib tools read it, and `mmbt query` reads tabix's. `mmbt query` prints what tabix
prints, region by region, byte for byte. `--regions targets.bed` takes each line of a BED file as
a region. With `-j`, indexing inflates and parses blocks on several threads, and a query inflates
blocks ahead of reading on them; the output is the same at any thread count. mmbt differs from
tabix in three places, each where tabix goes wrong: `track` and `browser` lines at the top of a
BED file are header lines (tabix indexes them as records it cannot read, and its queries that
reach them fail); a query passes over lines that are not records (tabix stops with an error); and
the region `.` always starts from the first record. A file to index must
be BGZF-compressed and sorted: `mmbt sort IN --output OUT.bed.gz` writes one.

Without `--sorted`, B is held in memory, indexed as bedtools indexes it, and the hits of each A
record come in bedtools' (bin) order; `--sort-hits` orders them by position, as `-sortout` does.
With `--sorted`, both files are read as streams and swept through together, as bedtools' `-sorted`
does: hits come in B's order, and the hits bedtools' sweep misses (some next to zero-length
records) are missed too. Where bedtools' sweep may give a wrong answer and still exit 0 (the two
files order chromosomes differently, or a blank line ends one of them early), mmbt stops with a
message instead. Files both sorted by name, or both in the order of a genome file given with `-g`,
without blank lines between records, are never refused.

## Speed

On 6 cores, mean of 3 runs, every output byte-identical to bedtools'. synth: 10M random BED6
lines; for the overlap commands A is 1M lines and B 10M, on 24 chromosomes. dust: the 14.3M
low-complexity intervals of a 14.1 Gb plant assembly. Details, memory and more rows in
[DESIGN.md](DESIGN.md#performance-log).

| task | bedtools | mmbt, 1 thread | mmbt, 6 threads |
|---|---|---|---|
| `sort` synth | 26.1 s | 5.0 s | 1.6 s |
| `merge` dust | 12.0 s | 2.5 s | 0.92 s |
| `merge -c 5,4 -o mean,collapse` synth | 21.1 s | 3.6 s | 1.1 s |
| `intersect` synth (unsorted) | 47.8 s | 5.2 s | 2.6 s |
| `join` synth (`-wa -wb`, unsorted) | 51.3 s | 5.5 s | 2.7 s |
| `count` synth (`-c`, unsorted) | 39.1 s | 3.2 s | 1.7 s |
| `join --sorted` synth (`-wa -wb -sorted`) | 9.3 s | 1.3 s | 0.44 s |
| `count --sorted` synth (`-c -sorted`) | 3.8 s | 0.73 s | 0.27 s |

With `--sorted`, mmbt needed 5-24 MB on one thread where bedtools needed 13-134 MB.

Against tabix (htslib 1.19), on the same files (synth compressed as BGZF; dust as CSI, since its
chromosomes are longer than a `.tbi` holds), mean of 5 runs, every output byte-identical:

| task | tabix | mmbt, 1 thread | mmbt, 6 threads |
|---|---|---|---|
| `index` synth | 2.11 s | 1.57 s | 0.55 s |
| `index --csi` dust | 7.58 s | 2.32 s | 1.04 s |
| `query` synth, 1,000 regions of 10 kb | 0.161 s | 0.150 s | 0.070 s |
| `query` synth, one chromosome | 0.111 s | 0.077 s | 0.053 s |
| `query` synth, everything (`.`) | 2.16 s | 1.40 s | 0.88 s |

Indexing on one thread needed 24 MB (synth) and 74 MB (dust), tabix 28 and 78 MB. Results:
`benches/results/tabix.2026-12-16.tsv`.

## Library

Each command is a function writing what the bedtools command line prints:

```rust,no_run
use mmbt::{IntersectOpts, Mode, Out, intersect};

// bedtools intersect -a a.bed -b b.bed -wa -wb -sorted > hits.bed
let mut opts = IntersectOpts::new(Mode::Join);
opts.sorted = true;
let mut out = Out::open("hits.bed", 4)?;
intersect("a.bed", "b.bed", &mut out, &opts)?;
out.finish()?;
```

`sort` and `merge` work the same way, with `SortOpts` and `MergeOpts`; `mmbt::tabix` builds and
reads tabix and CSI indexes and queries a file by region. The BED parser is
available on its own (`mmbt::parse::bed`, `mmbt::read_bed`): records hold their interval,
chromosome id and where their line is, so nothing is copied. For the library alone, depend on it
with `default-features = false`.

## How it is tested

Every command is compared with bedtools 2.31.1 on random inputs built to hit its corner cases:
ties, zero-length records, headers, CRLF, blank lines, BED12, odd numbers, unsorted and
differently ordered files. `cargo test` runs 300 cases per command and the fixed cases for each rule
(skipped if bedtools 2.31.1 is not found; `MMBT_BEDTOOLS` names it).
`examples/fuzz_bedtools.rs` runs many more as LSF jobs: for 0.1.0, over a million `--sorted` cases
and over two million for the other commands. Each difference they found was fixed and became a fixed
case, and the last runs found none. DESIGN.md records how each behaviour of bedtools was found and
matched, and every place mmbt differs on purpose.

`index` and `query` are compared with tabix (htslib 1.19) the same way (`tests/tabix.rs`, 300
cases; `MMBT_TABIX` names tabix): random BGZF files with blocks of every size, empty blocks,
records on window and block boundaries, zero-length and very long records, octal and hex numbers,
comments, CRLF, GFF and CSI. The two index files must be the same bytes once decompressed, each
must read back unchanged, and queries with either index must print what tabix prints.

## Not yet

`-split`, several B files (`-names`, `-filenames`, `-C`), GFF, VCF and BAM input, and the other
bedtools commands (`subtract`, `complement`, `closest`, `coverage`, `window`, ...).

## Licence

MIT.
