# Changelog

## 0.4.0 (Stephania)

- `mmbt index` indexes VCF as `tabix -p vcf` does (`--preset vcf`, or picked from a `.vcf.gz`
  name or a first line starting `##fileformat=VCF`): a record ends at its INFO/END, or at POS plus
  the length of REF, so `mmbt query` finds structural variants by their END too. A CSI index is
  sized from the header's `##contig` lengths, as tabix sizes it. The index is tabix 1.19's, the
  same bytes once decompressed. On a VCF of 5M records, a `.tbi` takes 1.96 s on one thread and
  0.65 s on six (tabix 2.84 s); 1,000 regions 0.129 s and 0.076 s (tabix 0.138 s). Results:
  `benches/results/tabix_vcf.2026-12-28.tsv`.
- `mmbt query -j N` with a `.tbi` reads ahead only the chunks a region will most likely reach. In
  a VCF, half of each region's chunks hold structural variants beyond where reading stops: 1,000
  regions of 10 kb on 6 threads went from 116 to 80 ms (median). Output is unchanged.
- mmft 0.9.0. Nothing changes for mmbt: 0.9.0 only adds to mmft's API.

## 0.3.0 (Athroostachys)

- `mmbt index` and `mmbt query`: tabix (`.tbi`) and CSI (`.csi`) indexes of BGZF-compressed BED
  and GFF files, and queries by region. The index is the one tabix (htslib 1.19) writes, the same
  bytes once decompressed; a query prints what `tabix FILE REGION...` prints. Three differences,
  where tabix goes wrong: leading `track` and `browser` lines are header lines; a query passes
  over lines that are not records; the region `.` always starts at the first record. Faster
  than tabix on one thread, and `-j` uses more: on a 10M-line BED, indexing takes 1.57 s on one
  thread and 0.55 s on six (tabix 2.11 s); on the dust intervals of a 14.1 Gb assembly (CSI),
  2.32 s and 1.04 s (tabix 7.58 s); 1,000 regions 0.150 s and 0.070 s (tabix 0.161 s); the whole
  file 1.40 s and 0.88 s (tabix 2.16 s). Indexing peaks at less memory than tabix on one thread.
  Results: `benches/results/tabix.2026-12-16.tsv`.
- The library has them as `mmbt::tabix`.
- mmft 0.8.0.
- Release binaries for macOS on Apple Silicon again (built on `macos-latest`).

## 0.2.0 (Anthephora)

Output on stdout is unchanged, byte for byte. stderr now carries a run log,
the one every mm* tool shares (mm-io 0.2's `mmio::log`):

- A start line (version, command, start time in UTC, threads, inputs and
  their sizes), progress on runs of more than 2 s (redrawn on a terminal, a
  line every 30 s in an LSF log), and a summary: wall time, CPU time, cores
  used and peak memory. `--output FILE` adds a `wrote FILE (size)` line.
- `-q`/`--quiet` keeps stderr to warnings and errors (and the summary of a
  run that fails); `--verbose` adds the records read from each file and the
  index built, twice for debug lines; `--log FILE` writes everything to FILE
  after a provenance line; `MM_LOG` sets the level for a pipeline. There is
  no `-v` for verbose: `filter -v` stays `--invert`, as bedtools' `-v`. A
  `--log` file that is an input or the output is refused (exit 2).
- Errors now read `mmbt: error: FILE:LINE: ...` (was `mmbt: FILE:LINE:
  ...`) and come after the summary. merge's warning about non-numeric values
  keeps its text.
- mmft 0.7.1, mm-io 0.2.1.
- Counted with valgrind, the logging adds under 0.11% to the instructions
  of intersect, sort and `--sorted`; peak memory is unchanged.

## 0.1.0 (Craspedorhachis)

The first release. Each command prints what the matching bedtools 2.31.1
command line prints, byte for byte:

- `mmbt sort` (`bedtools sort`; `-g` for its `-g` or `-faidx`, `--header`), with the
  order bedtools gives records with equal starts.
- `mmbt merge` (`bedtools merge`): `-d`, `-s`, `-S`, and `-c`/`-o` with all
  23 operations, `--delim` and `--prec`.
- `mmbt intersect`, `join`, `filter` and `count`: the ten output modes of
  `bedtools intersect` (default, `-wa`, `-wa -wb`, `-wb`, `-wo`, `-loj`,
  `-wao`, `-u`, `-v`, `-c`), with `-f`, `-F`, `-r`, `-e`, `-s`, `-S`,
  `-sortout`, `-header` and `-g`. Hits come in bedtools' bin order.
- `--sorted` runs bedtools' `-sorted` sweep step for step, reading both
  files as streams: hits in B's order, the same missed hits, the same
  chromosome-order checks. Where bedtools' sweep may print a wrong answer
  and exit 0 (files that order chromosomes differently, a blank line that
  ends a file early, a freed record printed with `-e -f`), mmbt stops with
  a message saying what to change.

Inputs are BED, plain, gzip, BGZF or zstd, or stdin (`-`); `--output
FILE.gz` writes BGZF. A bedtools command line given to mmbt is answered
with the mmbt command line that prints the same. `mmbt --help` lists
bedtools' command lines beside mmbt's.

In the benchmarks (DESIGN.md), mmbt was 3-13x faster than bedtools on one
thread and 5-27x on six; with `--sorted` it needed 5-24 MB on one thread where bedtools
needed 13-134 MB. Where mmbt differs from bedtools on purpose (inputs
bedtools crashes on or reads wrongly), DESIGN.md says so.

The library has `sort`, `merge` and `intersect` as functions writing to an
`Out`, with `SortOpts`, `MergeOpts` and `IntersectOpts`, and the BED
parser (`read_bed`, `mmbt::parse::bed`).
