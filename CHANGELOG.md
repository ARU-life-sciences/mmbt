# Changelog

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
