# Changelog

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
