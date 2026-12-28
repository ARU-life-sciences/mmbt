# mmbt: the command line in detail

The commands, inputs, threads, run log, errors, bedtools syntax, indexes and `--sorted`, in full.
`mmbt COMMAND --help` lists every option.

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
be BGZF-compressed and sorted: `mmbt sort IN --output OUT.bed.gz` writes one (for a VCF,
`bcftools sort`). A VCF record ends at its INFO/END, or at the end of REF, so a query finds a
structural variant by any base it covers; a CSI index of a VCF is sized from the header's
`##contig` lengths, as tabix sizes it.

Without `--sorted`, B is held in memory, indexed as bedtools indexes it, and the hits of each A
record come in bedtools' (bin) order; `--sort-hits` orders them by position, as `-sortout` does.
With `--sorted`, both files are read as streams and swept through together, as bedtools' `-sorted`
does: hits come in B's order, and the hits bedtools' sweep misses (some next to zero-length
records) are missed too. Where bedtools' sweep may give a wrong answer and still exit 0 (the two
files order chromosomes differently, or a blank line ends one of them early), mmbt stops with a
message instead. Files both sorted by name, or both in the order of a genome file given with `-g`,
without blank lines between records, are never refused.

