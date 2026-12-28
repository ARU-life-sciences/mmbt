# How mmbt is tested

Every command is compared with bedtools 2.31.1 on random inputs built to hit its corner cases:
ties, zero-length records, headers, CRLF, blank lines, BED12, odd numbers, unsorted and
differently ordered files. `cargo test` runs 300 cases per command and the fixed cases for each rule
(skipped if bedtools 2.31.1 is not found; `MMBT_BEDTOOLS` names it).
`examples/fuzz_bedtools.rs` runs many more as LSF jobs: for 0.1.0, over a million `--sorted` cases
and over two million for the other commands. Each difference they found was fixed and became a fixed
case, and the last runs found none. [DESIGN.md](../DESIGN.md) records how each behaviour of bedtools was found and
matched, and every place mmbt differs on purpose.

`index` and `query` are compared with tabix (htslib 1.19) the same way (`tests/tabix.rs`, 300
cases; `MMBT_TABIX` names tabix): random BGZF files with blocks of every size, empty blocks,
records on window and block boundaries, zero-length and very long records, octal and hex numbers,
comments, CRLF, GFF, CSI, and VCF (SNPs, indels, `<DEL>` records ending at INFO/END written
every way htslib reads or ignores it, breakends, headers longer than a block, `##contig`
lengths that size a CSI index, the preset picked from a `.vcf.gz` name or the data). The two
index files must be the same bytes once decompressed, each must read back unchanged, and
queries with either index must print what tabix prints.

