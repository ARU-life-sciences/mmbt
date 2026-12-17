# mmbt benchmarks

The dust intervals are `mmft dust` on the *Adonis annua* assembly GCA_964200825.2 (14.1 Gb). The scripts are `benches/sort_merge.sh`, `benches/intersect.sh` and `benches/tabix.sh`; their results are in `benches/results/`.

On 6 cores, mean of 3 runs, every output byte-identical to bedtools'. synth: 10M random BED6
lines; for the overlap commands A is 1M lines and B 10M, on 24 chromosomes. dust: the 14.3M
low-complexity intervals of a 14.1 Gb plant assembly. Details, memory and more rows in
[DESIGN.md](../DESIGN.md#performance-log).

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

