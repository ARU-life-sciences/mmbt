#!/bin/bash
# mmbt sort and merge against bedtools 2.31.1: time, peak memory, and
# whether the output is byte-identical. One LSF job, so every number comes
# from the same node:
#
#   cp target/release/mmbt target/bench/mmbt-$(git rev-parse --short HEAD)
#   cd /lustre/.../mmbt_jobs    # compute nodes cannot write under /software
#   bq -q yesterday -n 6 -m 48G -t 6h -J mmbt_bench -- \
#     /software/team301/mmbt/benches/sort_merge.sh /software/team301/mmbt/target/bench/mmbt-<rev> \
#     "$PWD/sort_merge.$(date +%F).tsv"
# then copy the TSV to benches/results/.
#
# Inputs are made in node-local /tmp and deleted at the end:
#   synth  10M random BED6 lines on 24 chromosomes of 50-250 Mb, lengths
#          1 + exponential(300), both strands, unsorted (awk, seed 42)
#   dust   `mmft dust` intervals of the Adonis annua assembly (dmAdoAnnu1
#          hap1, 14.1 Gb in 7,367 sequences): in assembly order, which merge
#          accepts as sorted, and shuffled for sort
# Each command runs once for the output check and the peak memory
# (/usr/bin/time), then under hyperfine (1 warm-up, 3 timed runs).
# A quick check of the script itself: N=20000 RUNS=1 GENOME=small.fa
# BENCH_TMP=<scratch dir> benches/sort_merge.sh MMBT OUT.tsv
set -euo pipefail
MMBT=$1
OUT=$2
BT=${BEDTOOLS:-/software/spack_environments/default/00/opt/spack/linux-ubuntu22.04-x86_64_v3/gcc-11.4.0/bedtools2-2.31.1-izpw7trw7mlfs5pgyo77bhtez36slivo/bin/bedtools}
GENOME=${GENOME:-/lustre/scratch122/tol/data/f/6/0/d/d/9/Adonis_annua/assembly/release/dmAdoAnnu1.hap1.2/insdc/GCA_964200825.2.fa.gz}
MMFT=${MMFT:-/software/team301/user/mb39/.cargo/bin/mmft}
HYPERFINE=${HYPERFINE:-/software/team301/user/mb39/.cargo/bin/hyperfine}
T=${LSB_DJOB_NUMPROC:-6}
RUNS=${RUNS:-3}
N=${N:-10000000}
export TMPDIR=/tmp
W=$(mktemp -d "${BENCH_TMP:-/tmp}/mmbt_bench.XXXXXX")
trap 'rm -rf "$W"' EXIT
cd "$W"

echo "node $(hostname), $T threads, $(nproc) cores; $(uptime)" >&2
"$MMBT" --version >&2
"$BT" --version >&2

awk -v n="$N" 'BEGIN {
  srand(42)
  for (i = 1; i <= 24; i++) len[i] = int(50e6 + rand() * 200e6)
  for (k = 0; k < n; k++) {
    c = 1 + int(rand() * 24); s = int(rand() * len[c]); l = 1 + int(-log(1 - rand()) * 300)
    printf "chr%d\t%d\t%d\tr%d\t%d\t%s\n", c, s, s + l, k, int(rand() * 1000), (rand() < 0.5 ? "+" : "-")
  } }' > synth.bed
"$MMBT" sort -j "$T" synth.bed > synth.sorted.bed
"$MMFT" dust -j "$T" "$GENOME" > dust.bed
shuf --random-source=<(yes) dust.bed > dust.shuf.bed
ls -l ./*.bed >&2
wc -l synth.bed dust.bed >&2

printf 'task\ttool\tthreads\tmean_s\tsd_s\tmin_s\tpeak_rss_mb\tsame_output\tinput_lines\tnode\n' > "$OUT"

# bench TASK INPUT BEDTOOLS_ARGS MMBT_ARGS [OTHER_LABEL OTHER_COMMAND]
bench() {
  local task=$1 in=$2 bargs=$3 margs=$4 olabel=${5:-} ocmd=${6:-}
  local lines ref
  lines=$(wc -l < "$in")
  ref=$("$BT" $bargs | md5sum | cut -c1-32)
  local tools=("bedtools|1|$BT $bargs" "mmbt|1|$MMBT $margs -j 1" "mmbt|$T|$MMBT $margs -j $T")
  [ -n "$olabel" ] && tools+=("$olabel|$T|$ocmd")
  for t in "${tools[@]}"; do
    IFS='|' read -r tool th cmd <<< "$t"
    local same rss
    if [ "$tool" = bedtools ]; then
      same=ref
    elif [ "$tool" = mmbt ]; then
      same=$($cmd | md5sum | cut -c1-32)
      [ "$same" = "$ref" ] && same=yes || same=NO
    else
      same=n/a
    fi
    rss=$( { /usr/bin/time -f 'RSS %M' $cmd > /dev/null; } 2>&1 | awk '$1 == "RSS" { print int($2 / 1024) }')
    "$HYPERFINE" -N -w 1 -r "$RUNS" --export-json h.json "$cmd" >&2
    python3 -c 'import json,sys; r=json.load(open("h.json"))["results"][0]; print("%.3f\t%.3f\t%.3f" % (r["mean"], r["stddev"] or 0, r["min"]))' > h.txt
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$task" "$tool" "$th" "$(cat h.txt)" "$rss" "$same" "$lines" "$(hostname)" >> "$OUT"
  done
}

gsort="env LC_ALL=C sort -k1,1 -k2,2n -S 8G --parallel=$T"
bench sort_synth synth.bed "sort -i synth.bed" "sort synth.bed" "gnu_sort" "$gsort synth.bed"
bench sort_dust dust.shuf.bed "sort -i dust.shuf.bed" "sort dust.shuf.bed" "gnu_sort" "$gsort dust.shuf.bed"
bench merge_synth synth.sorted.bed "merge -i synth.sorted.bed" "merge synth.sorted.bed"
bench merge_synth_ops synth.sorted.bed "merge -i synth.sorted.bed -c 5,4 -o mean,collapse" "merge synth.sorted.bed -c 5,4 -o mean,collapse"
bench merge_synth_strands synth.sorted.bed "merge -i synth.sorted.bed -s -c 6 -o count" "merge synth.sorted.bed -s -c 6 -o count"
bench merge_dust dust.bed "merge -i dust.bed" "merge dust.bed"
bench merge_dust_d100 dust.bed "merge -i dust.bed -d 100 -c 1 -o count" "merge dust.bed -d 100 -c 1 -o count"
column -t "$OUT" >&2
