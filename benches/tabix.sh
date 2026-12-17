#!/bin/bash
# mmbt index and query against tabix (htslib 1.19): time, peak memory, and
# whether the index (decompressed) and the query output are byte-identical.
# One LSF job, so every number comes from the same node:
#
#   cp target/release/mmbt target/bench/mmbt-$(git rev-parse --short HEAD)
#   cd /lustre/.../mmbt_jobs    # compute nodes cannot write under /software
#   bq -q yesterday -n 6 -m 16G -t 4h -J mmbt_bench_tabix -- \
#     /software/team301/mmbt/benches/tabix.sh /software/team301/mmbt/target/bench/mmbt-<rev> \
#     "$PWD/tabix.$(date +%F).tsv"
# then copy the TSV to benches/results/.
#
# Inputs are made in node-local /tmp and deleted at the end:
#   synth  10M random BED6 lines on 24 chromosomes of 50-250 Mb, lengths
#          1 + exponential(300) (as benches/sort_merge.sh), sorted and
#          written as BGZF by `mmbt sort`
#   dust   `mmft dust` intervals of the Adonis annua assembly (dmAdoAnnu1
#          hap1, 14.1 Gb in 7,367 sequences), BGZF by htslib's bgzip; its
#          chromosomes are longer than a .tbi holds (2^29), so CSI only
#   regions  1,000 random 1-based regions of 10 kb on synth's chromosomes
# Each command runs once for the output check and the peak memory
# (/usr/bin/time), then under hyperfine (1 warm-up, $RUNS timed runs).
# A quick check of the script itself: N=20000 RUNS=1 GENOME=small.fa
# BENCH_TMP=<scratch dir> benches/tabix.sh MMBT OUT.tsv
set -euo pipefail
MMBT=$1
OUT=$2
HTS=${HTSLIB:-/software/spack_environments/default/00/opt/spack/linux-ubuntu22.04-x86_64_v3/gcc-13.1.0/htslib-1.19-hxpt23aut2vup2emn26mwq5se7zoxghr/bin}
GENOME=${GENOME:-/lustre/scratch122/tol/data/f/6/0/d/d/9/Adonis_annua/assembly/release/dmAdoAnnu1.hap1.2/insdc/GCA_964200825.2.fa.gz}
MMFT=${MMFT:-/software/team301/user/mb39/.cargo/bin/mmft}
HYPERFINE=${HYPERFINE:-/software/team301/user/mb39/.cargo/bin/hyperfine}
T=${LSB_DJOB_NUMPROC:-6}
RUNS=${RUNS:-5}
N=${N:-10000000}
export TMPDIR=/tmp
W=$(mktemp -d "${BENCH_TMP:-/tmp}/mmbt_bench.XXXXXX")
trap 'rm -rf "$W"' EXIT
cd "$W"

echo "node $(hostname), $T threads, $(nproc) cores; $(uptime)" >&2
"$MMBT" --version >&2
"$HTS/tabix" --version | head -1 >&2

awk -v n="$N" 'BEGIN {
  srand(42)
  for (i = 1; i <= 24; i++) len[i] = int(50e6 + rand() * 200e6)
  for (k = 0; k < n; k++) {
    c = 1 + int(rand() * 24); s = int(rand() * len[c]); l = 1 + int(-log(1 - rand()) * 300)
    printf "chr%d\t%d\t%d\tr%d\t%d\t%s\n", c, s, s + l, k, int(rand() * 1000), (rand() < 0.5 ? "+" : "-")
  } }' > synth.bed
"$MMBT" sort -j "$T" synth.bed --output synth.bed.gz
rm synth.bed
"$MMFT" dust -j "$T" "$GENOME" | "$HTS/bgzip" -@ "$T" > dust.bed.gz
awk 'BEGIN { srand(7); for (k = 0; k < 1000; k++) { c = 1 + int(rand() * 24); s = 1 + int(rand() * 50e6); printf "chr%d:%d-%d\n", c, s, s + 9999 } }' > regions.txt
ls -l ./*.gz >&2

printf 'task\ttool\tthreads\tmean_s\tsd_s\tmin_s\tpeak_rss_mb\tsame_output\tinput_bytes\tnode\n' > "$OUT"

# time_one TASK TOOL THREADS SAME INPUT COMMAND...
time_one() {
  local task=$1 tool=$2 th=$3 same=$4 in=$5
  shift 5
  local rss
  rss=$( { /usr/bin/time -f 'RSS %M' "$@" > /dev/null; } 2>&1 | awk '$1 == "RSS" { print int($2 / 1024) }')
  "$HYPERFINE" -N -w 1 -r "$RUNS" --export-json h.json "$*" >&2
  python3 -c 'import json; r=json.load(open("h.json"))["results"][0]; print("%.3f\t%.3f\t%.3f" % (r["mean"], r["stddev"] or 0, r["min"]))' > h.txt
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$task" "$tool" "$th" "$(cat h.txt)" "$rss" "$same" "$(stat -c %s "$in")	$(hostname)" >> "$OUT"
}

# index TASK FILE [csi]: tabix, then mmbt on 1 and T threads, each on its
# own copy of the file (an index sits beside its file)
index() {
  local task=$1 f=$2 csi=${3:-}
  local ext=.tbi targs=(-f -p bed) margs=(index --force -q)
  if [ -n "$csi" ]; then ext=.csi; targs+=(-C); margs+=(--csi); fi
  cp "$f" t.gz && cp "$f" m.gz
  "$HTS/tabix" "${targs[@]}" t.gz
  local ref
  ref=$("$HTS/bgzip" -dc "t.gz$ext" | md5sum | cut -c1-32)
  time_one "$task" tabix 1 ref t.gz "$HTS/tabix" "${targs[@]}" t.gz
  for th in 1 "$T"; do
    "$MMBT" "${margs[@]}" -j "$th" m.gz
    local same
    same=$("$HTS/bgzip" -dc "m.gz$ext" | md5sum | cut -c1-32)
    [ "$same" = "$ref" ] && same=yes || same=NO
    time_one "$task" mmbt "$th" "$same" m.gz "$MMBT" "${margs[@]}" -j "$th" m.gz
  done
  rm -f t.gz* m.gz*
}

# query TASK FILE REGION...: tabix, then mmbt on 1 and T threads, all with
# tabix's index
query() {
  local task=$1 f=$2
  shift 2
  cp "$f" q.gz
  "$HTS/tabix" -f -p bed q.gz
  local ref same
  ref=$("$HTS/tabix" q.gz "$@" | md5sum | cut -c1-32)
  time_one "$task" tabix 1 ref q.gz "$HTS/tabix" q.gz "$@"
  for th in 1 "$T"; do
    same=$("$MMBT" -q query -j "$th" q.gz "$@" | md5sum | cut -c1-32)
    [ "$same" = "$ref" ] && same=yes || same=NO
    time_one "$task" mmbt "$th" "$same" q.gz "$MMBT" -q query -j "$th" q.gz "$@"
  done
  rm -f q.gz*
}

index index_tbi_synth synth.bed.gz
index index_csi_synth synth.bed.gz csi
index index_csi_dust dust.bed.gz csi
# the same file indexed as CSI for a query of one sequence of dust
cp dust.bed.gz dq.gz && "$HTS/tabix" -f -C -p bed dq.gz
DCHR=$("$HTS/tabix" -l dq.gz | awk 'NR == 1')
for th in 1 "$T"; do
  same=$("$MMBT" -q query -j "$th" dq.gz "$DCHR" | md5sum | cut -c1-32)
  [ "$same" = "$("$HTS/tabix" dq.gz "$DCHR" | md5sum | cut -c1-32)" ] && same=yes || same=NO
  [ "$th" = 1 ] && time_one query_dust_chrom tabix 1 ref dq.gz "$HTS/tabix" dq.gz "$DCHR"
  time_one query_dust_chrom mmbt "$th" "$same" dq.gz "$MMBT" -q query -j "$th" dq.gz "$DCHR"
done
rm -f dq.gz*
mapfile -t REGS < regions.txt
query query_1000_regions synth.bed.gz "${REGS[@]}"
query query_chr1 synth.bed.gz chr1
query query_all synth.bed.gz .
column -t "$OUT" >&2
