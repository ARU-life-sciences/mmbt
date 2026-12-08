#!/bin/bash
# mmbt intersect, join, filter and count against bedtools intersect 2.31.1:
# time, peak memory, and whether the output is byte-identical. Two sets
# (SETS, default "tree sorted"): `tree`, unsorted inputs, where both tools
# hold B in memory; `sorted`, sorted inputs with bedtools -sorted against
# mmbt --sorted (both stream both files), plus mmbt's tree path on the same
# inputs (mmbt_tree, unless TREE=0; its hits come in bin order, so its
# output is not compared), with OLD=another mmbt binary, that one's
# --sorted too (mmbt_old), and with ALT=VAR=VALUE, mmbt --sorted again
# with that variable set (mmbt_alt). One LSF job, so every number comes
# from the same node:
#
#   cp target/release/mmbt target/bench/mmbt-$(git rev-parse --short HEAD)
#   cd /lustre/.../mmbt_jobs    # compute nodes cannot write under /software
#   bq -q yesterday -n 6 -m 48G -t 8h -J mmbt_bench_ix -- \
#     /software/team301/mmbt/benches/intersect.sh /software/team301/mmbt/target/bench/mmbt-<rev> \
#     "$PWD/intersect.$(date +%F).tsv"
# then copy the TSV to benches/results/.
#
# Inputs are made in node-local /tmp and deleted at the end:
#   synth  A: 1M random BED6 lines, lengths 1 + exponential(2000) (genes,
#          peaks); B: 10M lines, lengths 1 + exponential(300); both on the
#          same 24 chromosomes of 50-250 Mb, both strands, unsorted (awk)
#   dust   `mmft dust` intervals of the Adonis annua assembly (dmAdoAnnu1
#          hap1, 14.1 Gb in 7,367 sequences), and 10 kb windows of it
#          (`mmft windows -b`)
#   sorted the synth files sorted by name, then start (LC_ALL=C sort); the
#          dust files as they come, in the assembly's order, with that
#          order as a genome file (`mmft len`, -g)
# Each command runs once for the output check and the peak memory
# (/usr/bin/time), then under hyperfine (1 warm-up, RUNS timed runs).
# A quick check of the script itself: NA=20000 NB=100000 RUNS=1
# GENOME=small.fa BENCH_TMP=<scratch dir> benches/intersect.sh MMBT OUT.tsv
set -euo pipefail
MMBT=$1
OUT=$2
BT=${BEDTOOLS:-/software/spack_environments/default/00/opt/spack/linux-ubuntu22.04-x86_64_v3/gcc-11.4.0/bedtools2-2.31.1-izpw7trw7mlfs5pgyo77bhtez36slivo/bin/bedtools}
GENOME=${GENOME:-/lustre/scratch122/tol/data/f/6/0/d/d/9/Adonis_annua/assembly/release/dmAdoAnnu1.hap1.2/insdc/GCA_964200825.2.fa.gz}
MMFT=${MMFT:-/software/team301/user/mb39/.cargo/bin/mmft}
HYPERFINE=${HYPERFINE:-/software/team301/user/mb39/.cargo/bin/hyperfine}
T=${LSB_DJOB_NUMPROC:-6}
RUNS=${RUNS:-3}
SETS=${SETS:-tree sorted}
TREE=${TREE:-1}
OLD=${OLD:-}
ALT=${ALT:-}
NA=${NA:-1000000}
NB=${NB:-10000000}
export TMPDIR=/tmp
W=$(mktemp -d "${BENCH_TMP:-/tmp}/mmbt_bench.XXXXXX")
trap 'rm -rf "$W"' EXIT
cd "$W"

echo "node $(hostname), $T threads, $(nproc) cores; $(uptime)" >&2
"$MMBT" --version >&2
"$BT" --version >&2

synth() {
  awk -v n="$1" -v seed="$2" -v mean="$3" 'BEGIN {
    srand(42)
    for (i = 1; i <= 24; i++) len[i] = int(50e6 + rand() * 200e6)
    srand(seed)
    for (k = 0; k < n; k++) {
      c = 1 + int(rand() * 24); s = int(rand() * len[c]); l = 1 + int(-log(1 - rand()) * mean)
      printf "chr%d\t%d\t%d\tr%d\t%d\t%s\n", c, s, s + l, k, int(rand() * 1000), (rand() < 0.5 ? "+" : "-")
    } }'
}
synth "$NA" 7 2000 > a.bed
synth "$NB" 42 300 > b.bed
"$MMFT" dust -j "$T" "$GENOME" > dust.bed
"$MMFT" windows -j "$T" -W 10k -b "$GENOME" > win.bed
if [[ " $SETS " == *" sorted "* ]]; then
  LC_ALL=C sort -k1,1 -k2,2n -S 4G --parallel="$T" a.bed > as.bed
  LC_ALL=C sort -k1,1 -k2,2n -S 4G --parallel="$T" b.bed > bs.bed
  "$MMFT" len "$GENOME" > g.txt
fi
ls -l ./*.bed >&2
wc -l ./*.bed >&2

printf 'task\ttool\tthreads\tmean_s\tsd_s\tmin_s\tpeak_rss_mb\tsame_output\ta_lines\tb_lines\tout_lines\tnode\n' > "$OUT"

# bench TASK A B BEDTOOLS_OPTIONS MMBT_COMMAND MMBT_OPTIONS [TREE_OPTIONS]
# (TREE_OPTIONS: also time mmbt's tree path with these options)
bench() {
  local task=$1 a=$2 b=$3 bopts=$4 mcmd=$5 mopts=$6 topts=${7-}
  local la lb ref nout
  la=$(wc -l < "$a")
  lb=$(wc -l < "$b")
  ref=$("$BT" intersect -a "$a" -b "$b" $bopts | tee >(wc -l > n.txt) | md5sum | cut -c1-32)
  nout=$(cat n.txt)
  local tools=("bedtools|1|$BT intersect -a $a -b $b $bopts" "mmbt|1|$MMBT $mcmd $a $b $mopts -j 1" "mmbt|$T|$MMBT $mcmd $a $b $mopts -j $T")
  [ -n "$ALT" ] && [ -n "$topts" ] && tools+=("mmbt_alt|1|env $ALT $MMBT $mcmd $a $b $mopts -j 1" "mmbt_alt|$T|env $ALT $MMBT $mcmd $a $b $mopts -j $T")
  [ -n "$OLD" ] && [ -n "$topts" ] && tools+=("mmbt_old|1|$OLD $mcmd $a $b $mopts -j 1" "mmbt_old|$T|$OLD $mcmd $a $b $mopts -j $T")
  [ "$TREE" = 1 ] && [ -n "$topts" ] && tools+=("mmbt_tree|1|$MMBT $mcmd $a $b $topts -j 1" "mmbt_tree|$T|$MMBT $mcmd $a $b $topts -j $T")
  for t in "${tools[@]}"; do
    IFS='|' read -r tool th cmd <<< "$t"
    local same rss
    if [ "$tool" = bedtools ]; then
      same=ref
    elif [ "$tool" = mmbt_tree ]; then
      same=-
    else
      same=$($cmd | md5sum | cut -c1-32)
      [ "$same" = "$ref" ] && same=yes || same=NO
    fi
    rss=$( { /usr/bin/time -f 'RSS %M' $cmd > /dev/null; } 2>&1 | awk '$1 == "RSS" { print int($2 / 1024) }')
    "$HYPERFINE" -N -w 1 -r "$RUNS" --export-json h.json "$cmd" >&2
    python3 -c 'import json,sys; r=json.load(open("h.json"))["results"][0]; print("%.3f\t%.3f\t%.3f" % (r["mean"], r["stddev"] or 0, r["min"]))' > h.txt
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$task" "$tool" "$th" "$(cat h.txt)" "$rss" "$same" "$la" "$lb" "$nout" "$(hostname)" >> "$OUT"
  done
}

if [[ " $SETS " == *" tree "* ]]; then
  bench part_synth a.bed b.bed "" intersect ""
  bench whole_synth a.bed b.bed "-wa" intersect "--whole"
  bench join_synth a.bed b.bed "-wa -wb" join ""
  bench join_bp_synth a.bed b.bed "-wo" join "--bp"
  bench left_join_synth a.bed b.bed "-loj" join "--keep-unmatched"
  bench join_frac_synth a.bed b.bed "-wa -wb -f 0.5 -r" join "-f 0.5 -r"
  bench join_strand_synth a.bed b.bed "-wa -wb -s" join "-s"
  bench filter_synth a.bed b.bed "-u" filter ""
  bench filter_invert_synth a.bed b.bed "-v" filter "--invert"
  bench count_synth a.bed b.bed "-c" count ""
  bench count_win_dust win.bed dust.bed "-c" count ""
  bench join_dust_win dust.bed win.bed "-wa -wb" join ""
fi
if [[ " $SETS " == *" sorted "* ]]; then
  bench sorted_part_synth as.bed bs.bed "-sorted" intersect "--sorted" " "
  bench sorted_join_synth as.bed bs.bed "-wa -wb -sorted" join "--sorted" " "
  bench sorted_join_bp_synth as.bed bs.bed "-wo -sorted" join "--bp --sorted" "--bp"
  bench sorted_left_join_synth as.bed bs.bed "-loj -sorted" join "--keep-unmatched --sorted" "--keep-unmatched"
  bench sorted_join_frac_synth as.bed bs.bed "-wa -wb -f 0.5 -r -sorted" join "-f 0.5 -r --sorted" "-f 0.5 -r"
  bench sorted_filter_synth as.bed bs.bed "-u -sorted" filter "--sorted" " "
  bench sorted_filter_invert_synth as.bed bs.bed "-v -sorted" filter "--invert --sorted" "--invert"
  bench sorted_count_synth as.bed bs.bed "-c -sorted" count "--sorted" " "
  bench sorted_count_win_dust win.bed dust.bed "-c -sorted -g g.txt" count "--sorted -g g.txt" " "
  bench sorted_join_dust_win dust.bed win.bed "-wa -wb -sorted -g g.txt" join "--sorted -g g.txt" " "
fi
column -t "$OUT" >&2
