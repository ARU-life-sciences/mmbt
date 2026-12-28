#!/bin/bash
# mmbt index and query of a VCF against tabix -p vcf (htslib 1.19): time,
# peak memory, and whether the index (decompressed) and the query output
# are byte-identical. One LSF job, so every number comes from the same node:
#
#   cp target/release/mmbt target/bench/mmbt-$(git rev-parse --short HEAD)
#   cd /lustre/.../mmbt_jobs    # compute nodes cannot write under /software
#   bq -q yesterday -n 6 -m 8G -t 2h -J mmbt_bench_vcf -- \
#     /software/team301/mmbt/benches/tabix_vcf.sh /software/team301/mmbt/target/bench/mmbt-<rev> \
#     "$PWD/tabix_vcf.$(date +%F).tsv"
# then copy the TSV to benches/results/.
#
# The input is made in node-local /tmp and deleted at the end:
#   synth.vcf.gz  $N records (default 5M) on 24 chromosomes of 50-250 Mb
#                 with ##contig lengths, three samples (GT:DP:GQ), 80% SNPs,
#                 15% indels of 1-10 bases (INFO as bcftools call writes it,
#                 about 110 bytes), 5% <DEL> records ending at INFO/END
#                 (1 + exponential(2000) bases on); BGZF by bgzip
#   regions       1,000 random 1-based regions of 10 kb
# Each command runs once for the output check and the peak memory
# (/usr/bin/time), then under hyperfine (1 warm-up, $RUNS timed runs).
# A quick check of the script itself: N=20000 RUNS=1
# BENCH_TMP=<scratch dir> benches/tabix_vcf.sh MMBT OUT.tsv
set -euo pipefail
MMBT=$1
OUT=$2
HTS=${HTSLIB:-/software/spack_environments/default/00/opt/spack/linux-ubuntu22.04-x86_64_v3/gcc-13.1.0/htslib-1.19-hxpt23aut2vup2emn26mwq5se7zoxghr/bin}
HYPERFINE=${HYPERFINE:-/software/team301/user/mb39/.cargo/bin/hyperfine}
T=${LSB_DJOB_NUMPROC:-6}
RUNS=${RUNS:-5}
N=${N:-5000000}
export TMPDIR=/tmp
W=$(mktemp -d "${BENCH_TMP:-/tmp}/mmbt_bench.XXXXXX")
trap 'rm -rf "$W"' EXIT
cd "$W"

echo "node $(hostname), $T threads, $(nproc) cores; $(uptime)" >&2
"$MMBT" --version >&2
"$HTS/tabix" --version | head -1 >&2

awk -v n="$N" 'BEGIN {
  srand(42)
  for (c = 1; c <= 24; c++) { len[c] = int(50e6 + rand() * 200e6); total += len[c] }
  print "##fileformat=VCFv4.2"
  for (c = 1; c <= 24; c++) printf "##contig=<ID=chr%d,length=%d>\n", c, len[c]
  print "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count\">"
  print "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Allele number\">"
  print "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">"
  print "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"Mapping quality\">"
  print "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">"
  print "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"SV length\">"
  print "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">"
  print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
  print "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">"
  print "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">"
  print "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3"
  split("A C G T", b, " ")
  for (c = 1; c <= 24; c++) {
    m = int(n * len[c] / total); gap = len[c] / m; pos = 0
    for (k = 0; k < m; k++) {
      pos += 1 + int(-log(1 - rand()) * gap)
      u = rand(); dp = 10 + int(rand() * 50)
      if (u < 0.8) {
        ref = b[1 + int(rand() * 4)]; alt = b[1 + int(rand() * 4)]
        info = sprintf("DP=%d;VDB=%.4f;SGB=-0.6;RPBZ=%.3f;MQBZ=%.3f;MQSBZ=%.3f;BQBZ=%.3f;SCBZ=%.3f;MQ0F=0;AC=%d;AN=6;DP4=%d,%d,%d,%d;MQ=60", dp, rand(), rand() * 4 - 2, rand() * 4 - 2, rand() * 4 - 2, rand() * 4 - 2, rand() * 4 - 2, 1 + int(rand() * 5), dp / 4, dp / 4, dp / 4, dp / 4)
      } else if (u < 0.95) {
        ref = b[1 + int(rand() * 4)]; l = 1 + int(rand() * 10); alt = ref
        for (j = 0; j < l; j++) ref = ref b[1 + int(rand() * 4)]
        if (rand() < 0.5) { t = ref; ref = alt; alt = t }
        info = sprintf("DP=%d;VDB=%.4f;SGB=-0.6;RPBZ=%.3f;MQBZ=%.3f;MQSBZ=%.3f;BQBZ=%.3f;SCBZ=%.3f;MQ0F=0;AC=%d;AN=6;DP4=%d,%d,%d,%d;MQ=60", dp, rand(), rand() * 4 - 2, rand() * 4 - 2, rand() * 4 - 2, rand() * 4 - 2, rand() * 4 - 2, 1 + int(rand() * 5), dp / 4, dp / 4, dp / 4, dp / 4)
      } else {
        l = 1 + int(-log(1 - rand()) * 2000); ref = "N"; alt = "<DEL>"
        info = sprintf("SVTYPE=DEL;SVLEN=-%d;END=%d;DP=%d", l, pos + l, dp)
      }
      printf "chr%d\t%d\t.\t%s\t%s\t%d\tPASS\t%s\tGT:DP:GQ\t0/1:%d:%d\t0/0:%d:%d\t1/1:%d:%d\n", c, pos, ref, alt, int(rand() * 99), info, dp, int(rand() * 99), dp, int(rand() * 99), dp, int(rand() * 99)
    }
  } }' | "$HTS/bgzip" -@ "$T" > synth.vcf.gz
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

# index TASK [csi]: tabix, then mmbt on 1 and T threads, each on its own
# copy of the file (an index sits beside its file); the preset comes from
# the .vcf.gz name in both tools
index() {
  local task=$1 csi=${2:-}
  local ext=.tbi targs=(-f) margs=(index --force -q)
  if [ -n "$csi" ]; then ext=.csi; targs+=(-C); margs+=(--csi); fi
  cp synth.vcf.gz t.vcf.gz && cp synth.vcf.gz m.vcf.gz
  "$HTS/tabix" "${targs[@]}" t.vcf.gz
  local ref
  ref=$("$HTS/bgzip" -dc "t.vcf.gz$ext" | md5sum | cut -c1-32)
  time_one "$task" tabix 1 ref t.vcf.gz "$HTS/tabix" "${targs[@]}" t.vcf.gz
  for th in 1 "$T"; do
    "$MMBT" "${margs[@]}" -j "$th" m.vcf.gz
    local same
    same=$("$HTS/bgzip" -dc "m.vcf.gz$ext" | md5sum | cut -c1-32)
    [ "$same" = "$ref" ] && same=yes || same=NO
    time_one "$task" mmbt "$th" "$same" m.vcf.gz "$MMBT" "${margs[@]}" -j "$th" m.vcf.gz
  done
  rm -f t.vcf.gz* m.vcf.gz*
}

# query TASK REGION...: tabix, then mmbt on 1 and T threads, all with
# tabix's index
query() {
  local task=$1
  shift
  local ref same
  ref=$("$HTS/tabix" synth.vcf.gz "$@" | md5sum | cut -c1-32)
  time_one "$task" tabix 1 ref synth.vcf.gz "$HTS/tabix" synth.vcf.gz "$@"
  for th in 1 "$T"; do
    same=$("$MMBT" -q query -j "$th" synth.vcf.gz "$@" | md5sum | cut -c1-32)
    [ "$same" = "$ref" ] && same=yes || same=NO
    time_one "$task" mmbt "$th" "$same" synth.vcf.gz "$MMBT" -q query -j "$th" synth.vcf.gz "$@"
  done
}

index index_tbi_vcf
index index_csi_vcf csi
"$HTS/tabix" -f synth.vcf.gz
mapfile -t REGS < regions.txt
query query_vcf_1000_regions "${REGS[@]}"
query query_vcf_chr1 chr1
column -t "$OUT" >&2
