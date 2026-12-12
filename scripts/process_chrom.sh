#!/usr/bin/env bash
# Download, verify and count one chromosome (real data + spike-in controls).
# Usage: scripts/process_chrom.sh chr7
set -euo pipefail
cd "$(dirname "$0")/.."
c=$1
BASE=https://hgdownload.soe.ucsc.edu/goldenPath/hg38/multiz100way/maf
SPIKES=${SPIKES:-"0.0003 0.0001 0.00003"}
f="data/$c.maf.gz"
mkdir -p data results logs
[ -f data/md5sum.txt ] || curl -sS -o data/md5sum.txt "$BASE/md5sum.txt"
if [ ! -f "$f.ok" ]; then
  curl -sS --retry 5 -C - -o "$f" "$BASE/$c.maf.gz" || curl -sS --retry 5 -o "$f" "$BASE/$c.maf.gz"
  (cd data && grep " $c.maf.gz\$" md5sum.txt | md5sum -c --quiet -) && touch "$f.ok"
fi
run() { # out args...
  local out=$1; shift
  [ -s "$out" ] || { uv run python scripts/count_sites.py "$f" "$@" > "$out.tmp" 2>>"logs/$c.log" && mv "$out.tmp" "$out"; }
}
run "results/$c.counts.tsv" &
for s in $SPIKES; do run "results/$c.spike$s.counts.tsv" --spike "$s" & done
wait
echo "$c done"
