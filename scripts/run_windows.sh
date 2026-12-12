#!/usr/bin/env bash
# Run the window scan (tests 2 and 3) on each chromosome as its MAF finishes downloading.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p results/windows
one() {
  c=$1
  until [ -f "data/$c.maf.gz.ok" ]; do sleep 20; done
  [ -s "results/windows/$c.json" ] && return
  uv run python scripts/window_scan.py "data/$c.maf.gz" --chrom "$c" --flagged "results/windows/$c.flagged.tsv" > "results/windows/$c.json.tmp" && mv "results/windows/$c.json.tmp" "results/windows/$c.json" && echo "$c windows done"
}
export -f one
printf '%s\n' chrY chr21 chr5 chr4 chr3 chr2 chr1 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr22 | xargs -P 3 -I{} bash -c 'one {}'
