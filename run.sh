#!/usr/bin/env bash
# Usage: ./run.sh chr21 [chr22 ...]
set -euo pipefail
cd "$(dirname "$0")"
BASE=https://hgdownload.soe.ucsc.edu/goldenPath/hg38/multiz100way/maf
mkdir -p data results
[ -f data/md5sum.txt ] || curl -sS -o data/md5sum.txt "$BASE/md5sum.txt"
for c in "$@"; do
  f="data/$c.maf.gz"
  if [ ! -f "$f.ok" ]; then
    echo "downloading $c ..."
    curl -sS -o "$f" "$BASE/$c.maf.gz"
    (cd data && grep " $c.maf.gz\$" md5sum.txt | md5sum -c -) && touch "$f.ok"
  fi
  [ -f "results/$c.counts.tsv" ] || uv run python scripts/count_sites.py "$f" > "results/$c.counts.tsv"
  for s in 0.01 0.001 0.0003 0.0001; do
    [ -f "results/$c.spike$s.counts.tsv" ] || uv run python scripts/count_sites.py "$f" --spike $s > "results/$c.spike$s.counts.tsv"
  done
done
counts=(); for c in "$@"; do counts+=("results/$c.counts.tsv"); done
uv run python scripts/summarize.py "${counts[@]}" --mask unmasked --plot results/D_unmasked.png | tee results/summary_unmasked.md
uv run python scripts/summarize.py "${counts[@]}" --mask all | tee results/summary_all.md
