#!/usr/bin/env bash
# Test 6 (great-ape ancestor vs Old World monkeys) on all autosomes, with spike-ins.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p results/apes logs
jobs() {
  for c in $(seq 1 22); do
    for s in 0 0.0003 0.0001 0.00003; do echo "chr$c $s"; done
  done
}
jobs | xargs -P "${P:-8}" -n 2 sh -c '
  c=$0; s=$1
  if [ "$s" = 0 ]; then out=results/apes/$c.counts.tsv; arg=""; else out=results/apes/$c.spike$s.counts.tsv; arg="--spike $s"; fi
  [ -s "$out" ] || { uv run python scripts/ape_monkey_sites.py data/$c.maf.gz $arg > "$out.tmp" 2>>logs/apes_$c.log && mv "$out.tmp" "$out"; }
'
echo all done
