#!/usr/bin/env bash
# Reproduce McCarthy's 40-mer scan for several query species and target genomes.
set -euo pipefail
cd "$(dirname "$0")/.."
KS=kmersweep/target/release/kmersweep
G=data/genomes
OUT=results/boomstick
mkdir -p "$OUT" logs
declare -A QDB=([pig]=susScr11 [cow]=bosTau9 [dog]=canFam6 [mouse]=mm39)
QUERIES=${QUERIES:-"pig cow dog mouse"}
TARGETS=${TARGETS:-"hg38 panPan3 panTro6 hs1 gorGor6"}
waitfor() { until [ -f "$G/$1.fa.gz.ok" ]; do sleep 10; done; }
for q in $QUERIES; do
  db=${QDB[$q]}
  waitfor "$db"
  [ -s "data/$q.queries.tsv" ] || $KS sample "$G/$db.fa.gz" 3000 > "data/$q.queries.tsv" 2> "logs/sample_$q.log"
  echo "$q queries: $(wc -l < data/$q.queries.tsv) ($(cat logs/sample_$q.log 2>/dev/null))"
  for t in $TARGETS; do
    f="$OUT/${q}_vs_$t.segments.tsv"
    [ -s "$f" ] && continue
    waitfor "$t"
    /usr/bin/time -f "%e s wall, %U s cpu, %M KB" $KS search "data/$q.queries.tsv" "$G/$t.fa.gz" > "$f.tmp" 2> "logs/search_${q}_$t.log" && mv "$f.tmp" "$f"
    echo "$q vs $t: $(tail -1 logs/search_${q}_$t.log)"
  done
done
