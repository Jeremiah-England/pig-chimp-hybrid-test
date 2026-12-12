#!/usr/bin/env bash
# Download UCSC genome FASTAs and verify md5.
set -euo pipefail
cd "$(dirname "$0")/../data/genomes"
for db in "$@"; do
  [ -f "$db.fa.gz.ok" ] && continue
  base=https://hgdownload.soe.ucsc.edu/goldenPath/$db/bigZips
  curl -sS --retry 5 -o "$db.fa.gz" "$base/$db.fa.gz"
  curl -sS -o "$db.md5" "$base/md5sum.txt"
  grep " $db.fa.gz\$" "$db.md5" | md5sum -c --quiet - && touch "$db.fa.gz.ok" && echo "$db ok"
done
