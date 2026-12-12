#!/usr/bin/env bash
# Test 5: search ape genomes for lineage-specific repeats of pig (and cow, dog,
# mouse as controls). Non-L1 families from all four species; L1 from pig and cow.
set -euo pipefail
cd "$(dirname "$0")/.."
B=tools/ncbi-blast-2.17.0+/bin
F="6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen"
T=${THREADS:-12}
mkdir -p results/repeats
cat data/repeats/{pig,cow,dog,mouse}.noL1.fa data/repeats/{pig,cow}.L1.fa > data/repeats/all.queries.fa
run() { # db query out
  [ -s "$3.gz" ] && return
  $B/blastn -task dc-megablast -query "$2" -db "data/blastdb/$1" -evalue 1e-10 -num_threads "$T" \
    -max_target_seqs 100000 -outfmt "$F" | gzip > "$3.tmp.gz" && mv "$3.tmp.gz" "$3.gz"
  echo "$(date +%T) $1 done"
}
run hg38_chr21_spiked data/repeats/all.queries.fa results/repeats/spiked_chr21.hits.tsv
run pig_chr18 data/repeats/pig.fa results/repeats/pig_chr18.hits.tsv
for g in hg38 panTro6 gorGor6 panPan3 hs1; do
  run $g data/repeats/all.queries.fa results/repeats/$g.hits.tsv
done
echo all done
