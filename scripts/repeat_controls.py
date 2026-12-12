"""Positive controls for test 5 (pig-specific repeats).

1. data/repeats/pig_chr18.fa + pig_chr18.truth.tsv
   Pig chromosome 18 and every annotated copy (>= 100 bp) of the pig-specific
   families on it. Searching it with the pig queries measures how many real
   copies of each family (young and old) the search finds.

2. data/repeats/hg38_chr21_spiked.fa + hg38_chr21_spiked.truth.tsv
   Human chr21 with N pig repeat copies inserted at random positions. The
   copies come from pig chromosomes the queries were not drawn from... in
   practice we just exclude the exact query copies, take random copies of the
   pig-specific families, and add 2% random substitutions (about what 10+
   million years on the human lineage would add).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import random

from repeat_queries import COMP, load_genome, rmsk


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-spike", type=int, default=300)
    ap.add_argument("--mut", type=float, default=0.02)
    ap.add_argument("--seed", type=int, default=3)
    args = ap.parse_args()
    rnd = random.Random(args.seed)

    fams = {r["family"] for r in csv.DictReader(open("data/repeats/pig.fa.families.tsv"), delimiter="\t")}
    used = set()
    for line in open("data/repeats/pig.fa"):
        if line[0] == ">":
            used.add(line.rstrip().split("|")[-1])

    copies = []
    for f in rmsk("susScr11"):
        if f[10] in fams and int(f[7]) - int(f[6]) >= 100 and "_" not in f[5]:
            copies.append((f[5], int(f[6]), int(f[7]), f[9], f[10], int(f[2])))

    # 1. pig chr18 truth set
    seqs = load_genome("data/genomes/susScr11.fa.gz", {f"chr{i}" for i in [*range(1, 19), "X", "Y"]})
    with open("data/repeats/pig_chr18.fa", "w") as fh:
        fh.write(">chr18\n" + seqs["chr18"] + "\n")
    with open("data/repeats/pig_chr18.truth.tsv", "w") as fh:
        fh.write("chrom\tstart\tend\tfamily\tmilliDiv\n")
        for ch, s, e, strand, fam, div in copies:
            if ch == "chr18":
                fh.write(f"chr18\t{s}\t{e}\t{fam}\t{div}\n")

    # 2. spiked human chr21
    pool = [c for c in copies if f"{c[0]}:{c[1]}-{c[2]}" not in used and c[0] != "chr18"]
    picks = rnd.sample(pool, args.n_spike)
    inserts = []
    for ch, s, e, strand, fam, div in picks:
        sq = seqs[ch][s:e].upper()
        if strand == "-":
            sq = sq.translate(COMP)[::-1]
        sq = list(sq[:2000])
        for i in range(len(sq)):
            if rnd.random() < args.mut:
                sq[i] = rnd.choice([b for b in "ACGT" if b != sq[i]])
        inserts.append((fam, div, "".join(sq)))
    del seqs

    human = load_genome("data/genomes/hg38.fa.gz", {"chr21"})["chr21"]
    ok_pos = [p for p in range(5_000_000, len(human) - 1000, 997) if "N" not in human[p - 50 : p + 50].upper()]
    pos = sorted(rnd.sample(ok_pos, len(inserts)))
    out, last, shift = [], 0, 0
    truth = []
    for p, (fam, div, sq) in zip(pos, inserts):
        out.append(human[last:p])
        truth.append((p + shift, p + shift + len(sq), fam, div))
        out.append(sq)
        shift += len(sq)
        last = p
    out.append(human[last:])
    with open("data/repeats/hg38_chr21_spiked.fa", "w") as fh:
        fh.write(">chr21_spiked\n" + "".join(out) + "\n")
    with open("data/repeats/hg38_chr21_spiked.truth.tsv", "w") as fh:
        fh.write("chrom\tstart\tend\tfamily\tmilliDiv\n")
        for s, e, fam, div in truth:
            fh.write(f"chr21_spiked\t{s}\t{e}\t{fam}\t{div}\n")
    print(f"chr18 copies: {sum(1 for c in copies if c[0] == 'chr18')}, spiked: {len(truth)}")


if __name__ == "__main__":
    main()
