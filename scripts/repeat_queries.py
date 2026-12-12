"""Test 5 queries: lineage-specific repeat copies from a non-primate genome.

A family counts as lineage-specific when its name never appears in the human
(hg38) RepeatMasker annotation, nor in the annotations listed in --exclude.
Low-complexity, satellite, RNA-gene and Unknown classes are skipped, as is the
7SL/Alu-derived class (mouse B1 is related to primate Alu).

For each family we take real copies from the genome itself: the N youngest
(lowest divergence from the family consensus, so closest to the source gene)
plus N random copies of at least half the family's median length.

Usage: repeat_queries.py susScr11 --exclude mm39 [--per-family 20] > pig.repeats.fa
Also writes <out>.families.tsv with copy counts and median divergence.
"""

from __future__ import annotations

import argparse
import collections
import gzip
import random
import sys

SKIP_CLASS = {"Simple_repeat", "Low_complexity", "Satellite", "tRNA", "rRNA", "snRNA", "scRNA", "srpRNA", "Unknown", "RNA", "RC"}
MAXLEN = 2000


def rmsk(g):
    with gzip.open(f"data/rmsk/{g}.rmsk.txt.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            yield f


def names(g):
    return {f[10] for f in rmsk(g)}


def load_genome(path, chroms):
    seqs, name, buf = {}, None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if name in chroms:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif name in chroms:
                buf.append(line.rstrip())
    if name in chroms:
        seqs[name] = "".join(buf)
    return seqs


COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("genome")
    ap.add_argument("--exclude", nargs="*", default=[])
    ap.add_argument("--per-family", type=int, default=20)
    ap.add_argument("--max-families", type=int, default=200)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    rnd = random.Random(args.seed)

    other = names("hg38")
    for g in args.exclude:
        other |= names(g)

    fam = collections.defaultdict(list)
    cls = {}
    for f in rmsk(args.genome):
        n, rc, rf = f[10], f[11], f[12]
        if n in other or rc in SKIP_CLASS or "?" in rc or rf in ("Alu", "B1") or "_" in f[5] and "random" in f[5]:
            continue
        cls[n] = (rc, rf)
        fam[n].append((int(f[2]), f[5], int(f[6]), int(f[7]), f[9]))  # milliDiv, chrom, start, end, strand

    chosen = sorted(fam, key=lambda n: -len(fam[n]))[: args.max_families]
    picks = []
    with open(args.out + ".families.tsv", "w") as ft:
        ft.write("family\tclass\tfamily_type\tcopies\tmedian_milliDiv\tmedian_len\n")
        for n in chosen:
            cs = fam[n]
            lens = sorted(e - s for _, _, s, e, _ in cs)
            mlen = lens[len(lens) // 2]
            ok = [c for c in cs if c[3] - c[2] >= max(100, mlen // 2)]
            if not ok:
                continue
            young = sorted(ok)[: args.per_family]
            rest = [c for c in ok if c not in set(young)] if len(ok) < 200_000 else ok
            rnd_pick = rnd.sample(rest, min(args.per_family, len(rest)))
            divs = sorted(c[0] for c in cs)
            ft.write(f"{n}\t{cls[n][0]}\t{cls[n][1]}\t{len(cs)}\t{divs[len(divs) // 2]}\t{mlen}\n")
            for tag, lst in (("young", young), ("random", rnd_pick)):
                for c in lst:
                    picks.append((n, tag, *c))

    need = {p[3] for p in picks}
    print(f"{len(chosen)} families, {len(picks)} copies, loading {len(need)} chromosomes", file=sys.stderr)
    seqs = load_genome(f"data/genomes/{args.genome}.fa.gz", need)
    with open(args.out, "w") as out:
        for i, (n, tag, div, ch, s, e, strand) in enumerate(picks):
            sq = seqs[ch][s:e]
            if strand == "-":
                sq = sq.translate(COMP)[::-1]
            sq = sq[:MAXLEN] if strand == "+" else sq[-MAXLEN:]
            if sq.upper().count("N") > len(sq) // 10:
                continue
            out.write(f">{args.genome}|{n}|{cls[n][0]}/{cls[n][1]}|{tag}|div{div}|{ch}:{s}-{e}\n{sq.upper()}\n")


if __name__ == "__main__":
    main()
