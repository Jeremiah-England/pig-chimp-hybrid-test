"""Summarize test 5 (lineage-specific repeats) BLAST hits.

Hits (dc-megablast, e <= 1e-10, aligned length >= 80) are merged into loci per
(target genome, query species, repeat class). Each locus keeps its best hit.
A locus is "strong" when the best hit has >= 80% identity over >= 150 bp,
which is what a real copy picked up within the last ~10-20 million years
would look like (see the pig chr18 control).

Usage: summarize_repeats.py [--min-len 80] [--list-strong 30]
"""

from __future__ import annotations

import argparse
import bisect
import collections
import csv
import gzip
import os

R = "results/repeats"
GENOMES = ["hg38", "hs1", "panTro6", "panPan3", "gorGor6"]
GNAME = {"hg38": "human GRCh38", "hs1": "human T2T", "panTro6": "chimp", "panPan3": "bonobo", "gorGor6": "gorilla"}
SPECIES = {"susScr11": "pig", "bosTau9": "cow", "canFam6": "dog", "mm39": "mouse"}
GROUPS = ["SINE", "LTR", "DNA", "LINE"]


def group(cls):
    g = cls.split("/")[0]
    return g if g in GROUPS else "other"


def read_hits(path, min_len):
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            L = int(f[3])
            if L < min_len:
                continue
            q = f[0].split("|")
            a, b = sorted((int(f[6]), int(f[7])))
            yield {
                "sp": SPECIES[q[0]],
                "fam": q[1],
                "grp": group(q[2]),
                "chrom": f[1],
                "s": a - 1,
                "e": b,
                "pid": float(f[2]),
                "len": L,
                "bits": float(f[9]),
            }


def loci(hits):
    """Merge hits per (sp, grp) into loci; returns {(sp, grp): [locus,...]}."""
    by = collections.defaultdict(list)
    for h in hits:
        by[(h["sp"], h["grp"])].append(h)
    out = {}
    for k, hs in by.items():
        hs.sort(key=lambda h: (h["chrom"], h["s"]))
        res = []
        cur = None
        for h in hs:
            if cur and h["chrom"] == cur["chrom"] and h["s"] <= cur["e"] + 50:
                cur["e"] = max(cur["e"], h["e"])
                if h["bits"] > cur["best"]["bits"]:
                    cur["best"] = h
            else:
                if cur:
                    res.append(cur)
                cur = {"chrom": h["chrom"], "s": h["s"], "e": h["e"], "best": h}
        if cur:
            res.append(cur)
        out[k] = res
    return out


def strong(l):
    return l["best"]["pid"] >= 80 and l["best"]["len"] >= 150


def recall(truth_path, L, keys):
    truth = list(csv.DictReader(open(truth_path), delimiter="\t"))
    iv = sorted(((l["s"], l["e"], l) for k in keys for l in L.get(k, [])), key=lambda x: x[:2])
    starts = [x[0] for x in iv]
    res = []
    for t in truth:
        s, e = int(t["start"]), int(t["end"])
        i = bisect.bisect_left(starts, e)
        hit = None
        for a, b, l in iv[max(0, i - 50) : i]:
            if min(b, e) - max(a, s) >= 50:
                hit = l
                break
        res.append((t, hit))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-len", type=int, default=80)
    ap.add_argument("--list-strong", type=int, default=40)
    args = ap.parse_args()

    # --- positive control 1: pig chr18
    p = f"{R}/pig_chr18.hits.tsv.gz"
    if os.path.exists(p):
        L = loci(read_hits(p, args.min_len))
        res = recall("data/repeats/pig_chr18.truth.tsv", L, [k for k in L if k[0] == "pig"])
        print("## Control: real pig-specific repeat copies on pig chr18 found by the search\n")
        print("| divergence from family consensus | copies | found | strong (>=80% id, >=150 bp) |")
        print("|---|---|---|---|")
        bins = [(0, 100), (100, 150), (150, 200), (200, 250), (250, 1000)]
        for lo, hi in bins:
            sel = [(t, h) for t, h in res if lo <= int(t["milliDiv"]) < hi]
            n = len(sel)
            f = sum(h is not None for _, h in sel)
            s = sum(h is not None and strong(h) for _, h in sel)
            print(f"| {lo / 10:.0f}–{hi / 10:.0f}% | {n:,} | {f / n:.1%} | {s / n:.1%} |")
        n = len(res)
        print(f"| all | {n:,} | {sum(h is not None for _, h in res) / n:.1%} | {sum(h is not None and strong(h) for _, h in res) / n:.1%} |\n")

    # --- positive control 2: spiked human chr21
    p = f"{R}/spiked_chr21.hits.tsv.gz"
    if os.path.exists(p):
        L = loci(read_hits(p, args.min_len))
        res = recall("data/repeats/hg38_chr21_spiked.truth.tsv", L, [k for k in L if k[0] == "pig"])
        n = len(res)
        f = sum(h is not None for _, h in res)
        s = sum(h is not None and strong(h) for _, h in res)
        print("## Control: 300 pig copies (+2% mutations) planted in human chr21\n")
        print(f"found {f}/{n} ({f / n:.1%}); strong {s}/{n} ({s / n:.1%})\n")
        truth = [(int(t["start"]), int(t["end"])) for t, _ in res]
        print("| query species | class | loci outside planted copies (normal human chr21) | strong |")
        print("|---|---|---|---|")
        for (sp, g), ls in sorted(L.items()):
            bg = [l for l in ls if not any(min(l["e"], e) - max(l["s"], s) > 0 for s, e in truth)]
            print(f"| {sp} | {g} | {len(bg):,} | {sum(map(strong, bg)):,} |")
        print()

    # --- ape genomes
    allL = {}
    for g in GENOMES:
        p = f"{R}/{g}.hits.tsv.gz"
        if os.path.exists(p):
            allL[g] = loci(read_hits(p, args.min_len))
    if not allL:
        return
    gs = [g for g in GENOMES if g in allL]
    for metric, fn in (("all loci", lambda ls: len(ls)), ("strong loci (>=80% id, >=150 bp)", lambda ls: sum(map(strong, ls)))):
        print(f"## Ape genomes: {metric}\n")
        print("| query species | class | " + " | ".join(GNAME[g] for g in gs) + " |")
        print("|---|---|" + "---|" * len(gs))
        keys = sorted({k for g in gs for k in allL[g]}, key=lambda k: (list(SPECIES.values()).index(k[0]), GROUPS.index(k[1]) if k[1] in GROUPS else 9))
        for k in keys:
            print(f"| {k[0]} | {k[1]} | " + " | ".join(f"{fn(allL[g].get(k, [])):,}" for g in gs) + " |")
        print()

    # identity distribution of L1 loci (pig vs cow queries)
    print("## L1 loci: best identity distribution\n")
    cuts = [70, 75, 80, 85, 90]
    print("| genome | query | loci | " + " | ".join(f">={c}%" for c in cuts) + " |")
    print("|---|---|---|" + "---|" * len(cuts))
    for g in gs:
        for sp in ("pig", "cow"):
            ls = allL[g].get((sp, "LINE"), [])
            if not ls:
                continue
            print(f"| {GNAME[g]} | {sp} | {len(ls):,} | " + " | ".join(f"{sum(l['best']['pid'] >= c for l in ls) / len(ls):.3%}" for c in cuts) + " |")
    print()

    # list strong non-L1 pig loci in human
    for g in ("hg38", "hs1"):
        if g not in allL:
            continue
        rows = [l for (sp, grp), ls in allL[g].items() if sp == "pig" and grp != "LINE" for l in ls if strong(l)]
        rows.sort(key=lambda l: -l["best"]["bits"])
        print(f"## Strong pig non-L1 loci in {GNAME[g]}: {len(rows)}\n")
        for l in rows[: args.list_strong]:
            b = l["best"]
            print(f"- {l['chrom']}:{l['s']}-{l['e']} {b['fam']} {b['pid']:.1f}% over {b['len']} bp (bits {b['bits']:.0f})")
        print()


if __name__ == "__main__":
    main()
