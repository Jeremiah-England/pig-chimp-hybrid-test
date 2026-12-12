"""McCarthy-style mean segmental match rate (MSMR) from kmersweep output.

Rules copied from the paper: autosomes only, full-length 101,136 nt segments,
drop segments that are >50% N, drop "zero-hit" segments.

Usage: summarize_boomstick.py results/boomstick [--metric greedy_fwd] [--ref panPan3]
Files are named <query>_vs_<target>.segments.tsv
"""

from __future__ import annotations

import argparse
import csv
import glob
import math
import os
import re
from collections import defaultdict

SEG = 101_136
QORDER = ["pig", "cow", "dog", "mouse"]
TORDER = ["hg38", "hs1", "panPan3", "panTro6", "gorGor6"]
TNAME = {
    "hg38": "human (GRCh38)",
    "hs1": "human (T2T)",
    "panPan3": "bonobo",
    "panTro6": "chimp",
    "gorGor6": "gorilla",
}


def msmr(path, col):
    xs = []
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if not re.fullmatch(r"chr\d+[AB]?", r["chrom"]):
                continue
            if int(r["len"]) != SEG or int(r["n_count"]) * 2 > SEG:
                continue
            h = int(r[col])
            if h == 0:
                continue
            xs.append(h)
    n = len(xs)
    m = sum(xs) / n
    sd = math.sqrt(sum((x - m) ** 2 for x in xs) / (n - 1))
    return n, sum(xs), m, sd / math.sqrt(n)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dir")
    ap.add_argument(
        "--metric",
        default="greedy_fwd",
        choices=["hits_any", "hits_fwd", "greedy_any", "greedy_fwd"],
        help="greedy_* applies BOOMSTICK's one-claim-per-location rule; *_fwd searches only the query strand",
    )
    ap.add_argument("--ref", default="panPan3")
    args = ap.parse_args()

    res = defaultdict(dict)
    for p in glob.glob(os.path.join(args.dir, "*_vs_*.segments.tsv")):
        q, t = os.path.basename(p).removesuffix(".segments.tsv").split("_vs_")
        res[q][t] = msmr(p, args.metric)

    qs = [q for q in QORDER if q in res]
    ts = [t for t in TORDER if any(t in res[q] for q in qs)]
    print(f"metric = {args.metric}\n")
    print("MSMR (mean matches per segment) ± SE; segments used in brackets\n")
    print("| query 40-mers | " + " | ".join(TNAME[t] for t in ts) + " |")
    print("|---|" + "---|" * len(ts))
    for q in qs:
        cells = []
        for t in ts:
            if t in res[q]:
                n, tot, m, se = res[q][t]
                cells.append(f"{m:.2f} ± {se:.2f} [{n:,}]")
            else:
                cells.append("–")
        print(f"| {q} | " + " | ".join(cells) + " |")

    print(f"\n% difference vs {TNAME[args.ref]} (± SE)\n")
    print("| query 40-mers | " + " | ".join(TNAME[t] for t in ts if t != args.ref) + " |")
    print("|---|" + "---|" * (len(ts) - 1))
    for q in qs:
        if args.ref not in res[q]:
            continue
        _, _, mr, ser = res[q][args.ref]
        cells = []
        for t in ts:
            if t == args.ref:
                continue
            if t not in res[q]:
                cells.append("–")
                continue
            _, _, m, se = res[q][t]
            r = m / mr
            rse = r * math.sqrt((se / m) ** 2 + (ser / mr) ** 2)
            cells.append(f"{(r - 1) * 100:+.2f}% ± {rse * 100:.2f}")
        print(f"| {q} | " + " | ".join(cells) + " |")


if __name__ == "__main__":
    main()


def paired(dirpath, metric, query="pig", controls=("cow", "dog", "mouse"), ref="panPan3"):
    """Pig excess over a control species, using the same segments in each genome.

    For each target genome g: R_g = sum(pig hits) / sum(control hits) over segments
    that pass the filters for both. If humans carried pig DNA, R_human / R_bonobo > 1.
    Ratio-estimator SE: sqrt(var(p_i - R c_i) / n) / mean(c).
    """
    def load(q, t):
        d = {}
        with open(os.path.join(dirpath, f"{q}_vs_{t}.segments.tsv")) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if re.fullmatch(r"chr\d+[AB]?", r["chrom"]) and int(r["len"]) == SEG and int(r["n_count"]) * 2 <= SEG:
                    d[(r["chrom"], r["seg"])] = int(r[metric])
        return d

    def ratio(t, c):
        p, k = load(query, t), load(c, t)
        keys = [x for x in p if x in k and p[x] > 0 and k[x] > 0]
        P = [p[x] for x in keys]
        C = [k[x] for x in keys]
        n = len(keys)
        R = sum(P) / sum(C)
        mc = sum(C) / n
        resid = [pi - R * ci for pi, ci in zip(P, C)]
        mr = sum(resid) / n
        se = math.sqrt(sum((x - mr) ** 2 for x in resid) / (n - 1) / n) / mc
        return R, se

    print(f"\nPaired test ({metric}): {query}/control hit ratio per genome, then each genome vs {TNAME[ref]}\n")
    ts = [t for t in TORDER if t != ref]
    print("| control | " + " | ".join(f"{TNAME[t]} vs {TNAME[ref]}" for t in ts) + " |")
    print("|---|" + "---|" * len(ts))
    for c in controls:
        if not os.path.exists(os.path.join(dirpath, f"{c}_vs_{ref}.segments.tsv")):
            continue
        Rr, sr = ratio(ref, c)
        cells = []
        for t in ts:
            if not os.path.exists(os.path.join(dirpath, f"{c}_vs_{t}.segments.tsv")):
                cells.append("–")
                continue
            R, s = ratio(t, c)
            x = R / Rr
            xs = x * math.sqrt((s / R) ** 2 + (sr / Rr) ** 2)
            cells.append(f"{(x - 1) * 100:+.2f}% ± {xs * 100:.2f}")
        print(f"| pig ÷ {c} | " + " | ".join(cells) + " |")


if __name__ == "__main__" and os.environ.get("PAIRED"):
    import sys as _s
    paired(_s.argv[1], os.environ.get("METRIC", "greedy_fwd"))
