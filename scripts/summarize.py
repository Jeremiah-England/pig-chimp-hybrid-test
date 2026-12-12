"""Summarize count_sites.py output with delete-one-block jackknife errors.

Usage: summarize.py counts.tsv [more.tsv ...] [--mask all|unmasked] [--plot out.png]
"""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict

import numpy as np

ORDER = ["pig", "cow", "dolphin", "horse", "dog", "mouse", "elephant"]


def load(paths, mask):
    # rows[species] -> {(file, block): counts}
    rows = defaultdict(dict)
    for i, p in enumerate(paths):
        with open(p) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["mask"] != mask:
                    continue
                v = np.array([int(r[k]) for k in ("n_hd", "m_hd", "n_cd", "m_cd", "n_diff", "t_eq_h", "t_eq_c")])
                rows[r["species"]][(i, r["block"])] = v
    return rows


def stats(tot):
    n_hd, m_hd, n_cd, m_cd, n_diff, teh, tec = tot
    rh, rc = m_hd / n_hd, m_cd / n_cd
    return {
        "rate_hd": rh,
        "rate_cd": rc,
        "D": (rh - rc) / (rh + rc),
        "naive_h": teh / n_diff,
        "naive_c": tec / n_diff,
    }


def jackknife(blocks: dict, key: str, ref_blocks: dict | None = None):
    """Estimate and SE of stats(...)[key] (or its difference from a reference species)."""
    ids = sorted(set(blocks) | set(ref_blocks or {}))
    zero = np.zeros(7, dtype=np.int64)
    A = np.array([blocks.get(i, zero) for i in ids])
    B = np.array([ref_blocks.get(i, zero) for i in ids]) if ref_blocks else None

    def f(a_tot, b_tot):
        v = stats(a_tot)[key]
        return v - stats(b_tot)[key] if B is not None else v

    ta, tb = A.sum(0), (B.sum(0) if B is not None else None)
    est = f(ta, tb)
    n = len(ids)
    loo = np.array([f(ta - A[j], (tb - B[j]) if B is not None else None) for j in range(n)])
    se = np.sqrt((n - 1) / n * ((loo - loo.mean()) ** 2).sum())
    return est, se


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tsv", nargs="+")
    ap.add_argument("--mask", default="unmasked")
    ap.add_argument("--plot")
    args = ap.parse_args()

    rows = load(args.tsv, args.mask)
    species = [s for s in ORDER if s in rows]

    print(f"mask = {args.mask}, blocks = {len(rows['pig'])}\n")
    print("| species | human-derived sites | T matches human-derived | chimp-derived sites | T matches chimp-derived | D ± SE | Z | naive: T==human / T==chimp |")
    print("|---|---|---|---|---|---|---|---|")
    results = {}
    for sp in species:
        tot = np.sum(list(rows[sp].values()), axis=0)
        s = stats(tot)
        d, se = jackknife(rows[sp], "D")
        results[sp] = (d, se)
        print(
            f"| {sp} | {tot[0]:,} | {s['rate_hd']:.3%} | {tot[2]:,} | {s['rate_cd']:.3%} "
            f"| {d:+.4f} ± {se:.4f} | {d / se:+.1f} | {s['naive_h']:.2%} / {s['naive_c']:.2%} |"
        )

    print("\nPig minus each control (does pig stand out?):\n")
    print("| control | D(pig) − D(control) ± SE | Z |")
    print("|---|---|---|")
    for sp in species[1:]:
        d, se = jackknife(rows["pig"], "D", rows[sp])
        print(f"| {sp} | {d:+.4f} ± {se:.4f} | {d / se:+.1f} |")

    if args.plot:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(7, 3.6))
        ys = np.arange(len(species))[::-1]
        for y, sp in zip(ys, species):
            d, se = results[sp]
            ax.errorbar(d, y, xerr=1.96 * se, fmt="o", color="#c2410c" if sp == "pig" else "#475569", capsize=4)
        ax.axvline(0, color="#94a3b8", lw=1, ls="--")
        ax.set_yticks(ys, species)
        ax.set_xlabel("D  (>0: species shares more human-derived than chimp-derived bases)")
        ax.set_title(f"Derived-allele sharing with human vs chimp ({args.mask}, 95% CI)")
        fig.tight_layout()
        fig.savefig(args.plot, dpi=150)
        print(f"\nplot: {args.plot}")


if __name__ == "__main__":
    main()
