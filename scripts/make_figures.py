"""Make every figure in REPORT.md from the results/ files.

Usage: uv run python scripts/make_figures.py   (writes results/figures/*.png)
"""

from __future__ import annotations

import csv
import glob
import json
import math
import os
import re
import sys
from collections import Counter, defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm, LinearSegmentedColormap
from matplotlib.patches import FancyBboxPatch

sys.path.insert(0, os.path.dirname(__file__))
import summarize as S1  # noqa: E402

OUT = "results/figures"
os.makedirs(OUT, exist_ok=True)

# --- style (reference palette; pig is the accent, controls recede) ----------
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
MUTED = "#8a8984"
GRID = "#e6e5e0"
PIG = "#eb6834"  # orange
SPC = {"pig": PIG, "cow": "#2a78d6", "dog": "#1baf7a", "mouse": "#6250d6"}
CONTROL = "#7d7c77"
GENOME_COLORS = {  # sequential-ish neutrals for the five ape genomes, human in blue
    "human GRCh38": "#2a78d6",
    "human T2T": "#7fb0ea",
    "chimp": "#52514e",
    "bonobo": "#8a8984",
    "gorilla": "#bdbcb6",
}
plt.rcParams.update(
    {
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
        "axes.edgecolor": MUTED,
        "axes.labelcolor": INK2,
        "axes.titlecolor": INK,
        "axes.titlesize": 12,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.labelsize": 10,
        "xtick.color": INK2,
        "ytick.color": INK2,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 0.8,
        "axes.axisbelow": True,
        "font.family": "DejaVu Sans",
        "legend.frameon": False,
        "legend.fontsize": 9,
    }
)
SPECIES7 = ["pig", "cow", "dolphin", "horse", "dog", "mouse", "elephant"]


def save(fig, name):
    p = f"{OUT}/{name}.png"
    fig.savefig(p, dpi=160, bbox_inches="tight")
    plt.close(fig)
    print(p)


def fig_note(fig, text):
    fig.text(0.01, -0.01, text, fontsize=8, color=MUTED, va="top", ha="left")


def note(ax, text, y=-0.2):
    ax.text(0, y, text, transform=ax.transAxes, fontsize=8, color=MUTED, va="top")


# --- helpers for the D statistics -------------------------------------------
def d_table(paths, mask="unmasked"):
    rows = S1.load(paths, mask)
    out = {}
    for sp in SPECIES7:
        if sp in rows:
            out[sp] = S1.jackknife(rows[sp], "D")
    return out, rows


def autosome_files(d, suffix):
    return sorted(p for p in glob.glob(f"{d}/chr*{suffix}") if re.search(r"/chr\d+" + re.escape(suffix) + "$", p))


def fig_D(real, spikes, title, xlabel, name, foot):
    """Dot plot: D per species (95% CI), pig highlighted, spiked pig shown as hollow points."""
    fig, ax = plt.subplots(figsize=(7.5, 4.0))
    order = sorted(real, key=lambda s: real[s][0])
    ys = {s: i for i, s in enumerate(order)}
    lo = min(v[0] for v in real.values())
    hi = max(v[0] for v in real.values())
    ax.axvspan(lo, hi, color=GRID, alpha=0.6, lw=0, zorder=0)
    for s in order:
        d, se = real[s]
        c = PIG if s == "pig" else CONTROL
        ax.errorbar(d, ys[s], xerr=1.96 * se, fmt="o", ms=8, color=c, ecolor=c, elinewidth=2, capsize=0, zorder=3,
                    mec=SURFACE, mew=1.5)
    yp = ys["pig"]
    for label, (d, se) in spikes:
        ax.errorbar(d, yp, xerr=1.96 * se, fmt="o", ms=8, mfc=SURFACE, mec=PIG, mew=2, ecolor=PIG, elinewidth=1, zorder=3)
        ax.annotate(label, (d, yp), xytext=(0, 9), textcoords="offset points", ha="center", fontsize=8, color=INK2)
    ax.set_yticks(range(len(order)), [s for s in order])
    for t in ax.get_yticklabels():
        if t.get_text() == "pig":
            t.set_color(PIG)
            t.set_fontweight("bold")
    ax.grid(axis="y", visible=False)
    ax.set_xlabel(xlabel)
    ax.set_title(title)
    ax.set_ylim(-0.7, len(order) - 0.3)
    note(ax, foot, y=-0.17)
    save(fig, name)


# ============================================================================
def fig_scramble():
    """How long would pig tracts be after t generations of recombination?"""
    r = 1.2e-8
    gen_years = 25
    years = np.logspace(3, 7.2, 300)
    t = years / gen_years
    L = 1 / (r * t)
    fig, ax = plt.subplots(figsize=(7.5, 3.8))
    ax.plot(years, L, color=PIG, lw=2.2)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("years since the hybridization (25-year generations)")
    ax.set_ylabel("typical pig tract length (bp)")
    ax.set_title("Recombination breaks hybrid DNA into ever-shorter pieces")
    for yr, lab in [(6.5e6, "human–chimp split\n(~6.5 million years)"), (5e4, "Neanderthal\nadmixture")]:
        l = 1 / (r * yr / gen_years)
        ax.plot([yr], [l], "o", color=INK, ms=7, mec=SURFACE, mew=1.5)
        ax.annotate(f"{lab}\n≈ {l:,.0f} bp", (yr, l), xytext=(-14, 0), textcoords="offset points", ha="right",
                    va="center", fontsize=8.5, color=INK2)
    ax.axhline(1000, color=MUTED, ls="--", lw=1)
    ax.text(1.2e3, 1100, "our 1 kb scan windows", fontsize=8, color=MUTED, va="bottom")
    note(ax, "Mean tract length ≈ 1 / (r · t), r = 1.2 × 10⁻⁸ per bp per generation. Fixation stops the shrinking, "
             "so this is a lower bound.", y=-0.2)
    save(fig, "01_scrambling")


def fig_polarized_schematic():
    fig, ax = plt.subplots(figsize=(8.2, 3.7))
    ax.set_axis_off()
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 5)
    # tree: (((human, chimp), gorilla), orangutan) with "T" off to the side
    tips = {"human": (1.0, 4.3), "chimp": (2.2, 4.3), "gorilla": (3.4, 4.3), "orangutan": (4.6, 4.3)}
    hc = (1.6, 3.3)
    hcg = (2.5, 2.4)
    root = (3.55, 1.4)
    seg = lambda a, b, **k: ax.plot([a[0], b[0]], [a[1], b[1]], color=k.get("c", INK2), lw=k.get("lw", 2), solid_capstyle="round")
    seg(tips["human"], hc)
    seg(tips["chimp"], hc)
    seg(hc, hcg)
    seg(tips["gorilla"], hcg)
    seg(hcg, root)
    seg(tips["orangutan"], root)
    for n, (x, y) in tips.items():
        ax.text(x, y + 0.22, n, ha="center", fontsize=10, color=INK)
    # site patterns
    rows = [
        ("human-derived site", ["G", "A", "A", "A"], "human changed"),
        ("chimp-derived site", ["A", "G", "A", "A"], "chimp changed"),
    ]
    x0 = 5.6
    ax.text(x0, 4.5, "two kinds of informative site", fontsize=10, color=INK, fontweight="bold")
    for i, (lab, bases, _) in enumerate(rows):
        y = 3.65 - i * 1.05
        ax.text(x0, y, lab, fontsize=9.5, color=INK2, va="center")
        for j, b in enumerate(bases):
            col = PIG if b == "G" else SURFACE
            ax.add_patch(FancyBboxPatch((x0 + 2.05 + j * 0.52, y - 0.2), 0.4, 0.4, boxstyle="round,pad=0.02,rounding_size=0.06",
                                        fc=col, ec=MUTED, lw=1))
            ax.text(x0 + 2.25 + j * 0.52, y, b, ha="center", va="center", fontsize=10, color=INK, fontweight="bold")
    for j, n in enumerate(["H", "C", "G", "O"]):
        ax.text(x0 + 2.25 + j * 0.52, 4.05, n, ha="center", fontsize=8.5, color=MUTED)
    ax.text(x0, 1.45, "For each other mammal T, count how often T has the new\n"
                      "base (G) at each kind of site. Pig DNA in humans would\n"
                      "make pig share human changes far more than chimp ones,\n"
                      "and more than cow, dog or mouse do.", fontsize=9, color=INK2, va="center")
    ax.text(0.2, 0.55, "gorilla = orangutan gives the ancestral base (A); the odd one out between human and chimp carries the change.",
            fontsize=8.5, color=MUTED)
    save(fig, "02_polarized_test")


def fig_test1():
    real, _ = d_table(autosome_files("results", ".counts.tsv"))
    spikes = []
    for s, lab in (("0.00003", "0.003%"), ("0.0001", "0.01%"), ("0.0003", "0.03%")):
        rows = S1.load(autosome_files("results", f".spike{s}.counts.tsv"), "unmasked")
        spikes.append((lab, S1.jackknife(rows["pig"], "D")))
    fig_D(real, spikes, "Test 1 · Does pig share human-specific changes more than other mammals?",
          "D  (> 0: T shares human changes more than chimp changes)", "03_test1_D",
          "Autosomes, non-repeat sites, 95% intervals from a 1 Mb block jackknife. Gray band: range of the real data. "
          "Hollow: pig DNA planted in the human genome at that fraction.")
    return real


def fig_test2():
    files = [p for p in glob.glob("results/windows/chr*.json") if re.search(r"/chr\d+\.json$", p)]
    H = np.zeros((41, 41))
    for p in files:
        H += np.array(json.load(open(p))["species"]["pig"]["hist_ab"])
    # planted windows on chr21 (spike 0.1% of windows)
    real = {(r["start"]) for r in csv.DictReader(open("results/windows/chr21.flagged.tsv"), delimiter="\t") if r["species"] == "pig"}
    planted = [(int(r["a_human_eq_T"]), int(r["b_chimp_eq_T"])) for r in csv.DictReader(open("results/windows/chr21.spike0.001.flagged.tsv"), delimiter="\t")
               if r["species"] == "pig" and r["start"] not in real and int(r["a_human_eq_T"]) >= 20]

    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw={"width_ratios": [1.15, 1]})
    cmap = LinearSegmentedColormap.from_list("o", ["#fde7dc", "#f6a47e", PIG, "#8a3311"])
    Hm = np.ma.masked_where(H == 0, H)
    im = ax.imshow(Hm, origin="lower", cmap=cmap, norm=LogNorm(vmin=1, vmax=H.max()), extent=(-0.5, 40.5, -0.5, 40.5), aspect="auto")
    ax.plot([0, 40], [0, 40], color=MUTED, lw=1, ls="--")
    ax.set_xlabel("b = sites where chimp matches pig, human doesn't")
    ax.set_ylabel("a = sites where human matches pig, chimp doesn't")
    ax.set_title("Test 2 · Every 1 kb window, human vs chimp vs pig")
    ax.grid(False)
    cb = fig.colorbar(im, ax=ax, pad=0.02)
    cb.set_label("windows (log scale)", color=INK2)
    cb.outline.set_visible(False)
    ax.text(26, 4, f"{int(H.sum()):,} windows\nreal data, all autosomes", fontsize=8.5, color=INK2)

    # right: max a for real vs planted
    real_top = []
    for p in glob.glob("results/windows/chr*.flagged.tsv"):
        if re.search(r"/chr\d+\.flagged", p):
            for r in csv.DictReader(open(p), delimiter="\t"):
                if r["species"] == "pig":
                    real_top.append((int(r["a_human_eq_T"]), int(r["b_chimp_eq_T"])))
    ra = [a for a, b in real_top]
    rb = [b for a, b in real_top]
    ax2.scatter(rb, ra, s=14, color=MUTED, alpha=0.5, lw=0, label=f"real windows flagged by the scan ({len(ra):,})")
    pa = [a for a, b in planted]
    pb = [b for a, b in planted]
    ax2.scatter(pb, pa, s=40, color=PIG, edgecolor=SURFACE, lw=1, label=f"planted pig windows, chr21 control ({len(pa)})", zorder=3)
    ax2.set_xlabel("b (chimp matches pig)")
    ax2.set_ylabel("a (human matches pig)")
    ax2.set_title("Planted pig DNA stands far apart")
    ax2.legend(loc="upper right", fontsize=8)
    ax2.set_xlim(-1, max(rb + pb) + 3)
    fig.tight_layout()
    fig_note(fig, "A real pig fragment would sit high on the y-axis and near zero on the x-axis. Left: the counts are "
                  "nearly symmetric about the diagonal.\nRight: planted pig 1 kb windows reach a = 54–262 with b ≈ 0; "
                  "the strongest real windows also light up for other mammals.")
    save(fig, "04_test2_windows")

    # unique vs shared fragment-like windows
    fl = defaultdict(dict)
    for p in glob.glob("results/windows/chr*.flagged.tsv"):
        if re.search(r"/chr\d+\.flagged", p):
            for r in csv.DictReader(open(p), delimiter="\t"):
                fl[(r["chrom"], r["start"])][r["species"]] = (int(r["a_human_eq_T"]), int(r["b_chimp_eq_T"]))
    tot, uni = Counter(), Counter()
    for w, d in fl.items():
        for sp, (a, b) in d.items():
            if a >= 20 and b <= a / 10:
                tot[sp] += 1
                uni[sp] += len(d) == 1
    fig, ax = plt.subplots(figsize=(7.5, 3.4))
    ys = np.arange(len(SPECIES7))[::-1]
    for y, sp in zip(ys, SPECIES7):
        c = PIG if sp == "pig" else CONTROL
        ax.barh(y, tot[sp] - uni[sp], color=c, alpha=0.35, height=0.62)
        ax.barh(y, uni[sp], left=tot[sp] - uni[sp], color=c, height=0.62)
        ax.text(tot[sp] + 2, y, f"{uni[sp]} unique of {tot[sp]}", va="center", fontsize=8.5, color=INK2)
    ax.set_yticks(ys, SPECIES7)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("fragment-like 1 kb windows (a ≥ 20, b ≤ a/10)")
    ax.set_title("Fragment-like windows are shared across mammals")
    ax.set_xlim(0, max(tot.values()) * 1.3)
    note(ax, "Light: the same window also lights up for another mammal (an odd chimp sequence, not an import). "
             "Dark: lights up for this species only.", y=-0.2)
    save(fig, "05_test2_unique")


def fig_test3():
    files = [p for p in glob.glob("results/windows/chr*.json") if re.search(r"/chr\d+\.json$", p)]
    allb = defaultdict(lambda: np.zeros(3))
    hs = defaultdict(lambda: np.zeros(3))
    for p in files:
        d = json.load(open(p))
        for sp, v in d["species"].items():
            allb[sp] += v["all_bases"]
            hs[sp] += v["human_specific"]
    fig, ax = plt.subplots(figsize=(7.5, 3.4))
    order = sorted(SPECIES7, key=lambda s: hs[s][1] / hs[s][0])
    ys = np.arange(len(order))
    for y, sp in zip(ys, order):
        v = hs[sp][1] / hs[sp][0] * 100
        ax.barh(y, v, color=PIG if sp == "pig" else CONTROL, height=0.62)
        ax.text(v + 0.03, y, f"{v:.2f}%", va="center", fontsize=8.5, color=INK2)
    ax.set_yticks(ys, order)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("human-specific bases that align to T (%)")
    ax.set_title("Test 3 · Human-only DNA does not come from pig")
    note(ax, "Human-specific = 71.9 million human bases with no chimp, gorilla or orangutan counterpart in the alignment.", y=-0.2)
    save(fig, "06_test3_human_specific")


def msmr(path, col="greedy_fwd", chrom_re=r"chr\d+[AB]?"):
    xs = []
    for r in csv.DictReader(open(path), delimiter="\t"):
        if not re.fullmatch(chrom_re, r["chrom"]):
            continue
        if int(r["len"]) != 101_136 or int(r["n_count"]) * 2 > 101_136:
            continue
        h = int(r[col])
        if h:
            xs.append(h)
    n = len(xs)
    m = sum(xs) / n
    sd = math.sqrt(sum((x - m) ** 2 for x in xs) / (n - 1))
    return m, sd / math.sqrt(n)


def pct(a, r):
    x = a[0] / r[0]
    return (x - 1) * 100, x * math.sqrt((a[1] / a[0]) ** 2 + (r[1] / r[0]) ** 2) * 100


def grouped(ax, groups, series, vals, colors, ylabel):
    n = len(series)
    w = 0.8 / n
    for i, s in enumerate(series):
        xs = np.arange(len(groups)) + (i - (n - 1) / 2) * w
        v = [vals[(g, s)][0] for g in groups]
        e = [1.96 * vals[(g, s)][1] for g in groups]
        ax.bar(xs, v, width=w * 0.9, color=colors[s], label=s, yerr=e, error_kw={"ecolor": INK2, "elinewidth": 1})
    ax.axhline(0, color=INK2, lw=1)
    ax.set_xticks(range(len(groups)), groups)
    ax.grid(axis="x", visible=False)
    ax.set_ylabel(ylabel)


def fig_test4():
    vals = {}
    for q in ("pig", "cow", "dog"):
        ref = msmr(f"results/boomstick/{q}_vs_panTro6.segments.tsv", chrom_re="chrY")
        for t, lab in (("hg38", "human GRCh38 Y"), ("hs1", "human T2T Y")):
            vals[(q, lab)] = pct(msmr(f"results/boomstick/{q}_vs_{t}.segments.tsv", chrom_re="chrY"), ref)
    fig, ax = plt.subplots(figsize=(7.5, 3.8))
    grouped(ax, ["pig", "cow", "dog"], ["human GRCh38 Y", "human T2T Y"], vals,
            {"human GRCh38 Y": "#2a78d6", "human T2T Y": "#9cc2ee"}, "40-mer matches vs chimp Y (%)")
    ax.axhline(12.4, color=PIG, lw=1.2, ls="--")
    ax.set_xlim(-0.6, 2.95)
    ax.text(2.92, 13.6, "McCarthy: pig +12.4%", color=PIG, fontsize=8.5, ha="right", va="bottom")
    ax.legend(loc="lower left")
    ax.set_title("Test 4 · The Y-chromosome excess is not pig-specific")
    note(ax, "Mean 40-mer matches per 101 kb Y segment, human vs chimp Y, 95% intervals. Same counting rules as the paper.", y=-0.14)
    save(fig, "07_test4_Y")


def fig_reproduction():
    targets = [("hg38", "human GRCh38"), ("hs1", "human T2T"), ("panTro6", "chimp"), ("gorGor6", "gorilla")]
    vals = {}
    for q in ("pig", "cow", "dog", "mouse"):
        ref = msmr(f"results/boomstick/{q}_vs_panPan3.segments.tsv")
        for t, lab in targets:
            vals[(q, lab)] = pct(msmr(f"results/boomstick/{q}_vs_{t}.segments.tsv"), ref)
    fig, ax = plt.subplots(figsize=(8, 4))
    grouped(ax, ["pig", "cow", "dog", "mouse"], [l for _, l in targets], vals,
            {l: GENOME_COLORS[l] for _, l in targets}, "40-mer matches vs bonobo (%)")
    ax.axhline(1.33, color=PIG, lw=1.2, ls="--", label="McCarthy (pig): human +1.33%")
    ax.legend(loc="upper left", ncols=3, bbox_to_anchor=(0, 1.0))
    ax.set_ylim(-2.6, 20)
    ax.set_xlabel("species the 40-mers were sampled from")
    ax.set_title("McCarthy's statistic, rebuilt: mouse 40-mers make humans look more 'mouse'")
    note(ax, "Mean matches per 101 kb autosomal segment (≥35/40 identity), each genome vs bonobo, 95% intervals.", y=-0.17)
    save(fig, "08_reproduction")


def fig_compute():
    fig, ax = plt.subplots(figsize=(7.5, 2.6))
    labels = ["brute force (our test, 16 cores)", "kmersweep pigeonhole index (16 cores)"]
    minutes = [7 * 24 * 60, 4]
    cols = [CONTROL, PIG]
    ys = [1, 0]
    ax.barh(ys, minutes, color=cols, height=0.55)
    ax.set_xscale("log")
    ax.set_yticks(ys, labels)
    ax.grid(axis="y", visible=False)
    for y, m, t in zip(ys, minutes, ["≈ 1 week", "≈ 4 minutes"]):
        ax.text(m * 1.3, y, t, va="center", fontsize=9, color=INK2)
    ax.set_xlim(1, 1e5)
    ax.set_xlabel("time to scan one genome with 800k pig 40-mers (minutes, log scale)")
    ax.set_title("Same answer, ~2,500× faster")
    note(ax, "Brute force: 24 s per 101 kb segment × ~27,000 segments. McCarthy ran it as ~52,000 jobs on a supercomputer.", y=-0.36)
    save(fig, "09_compute")


def parse_md_table(path, header_start):
    lines = open(path).read().splitlines()
    i = next(k for k, l in enumerate(lines) if l.startswith(header_start))
    j = i + 1
    while not lines[j].startswith("|"):
        j += 1
    head = [c.strip() for c in lines[j].strip("|").split("|")]
    rows = []
    for l in lines[j + 2:]:
        if not l.startswith("|"):
            break
        rows.append([c.strip() for c in l.strip("|").split("|")])
    return head, rows


def fig_test5():
    p = "results/repeats/summary.md"
    head, rows = parse_md_table(p, "## Control: real pig-specific")
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(10.5, 3.9), gridspec_kw={"width_ratios": [1, 1.25]})
    bins = [r[0] for r in rows if r[0] != "all"]
    found = [float(r[2].rstrip("%")) for r in rows if r[0] != "all"]
    xs = np.arange(len(bins))
    ax.bar(xs, found, color=PIG, width=0.62)
    for x, v, r in zip(xs, found, [r for r in rows if r[0] != "all"]):
        ax.text(x, v + 1.5, f"{v:.0f}%", ha="center", fontsize=8.5, color=INK2)
    ax.set_xticks(xs, bins)
    ax.set_ylim(0, 110)
    ax.grid(axis="x", visible=False)
    ax.set_xlabel("copy's divergence from its family consensus\n(older copies →)")
    ax.set_ylabel("copies found (%)")
    ax.set_title("Control · finds real pig copies (pig chr18)")

    head, rows = parse_md_table(p, "## Ape genomes: strong loci")
    genomes = head[2:]
    want = [("pig", "SINE"), ("pig", "LTR"), ("pig", "DNA"), ("pig", "LINE"), ("cow", "DNA"), ("dog", "DNA")]
    labels = {"SINE": "SINE\n(PRE-1)", "LINE": "L1", "LTR": "LTR\n(ERV)", "DNA": "DNA\ntransposon"}
    data = {(r[0], r[1]): [int(x.replace(",", "")) for x in r[2:]] for r in rows}
    groups = [w for w in want if w in data]
    n = len(genomes)
    w = 0.8 / n
    for i, g in enumerate(genomes):
        x = np.arange(len(groups)) + (i - (n - 1) / 2) * w
        ax2.bar(x, [data[k][i] for k in groups], width=w * 0.9, color=GENOME_COLORS[g], label=g)
    ax2.set_xticks(range(len(groups)), [f"{q}\n{labels[c]}" for q, c in groups], fontsize=8.5)
    ax2.grid(axis="x", visible=False)
    ax2.set_ylabel("strong matches (≥80% identity, ≥150 bp)")
    ax2.set_title("Ape genomes · no pig SINEs; the rest is flat")
    ax2.legend(fontsize=8, loc="upper left")
    ax2.annotate("0 in every ape", (0, 0), xytext=(0, 400), textcoords="data", ha="center", fontsize=8.5, color=PIG,
                 arrowprops={"arrowstyle": "-|>", "color": PIG, "lw": 1})
    fig.tight_layout()
    fig_note(fig, "Each class is searched with real copies of repeat families found only in that lineage. In human, all but 5 of "
                  "1,505 strong non-SINE pig hits land on repeats already annotated as the same broad family.")
    save(fig, "10_test5_repeats")


def fig_test6():
    real, _ = d_table(autosome_files("results/apes", ".counts.tsv"))
    spikes = []
    for s, lab in (("0.00003", "0.003%"), ("0.0001", "0.01%"), ("0.0003", "0.03%")):
        rows = S1.load(autosome_files("results/apes", f".spike{s}.counts.tsv"), "unmasked")
        spikes.append((lab, S1.jackknife(rows["pig"], "D")))
    fig_D(real, spikes, "Test 6 · Pig DNA in the ancestor of all great apes?",
          "D  (> 0: T shares great-ape changes more than monkey changes)", "11_test6_apes_D",
          "Great apes vs Old World monkeys, New World monkeys as outgroup. 95% jackknife intervals. "
          "Hollow: pig planted in all four apes.")

    real_rows = S1.load(autosome_files("results/apes", ".counts.tsv"), "unmasked")
    pts = [("real data", S1.jackknife(real_rows["pig"], "D", real_rows["cow"]))]
    for s, lab in (("0.00003", "0.003%"), ("0.0001", "0.01%"), ("0.0003", "0.03%")):
        rows = S1.load(autosome_files("results/apes", f".spike{s}.counts.tsv"), "unmasked")
        pts.append((f"{lab} planted", S1.jackknife(rows["pig"], "D", rows["cow"])))
    fig, ax = plt.subplots(figsize=(7.5, 2.9))
    ys = np.arange(len(pts))[::-1]
    for y, (lab, (d, se)) in zip(ys, pts):
        hollow = lab != "real data"
        ax.errorbar(d, y, xerr=1.96 * se, fmt="o", ms=8, color=PIG, mfc=SURFACE if hollow else PIG, mec=PIG if hollow else SURFACE,
                    mew=2 if hollow else 1.5, ecolor=PIG, elinewidth=2)
        ax.text(d, y + 0.22, f"{d:+.4f}  (Z = {d / se:.1f})", ha="center", fontsize=8, color=INK2)
    ax.axvline(0, color=INK2, lw=1)
    ax.set_yticks(ys, [p[0] for p in pts])
    ax.grid(axis="y", visible=False)
    ax.set_ylim(-0.6, len(pts) - 0.3)
    ax.set_xlabel("D(pig) − D(cow)")
    ax.set_title("Test 6 · Pig vs its closest relative in the set, cow")
    note(ax, "Same sites, same blocks. 0.003% planted pig DNA moves pig six standard errors above cow; the real data does not.", y=-0.3)
    save(fig, "12_test6_pig_minus_cow")


def fig_headline():
    fig, ax = plt.subplots(figsize=(7.5, 2.9))
    labels = ["McCarthy's estimate\n(~72 M pig-matching bases)", "Test 1 detection limit\n(human vs chimp)",
              "Test 6 detection limit\n(great-ape ancestor)"]
    vals = [2.3, 0.003, 0.003]
    ys = [2, 1, 0]
    ax.barh(ys, vals, color=[PIG, CONTROL, CONTROL], height=0.55)
    ax.set_xscale("log")
    ax.set_xlim(1e-3, 10)
    ax.set_yticks(ys, labels)
    ax.grid(axis="y", visible=False)
    for y, v in zip(ys, vals):
        ax.text(v * 1.25, y, f"{v:g}%", va="center", fontsize=9, color=INK2)
    ax.set_xlabel("share of the genome from pig (log scale)")
    ax.set_title("The claim is ~800× above what the tests can see")
    note(ax, "Limit = smallest planted amount that clearly separates pig from the controls (test 1) or from cow (test 6).", y=-0.34)
    save(fig, "00_headline")


if __name__ == "__main__":
    which = sys.argv[1:] or ["all"]
    fns = {
        "headline": fig_headline, "scramble": fig_scramble, "schematic": fig_polarized_schematic, "test1": fig_test1,
        "test2": fig_test2, "test3": fig_test3, "test4": fig_test4, "repro": fig_reproduction, "compute": fig_compute,
        "test5": fig_test5, "test6": fig_test6,
    }
    for k, f in fns.items():
        if "all" in which or k in which:
            f()
