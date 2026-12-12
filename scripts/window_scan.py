"""Tests 2 and 3: window scan and human-specific sequence, from a UCSC multiz MAF.

Test 2: local "who is the closest relative" scan.
  For each 1 kb window of the human sequence and each test species T, count
    a = sites where human == T != chimp   (human sides with T against chimp)
    b = sites where chimp == T != human   (chimp sides with T against human)
  using only columns where human, chimp and T all have a base. Under normal
  ape ancestry both are small and similar (T matches whichever ape kept the
  ancestral base). A fragment of T-derived DNA in the human genome makes `a`
  large: it differs from chimp wherever T and apes differ (roughly a third of
  sites), and at every one of those sites human matches T.
  We keep a 2-D histogram of (a, b) per species and list windows with
  a >= FLAG_A and a >= 3 * (b + 1).

Test 3: human-specific sequence.
  Human bases with no aligned base in chimp, gorilla or orangutan. For each T,
  how many of those align to T, and how many match exactly. Compared against
  the same rates for all human bases. If human-specific insertions came from
  pig, pig should align to and match them more than cow, dog etc. do.

Output: JSON summary on stdout, flagged windows in --flagged TSV.
"""

from __future__ import annotations

import argparse
import gzip
import json
import sys

import numpy as np

HUMAN, CHIMP, GORILLA, ORANG = "hg38", "panTro4", "gorGor3", "ponAbe2"
TESTS = {
    "susScr3": "pig",
    "bosTau8": "cow",
    "turTru2": "dolphin",
    "equCab2": "horse",
    "canFam3": "dog",
    "mm10": "mouse",
    "loxAfr3": "elephant",
}
WANTED = {HUMAN, CHIMP, GORILLA, ORANG, *TESTS}
CAP = 40  # histogram cap for a and b
FLAG_A = 8

LUT = np.zeros(256, dtype=np.uint8)
for ch in b"ACGT":
    LUT[ch] = ch
    LUT[ch + 32] = ch


def blocks(path):
    cur, start = {}, None
    with gzip.open(path, "rb") as fh:
        for line in fh:
            c = line[:1]
            if c == b"a":
                if cur and start is not None:
                    yield start, cur
                cur, start = {}, None
            elif c == b"s":
                parts = line.split()
                sp = parts[1].split(b".", 1)[0].decode()
                if sp in WANTED:
                    cur[sp] = parts[6]
                    if sp == HUMAN:
                        start = int(parts[2])
        if cur and start is not None:
            yield start, cur


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("maf")
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--window", type=int, default=1000)
    ap.add_argument("--flagged", required=True)
    ap.add_argument("--spike", type=float, default=0.0, help="positive control: paste pig into this fraction of windows")
    ap.add_argument("--seed", type=int, default=7)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    spiked: dict[int, bool] = {}
    W = args.window
    # per-window accumulators, grown on demand
    size = 1 << 20
    acc = {sp: np.zeros((size, 3), dtype=np.int32) for sp in TESTS}  # n, a, b
    hist_all = {sp: np.zeros(3, dtype=np.int64) for sp in TESTS}  # human bases, T aligned, T match
    hist_hs = {sp: np.zeros(3, dtype=np.int64) for sp in TESTS}
    hs_total = 0
    human_total = 0
    maxw = 0

    ALL = [HUMAN, CHIMP, GORILLA, ORANG, *TESTS]
    buf = {sp: bytearray() for sp in ALL}
    starts: list[int] = []
    lens: list[int] = []

    def flush():
        nonlocal human_total, hs_total, maxw, size
        if not starts:
            return
        raw = {sp: np.frombuffer(bytes(buf[sp]), dtype=np.uint8) for sp in ALL}
        raw_h = raw[HUMAN]
        hmask = raw_h != ord("-")
        # human coordinate of each column: block start + (#human bases before it in the block)
        L = np.array(lens)
        bstart = np.repeat(np.array(starts), L)
        cs = np.cumsum(hmask)
        first = np.concatenate([[0], np.cumsum(L)[:-1]])
        before = np.repeat(np.concatenate([[0], cs[first[1:] - 1]]) if len(L) > 1 else np.array([0]), L)
        pos_all = bstart + (cs - before) - 1
        pos = pos_all[hmask]
        win = pos // W
        wmax = int(win.max())
        if wmax >= size:
            new = max(size * 2, wmax + 1)
            for sp in TESTS:
                acc[sp] = np.vstack([acc[sp], np.zeros((new - size, 3), dtype=np.int32)])
            size = new
        maxw = max(maxw, wmax)
        get = lambda sp: LUT[raw[sp]][hmask]
        h = get(HUMAN)
        c, g, o = get(CHIMP), get(GORILLA), get(ORANG)
        if args.spike:
            p = get("susScr3")
            uw = np.unique(win)
            for w in uw.tolist():
                if w not in spiked:
                    spiked[w] = rng.random() < args.spike
            on = np.array([spiked[w] for w in uw.tolist()])
            hit = on[np.searchsorted(uw, win)]
            sel = hit & (p != 0) & (h != 0)
            h = h.copy()
            h[sel] = p[sel]
        hb = h != 0
        hs = hb & (c == 0) & (g == 0) & (o == 0)
        human_total += int(hb.sum())
        hs_total += int(hs.sum())
        n = size
        for sp in TESTS:
            t = get(sp)
            tb = t != 0
            m = hb & tb
            hist_all[sp] += [hb.sum(), m.sum(), (m & (t == h)).sum()]
            hist_hs[sp] += [hs.sum(), (hs & tb).sum(), (hs & tb & (t == h)).sum()]
            cmp_ = m & (c != 0)
            a = cmp_ & (h == t) & (c != h)
            b = cmp_ & (c == t) & (c != h)
            acc[sp][:, 0] += np.bincount(win[cmp_], minlength=n)[:n].astype(np.int32)
            acc[sp][:, 1] += np.bincount(win[a], minlength=n)[:n].astype(np.int32)
            acc[sp][:, 2] += np.bincount(win[b], minlength=n)[:n].astype(np.int32)
        for sp in ALL:
            buf[sp].clear()
        starts.clear()
        lens.clear()

    ncols = 0
    for start, seqs in blocks(args.maf):
        hseq = seqs.get(HUMAN)
        if hseq is None:
            continue
        ln = len(hseq)
        for sp in ALL:
            buf[sp] += seqs.get(sp, b"-" * ln)
        starts.append(start)
        lens.append(ln)
        ncols += ln
        if ncols > 8_000_000:
            flush()
            ncols = 0
    flush()

    out = {
        "chrom": args.chrom,
        "window": W,
        "spike": args.spike,
        "human_bases": human_total,
        "human_specific_bases": hs_total,
        "species": {},
    }
    with open(args.flagged, "w") as fl:
        fl.write("chrom\tstart\tspecies\tn_cmp\ta_human_eq_T\tb_chimp_eq_T\n")
        for sp, name in TESTS.items():
            arr = acc[sp][: maxw + 1]
            used = arr[:, 0] >= 100  # windows with at least 100 comparable sites
            a, b = arr[used, 1], arr[used, 2]
            H = np.zeros((CAP + 1, CAP + 1), dtype=np.int64)
            np.add.at(H, (np.minimum(a, CAP), np.minimum(b, CAP)), 1)
            flag = used & (arr[:, 1] >= FLAG_A) & (arr[:, 1] >= 3 * (arr[:, 2] + 1))
            for w in np.nonzero(flag)[0]:
                fl.write(f"{args.chrom}\t{w * W}\t{name}\t{arr[w, 0]}\t{arr[w, 1]}\t{arr[w, 2]}\n")
            out["species"][name] = {
                "windows_used": int(used.sum()),
                "sum_a": int(a.sum()),
                "sum_b": int(b.sum()),
                "flagged": int(flag.sum()),
                "hist_ab": H.tolist(),
                "all_bases": hist_all[sp].tolist(),
                "human_specific": hist_hs[sp].tolist(),
            }
    json.dump(out, sys.stdout)


if __name__ == "__main__":
    main()
