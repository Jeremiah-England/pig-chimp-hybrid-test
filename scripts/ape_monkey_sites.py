"""Test 6: did pig DNA enter the ancestor of all great apes?

Tests 1-4 compare human with chimp. If the hybridization happened before
humans and chimps split, both would carry the pig DNA and those tests could
not see it. This is the same polarized test one level up the tree:

  ape state:     human == chimp == gorilla == orangutan
  monkey state:  rhesus == green monkey          (Old World monkeys)
  outgroup:      marmoset == squirrel monkey     (New World monkeys)

  ape-derived site:     monkey == outgroup, ape != outgroup
  monkey-derived site:  ape == outgroup, monkey != outgroup

For each test species T, how often does T carry the ape-derived base versus
the monkey-derived base? Pig DNA in the great-ape ancestor makes pig match
ape-derived bases more often than the control mammals do.

Output has the same columns as count_sites.py (n_hd = ape-derived, n_cd =
monkey-derived) so summarize.py can read it.

--spike pastes pig into all four ape rows in random 1 kb windows, simulating
pig DNA inherited by every great ape.
"""

from __future__ import annotations

import argparse
import sys
from collections import defaultdict

import numpy as np

from count_sites import FIELDS, LUT_MASKED, LUT_UPPER, TESTS

APES = ("hg38", "panTro4", "gorGor3", "ponAbe2")
MONKEYS = ("rheMac3", "chlSab2")
OUTGROUP = ("calJac3", "saiBol1")
NEED = APES + MONKEYS + OUTGROUP
WANTED = set(NEED) | set(TESTS)


def blocks(path):
    import gzip

    cur: dict[str, bytes] = {}
    start = None
    with gzip.open(path, "rb") as fh:
        for line in fh:
            c = line[:1]
            if c == b"a":
                if cur:
                    yield start, cur
                cur, start = {}, None
            elif c == b"s":
                parts = line.split()
                sp = parts[1].split(b".", 1)[0].decode()
                if sp in WANTED:
                    cur[sp] = parts[6]
                    if sp == "hg38":
                        start = int(parts[2])
        if cur:
            yield start, cur


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("maf")
    ap.add_argument("--block-size", type=int, default=1_000_000)
    ap.add_argument("--spike", type=float, default=0.0)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    spiked: dict[int, bool] = {}
    counts = defaultdict(lambda: np.zeros(len(FIELDS), dtype=np.int64))
    nblocks = 0

    for start, seqs in blocks(args.maf):
        if start is None or not all(s in seqs for s in NEED):
            continue
        nblocks += 1
        raw = {k: np.frombuffer(v, dtype=np.uint8) for k, v in seqs.items()}
        b = {k: LUT_UPPER[v] for k, v in raw.items()}

        apes = [b[s] for s in APES]
        if args.spike and "susScr3" in b:
            hpos = start + np.cumsum(raw["hg38"] != ord("-")) - 1
            win = hpos // 1000
            for w in np.unique(win).tolist():
                if w not in spiked:
                    spiked[w] = rng.random() < args.spike
            hit = np.array([spiked[w] for w in win.tolist()])
            donor = b["susScr3"]
            sel = hit & (donor != 0)
            if sel.any():
                apes = [np.where(sel & (a != 0), donor, a) for a in apes]

        h, c, g, o = apes
        m1, m2 = (b[s] for s in MONKEYS)
        x1, x2 = (b[s] for s in OUTGROUP)
        ok = (
            (h != 0) & (h == c) & (h == g) & (h == o)
            & (m1 != 0) & (m1 == m2)
            & (x1 != 0) & (x1 == x2)
        )
        diff = ok & (h != m1)
        if not diff.any():
            continue
        anc = x1
        ad = diff & (m1 == anc)  # ape-derived
        md = diff & (h == anc)  # monkey-derived
        masked = np.zeros(len(h), dtype=bool)
        for s in NEED:
            masked |= LUT_MASKED[raw[s]]
        unmasked = ~masked

        blk = start // args.block_size
        for sp in TESTS:
            if sp not in b:
                continue
            t = b[sp]
            tp = t != 0
            for mask_name, m in (("all", tp), ("unmasked", tp & unmasked)):
                row = counts[(blk, sp, mask_name)]
                row[0] += np.count_nonzero(ad & m)
                row[1] += np.count_nonzero(ad & m & (t == h))
                row[2] += np.count_nonzero(md & m)
                row[3] += np.count_nonzero(md & m & (t == m1))
                d = diff & m
                row[4] += np.count_nonzero(d)
                row[5] += np.count_nonzero(d & (t == h))
                row[6] += np.count_nonzero(d & (t == m1))

    out = sys.stdout
    out.write("\t".join(["block", "species", "mask", *FIELDS]) + "\n")
    for (blk, sp, mask_name), row in sorted(counts.items()):
        out.write("\t".join([str(blk), TESTS[sp], mask_name, *map(str, row)]) + "\n")
    print(f"done: {nblocks} usable blocks", file=sys.stderr)


if __name__ == "__main__":
    main()
