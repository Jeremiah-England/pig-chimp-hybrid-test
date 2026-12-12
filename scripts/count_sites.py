"""Stream a UCSC multiz MAF and count polarized human/chimp differences
that a test species does or does not share.

For every alignment column where human, chimp, gorilla and orangutan all
have an unambiguous base and gorilla == orangutan (the "ancestral" state):

  human-derived site:  chimp == ancestral, human != ancestral
  chimp-derived site:  human == ancestral, chimp != ancestral

For each test species T present at that column we count how often T carries
the derived base. With no gene flow from T, T matches the derived base only
by coincidence (parallel mutation), and the rate should be about the same on
the human and chimp sides. Gene flow from T into the human lineage makes
T match human-derived bases more often.

Output: one TSV row per (1 Mb block, species, mask) with raw counts, so the
summary script can do a block jackknife.
"""

from __future__ import annotations

import argparse
import gzip
import sys
from collections import defaultdict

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
APES = (HUMAN, CHIMP, GORILLA, ORANG)
WANTED = set(APES) | set(TESTS)

FIELDS = [
    "n_hd",  # human-derived sites where T has a base
    "m_hd",  # ... and T matches the human (derived) base
    "n_cd",  # chimp-derived sites where T has a base
    "m_cd",  # ... and T matches the chimp (derived) base
    "n_diff",  # all human != chimp sites where T has a base (unpolarized)
    "t_eq_h",  # ... T == human
    "t_eq_c",  # ... T == chimp
]

LUT_UPPER = np.zeros(256, dtype=np.uint8)
LUT_MASKED = np.zeros(256, dtype=bool)
for ch in b"ACGT":
    LUT_UPPER[ch] = ch
    LUT_UPPER[ch + 32] = ch  # lowercase (soft-masked repeat) -> uppercase
    LUT_MASKED[ch + 32] = True


def blocks(path):
    """Yield (human_start, {src_species: seq_bytes}) per MAF block."""
    opener = gzip.open if path.endswith(".gz") else open
    cur: dict[str, bytes] = {}
    start = None
    with opener(path, "rb") as fh:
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
                    if sp == HUMAN:
                        start = int(parts[2])
        if cur:
            yield start, cur


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("maf")
    ap.add_argument("--block-size", type=int, default=1_000_000)
    ap.add_argument(
        "--spike",
        type=float,
        default=0.0,
        help="positive control: replace this fraction of 1 kb human windows with pig bases",
    )
    ap.add_argument("--spike-species", default="susScr3")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    spiked_windows: dict[int, bool] = {}
    counts = defaultdict(lambda: np.zeros(len(FIELDS), dtype=np.int64))
    nblocks = 0

    for start, seqs in blocks(args.maf):
        if start is None or not all(s in seqs for s in APES):
            continue
        nblocks += 1
        if nblocks % 200_000 == 0:
            print(f"{nblocks} blocks, pos {start:,}", file=sys.stderr)

        raw = {k: np.frombuffer(v, dtype=np.uint8) for k, v in seqs.items()}
        b = {k: LUT_UPPER[v] for k, v in raw.items()}
        h, c, g, o = (b[s] for s in APES)

        if args.spike and args.spike_species in b:
            # human coordinate of each column (gap columns get the previous coord)
            hpos = start + np.cumsum(raw[HUMAN] != ord("-")) - 1
            win = hpos // 1000
            for w in np.unique(win):
                if w not in spiked_windows:
                    spiked_windows[w] = rng.random() < args.spike
            hit = np.array([spiked_windows[w] for w in win])
            donor = b[args.spike_species]
            sel = hit & (donor != 0)
            h = h.copy()
            h[sel] = donor[sel]

        ok = (h != 0) & (c != 0) & (g != 0) & (o != 0) & (g == o)
        diff = ok & (h != c)
        if not diff.any():
            continue
        anc = g
        hd = diff & (c == anc)
        cd = diff & (h == anc)
        unmasked = ~(
            LUT_MASKED[raw[HUMAN]]
            | LUT_MASKED[raw[CHIMP]]
            | LUT_MASKED[raw[GORILLA]]
            | LUT_MASKED[raw[ORANG]]
        )

        blk = start // args.block_size
        for sp in TESTS:
            if sp not in b:
                continue
            t = b[sp]
            tp = t != 0
            for mask_name, m in (("all", tp), ("unmasked", tp & unmasked)):
                row = counts[(blk, sp, mask_name)]
                row[0] += np.count_nonzero(hd & m)
                row[1] += np.count_nonzero(hd & m & (t == h))
                row[2] += np.count_nonzero(cd & m)
                row[3] += np.count_nonzero(cd & m & (t == c))
                d = diff & m
                row[4] += np.count_nonzero(d)
                row[5] += np.count_nonzero(d & (t == h))
                row[6] += np.count_nonzero(d & (t == c))

    out = sys.stdout
    out.write("\t".join(["block", "species", "mask", *FIELDS]) + "\n")
    for (blk, sp, mask_name), row in sorted(counts.items()):
        out.write("\t".join([str(blk), TESTS[sp], mask_name, *map(str, row)]) + "\n")
    print(f"done: {nblocks} usable blocks", file=sys.stderr)


if __name__ == "__main__":
    main()
