# Are humans pig–chimp hybrids? Checking with public genomes

Eugene McCarthy's hybrid hypothesis says humans came from a pig × chimpanzee
cross followed by many generations of backcrossing to chimps. His 2024 bioRxiv
preprint, *Human Autosomal Nucleotide Positions Differing from Bonobo Instead
Match Pig* ([10.1101/2024.08.14.607926](https://www.biorxiv.org/content/10.1101/2024.08.14.607926v1.full)),
looks at sites where human differs from bonobo and reports that the human base
often matches pig.

This repo tests that claim ourselves.

**Read the full write-up: [REPORT.md](REPORT.md)** (background, six tests, a
reproduction of the preprint's analysis, and figures).

## The problem with the naive count

At a site where human and chimp/bonobo differ, one of them changed and the
other kept the ancestral base. A distant mammal like a pig usually still has
the ancestral base. So whenever the *chimp* lineage changed, pig will "match
human", just because both kept the original. You'd get the same result with a
cow, a dog or a mouse. A raw "human matches pig" count can't tell shared
ancestry from hybrid ancestry.

## The polarized test

Using gorilla and orangutan as outgroups (only columns where they agree give
the ancestral base):

| site type | chimp | human | gorilla = orangutan |
|---|---|---|---|
| human-derived | ancestral | **new** | ancestral |
| chimp-derived | **new** | ancestral | ancestral |

For a test species T we ask: **how often does T carry the *new* base?**

- No gene flow from T: T matches a new base only by coincidence (the same
  mutation happening independently). That rate should be about the same on
  the human and chimp sides.
- Pig ancestry in humans: any pig segment in the human genome would
  make pig match human-derived bases far more often than chimp-derived ones.

We summarize this as

    D = (rate_human_derived − rate_chimp_derived) / (rate_human_derived + rate_chimp_derived)

This is the same logic as the ABBA-BABA tests that found Neanderthal DNA in
modern humans. Error bars come from a delete-one-1 Mb-block jackknife.

Two extra checks:

1. **Controls.** We run the same test for cow, dolphin, horse, dog, mouse
   and elephant. Technical biases, like chimp assembly errors or alignment
   artifacts, should push every species the same way. Pig ancestry should make
   pig stand out from the controls, especially cow and dolphin, its fellow
   even-toed ungulates.
2. **Positive control (spike-in).** We paste pig bases into a random fraction
   of 1 kb windows of the human sequence and rerun. This shows how small a
   pig contribution the test could detect, which matters given McCarthy's
   argument that backcrossing diluted the pig signal.

## Other tests

- **Test 2: window scan.** In each 1 kb window, does human side with T against
  chimp at many sites? A pig fragment would light up for pig alone.
  (`scripts/window_scan.py`)
- **Test 3: human-specific sequence.** Does human sequence with no ape
  counterpart align to pig more than to other mammals? (`scripts/window_scan.py`)
- **Test 4: Y chromosome.** The window scan on chrY, plus McCarthy's Y
  statistic with controls.
- **Test 5: pig-only repeats.** Pig genomes carry ~1.4 million copies of
  repeat families no primate has (PRE-1 SINEs and others). Real copies are
  searched for with BLAST in human, chimp, bonobo and gorilla, with cow, dog and
  mouse repeats as controls and planted copies as a positive control.
  (`scripts/repeat_queries.py`, `scripts/run_repeat_blast.sh`)
- **Test 6: great-ape ancestor.** Test 1 moved up a level: all great apes
  against Old World monkeys, with New World monkeys as the outgroup, in case
  the cross predates the human–chimp split. (`scripts/ape_monkey_sites.py`)
- **Reproducing McCarthy's 40-mer scan.** `kmersweep/` is a Rust re-implementation
  of his "BOOMSTICK" search. It uses a pigeonhole index: with ≤5 mismatches in
  40 bases, one of three 13-base blocks has ≤1 mismatch, so every query block
  and its 1-mismatch variants go into a flat 4¹³ table and each genome
  position is looked up once. It gives the same hits as brute force on
  validation segments, in about 4 minutes per genome rather than about a
  week. It's run with pig, cow, dog and mouse 40-mers against human (GRCh38 and
  T2T), bonobo, chimp and gorilla. See [PAPER_NOTES.md](PAPER_NOTES.md).

Results: [REPORT.md](REPORT.md) (narrative) and [`results/FINDINGS.md`](results/FINDINGS.md) (tables).

## Data

UCSC `hg38` 100-way vertebrate multiz alignment
(<https://hgdownload.soe.ucsc.edu/goldenPath/hg38/multiz100way/maf/>):
human hg38, chimp panTro4, gorilla gorGor3, orangutan ponAbe2, pig susScr3,
cow bosTau8, dolphin turTru2, horse equCab2, dog canFam3, mouse mm10, elephant loxAfr3.

The 100-way alignment has no bonobo, so we use chimp. Chimp and bonobo are
equally related to humans (they split from each other after the human line
split off), so the test works the same either way.

For the 40-mer reproduction: UCSC genome FASTAs for hg38, hs1 (T2T),
panPan3 (bonobo, the assembly McCarthy used), panTro6, gorGor6, susScr11 (pig,
the assembly McCarthy used), bosTau9, canFam6, mm39.

About 80 GB in total, kept in `data/` (git-ignored).

## Running it

```bash
uv sync
(cd kmersweep && RUSTFLAGS="-C target-cpu=native" cargo build --release)

# Test 1 (+ spike-ins), one chromosome or all of them
scripts/process_chrom.sh chr21
seq 1 22 | sed 's/^/chr/' | xargs -P 4 -I{} scripts/process_chrom.sh {}
uv run python scripts/summarize.py results/chr{?,??}.counts.tsv --plot results/D_unmasked_genome.png

# Tests 2-4 (window scan); needs data/chrY.maf.gz for Y
scripts/run_windows.sh
uv run python scripts/show_windows.py results/windows/chr{?,??}.json

# McCarthy's 40-mer scan
scripts/get_genomes.sh susScr11 bosTau9 canFam6 mm39 hg38 hs1 panPan3 panTro6 gorGor6
scripts/run_boomstick.sh
uv run python scripts/summarize_boomstick.py results/boomstick --metric greedy_fwd
PAIRED=1 uv run python scripts/summarize_boomstick.py results/boomstick

# Test 5: pig-only repeats (needs NCBI BLAST+ unpacked in tools/ and UCSC
# rmsk.txt.gz for susScr11 bosTau9 canFam6 mm39 hg38 in data/rmsk/)
uv run python scripts/repeat_queries.py susScr11 --exclude mm39 --out data/repeats/pig.fa
uv run python scripts/repeat_queries.py bosTau9 --exclude mm39 --out data/repeats/cow.fa
uv run python scripts/repeat_queries.py canFam6 --exclude mm39 --out data/repeats/dog.fa
uv run python scripts/repeat_queries.py mm39 --exclude susScr11 bosTau9 canFam6 --out data/repeats/mouse.fa
# split each into <sp>.L1.fa / <sp>.noL1.fa, build BLAST dbs in data/blastdb/, then:
uv run python scripts/repeat_controls.py
scripts/run_repeat_blast.sh
uv run python scripts/summarize_repeats.py > results/repeats/summary.md

# Test 6: great-ape ancestor vs Old World monkeys
scripts/run_apes.sh
uv run python scripts/summarize.py results/apes/chr{?,??}.counts.tsv --plot results/apes/D_apes_unmasked.png
```
