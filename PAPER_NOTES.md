# Notes on McCarthy (2024), bioRxiv 10.1101/2024.08.14.607926

Paper PDF is kept locally in `refs/` (not committed; CC-BY-NC-ND).

## What he did

- Sampled **813,194 pig 40-mers**, one every 3,000 bp across the pig genome
  (GCF_000003025.6, Duroc).
- Split the human (GRCh38) and bonobo (GCF_013052645.1, Mhudiblu) genomes into
  contiguous ~101 kb segments. He dropped segments that were more than half N,
  plus "zero-hit" segments.
- His program "BOOMSTICK" looked for each pig 40-mer in each segment, scoring a
  hit when **at least 35 of 40** positions matched, with no gaps and at most one
  hit per query per segment. That's 42.8 billion query × segment searches, run
  as about 52k jobs on the University of Colorado's **Summit supercomputer**.
- Statistic: mean matches per segment (MSMR). Human autosomes 55.334, bonobo
  54.607, so **human is 1.33% higher**.
- Conclusion: 1.3% is about the human–bonobo nucleotide divergence, so
  "essentially all" nucleotides that differ between human and bonobo match pig.

## Problems

1. **The units don't match.** "Human has 1.33% more 40-mer hits per segment
   than bonobo" is a ratio of hit counts. "Humans and bonobos differ at 1.3% of
   sites" is a fraction of positions. The paper equates the two because both
   numbers happen to be about 1.3%. Nothing in the method links them. The
   follow-on estimate of 72 million "pig-human unique nucleotides" comes from
   multiplying that 1.33% by every euchromatic base.
2. **No controls.** He never ran cow, dog or mouse queries. Our chr21 run
   shows every mammal tested (pig, cow, dolphin, horse, dog, mouse, elephant)
   leans toward human over chimp by roughly the same amount. A slightly higher
   human hit rate is what you'd expect for *any* species.
3. **No outgroup or polarization.** He never asks which lineage changed. Most
   hits are in conserved sequence where pig shares the ancestral base.
4. **Assembly quality dominates.** The hit rate depends on gaps, N runs,
   collapsed or duplicated regions, and errors in each assembly. The human and
   bonobo assemblies yielded different numbers of usable segments (26,775 vs
   25,894). His own Y-chromosome numbers show how big this effect is: chimp Y
   57.24 vs bonobo Y 47.81. That's a 20% difference between two sister species
   that are nearly identical, and he explains it by assembly quality himself.
   Next to that, a 1.3% difference on the autosomes is noise.
5. **No statistics.** The paper says "One needs no statistical test." There are
   no error bars, so 1.33% could be within segment-to-segment variation.

## Compute

The brute-force design (every query × every 100 kb segment) is why it needed a
supercomputer. Indexing the queries (or the genome) and searching with seeds
does the same thing in minutes on a laptop. Standard short-read aligners like
bowtie2 or BWA work that way, as does a pigeonhole index: if a 40-mer has at
most 5 mismatches, then split into 6 blocks at least one block must match
exactly. Our polarized test skips the search entirely by using UCSC's
precomputed whole-genome alignment, and needs about 3 CPU-minutes per
chromosome.
