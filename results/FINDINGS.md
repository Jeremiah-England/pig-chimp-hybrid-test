# Findings

**Bottom line: we find no trace of pig ancestry in the human genome.** We ran
six tests, each with control mammals and with positive controls showing the
test can see planted pig DNA. Pig always behaves like the controls. None of
the ~1.4 million pig-only short repeats (PRE-1 and related SINEs) appears in
human, chimp, bonobo or gorilla, and pushing the cross back to the great-ape
ancestor doesn't help.
We also rebuilt McCarthy's own 40-mer statistic. Human comes out ahead of
bonobo as he found (our excess is larger, +4.8% vs his +1.3%, because our
search finds more matches), and his Y-chromosome number reproduces closely.
But cow, dog and mouse show the same "human excess" (mouse three times as
strongly as pig), and measured per Mb instead of per segment, the T2T human
genome falls below bonobo.

Data: UCSC hg38 100-way multiz alignment (chr1–22, chrY) and UCSC genome
FASTAs (GRCh38, T2T-CHM13, bonobo Mhudiblu, chimp Clint PTRv2, gorilla Kamilah,
pig Sscrofa11.1, cow, dog, mouse). See the main README for methods.

---

## Test 1: Polarized derived-allele sharing (genome-wide)

At sites where human and chimp differ and gorilla = orangutan gives the
ancestral base, how often does species T carry the human-specific change,
compared with the chimp-specific change? Pig ancestry in humans would make pig
stand out from the other mammals.

![D by species, genome-wide](D_unmasked_genome.png)

| species | human-derived sites | T shares human change | T shares chimp change | D ± SE |
|---|---|---|---|---|
| pig | 3,669,864 | 15.52% | 14.77% | +0.0249 ± 0.0009 |
| cow | 3,853,123 | 15.84% | 15.02% | +0.0266 ± 0.0010 |
| dolphin | 4,091,756 | 14.41% | 13.67% | +0.0263 ± 0.0009 |
| horse | 4,506,403 | 14.08% | 13.51% | +0.0208 ± 0.0010 |
| dog | 4,163,594 | 15.47% | 14.78% | +0.0230 ± 0.0009 |
| mouse | 2,752,081 | 19.46% | 18.30% | +0.0306 ± 0.0009 |
| elephant | 3,872,293 | 15.71% | 14.83% | +0.0287 ± 0.0009 |

(Non-repeat sites, 2,722 one-Mb blocks, block-jackknife errors. Including
repeats gives the same picture: [summary_genome_all.md](summary_genome_all.md).)

Every mammal shows a small positive D of about +0.02 to +0.03. That's a
systematic bias shared by all of them, most likely from errors in the older
chimp assembly (panTro4). **Pig sits in the middle of the controls**: above
horse and dog, below cow, mouse and elephant.

**Positive control.** We pasted pig sequence into random 1 kb windows of the
human genome and reran:

| pig in human genome | D(pig) | compared with controls |
|---|---|---|
| 0 (real data) | +0.025 | inside the control range (+0.021 to +0.031) |
| 0.003% (~90 kb total) | +0.036 | above every control |
| 0.01% | +0.047 | far above |
| 0.03% | +0.069 | far above |

So **any pig contribution above about 0.003% of the genome is ruled out.**
McCarthy's paper estimates about 72 million pig-matching bases, roughly 2.3% of
the genome, which is ~800 times above what this test would detect.

## Test 2: Local closest-relative scan (1 kb windows)

In each 1 kb window, count sites where human matches species T and chimp
doesn't (**a**), and the reverse (**b**). A pig fragment in the human genome
gives a large `a` and a near-zero `b`, and only for pig.

| species | windows | total a / total b |
|---|---|---|
| pig | 1,691,955 | 1.068 |
| cow | 1,781,237 | 1.071 |
| dolphin | 1,837,988 | 1.068 |
| horse | 2,015,471 | 1.064 |
| dog | 1,917,013 | 1.067 |
| mouse | 1,373,297 | 1.071 |
| elephant | 1,757,562 | 1.072 |

**Fragment-like windows** (a ≥ 20, b ≤ a/10): pig has 106, every one of
which also lights up for at least one other mammal. These are places where the
*chimp* sequence is unusual, so human sides with every outgroup at once.
**Windows that light up for pig alone: 0**, at every threshold we tried. A
few other mammals have a handful (dog 4, horse 2, elephant 2, dolphin 1).

Positive control (chr21): planted pig fragments give windows with a = 77–262
and b = 0, easily visible even with only ~4 planted on the chromosome. The
strongest real pig window on chr21 is a = 17, b = 3.

## Test 3: Human-specific sequence

McCarthy points to human-specific insertions as evidence of hybrid scrambling.
If they came from pig, human sequence with no chimp, gorilla or orangutan
counterpart (71.9 million bases, 2.6%) should align to pig more than to other
mammals.

| species | all human bases aligned to T | human-specific bases aligned to T | identity there |
|---|---|---|---|
| pig | 42.9% | **1.41%** | 70.4% |
| cow | 44.9% | 1.94% | 70.0% |
| dolphin | 48.0% | 1.53% | 72.4% |
| horse | 54.3% | 2.54% | 73.2% |
| dog | 49.7% | 2.21% | 71.5% |
| mouse | 30.8% | 1.24% | 68.0% |
| elephant | 44.0% | 1.82% | 71.4% |

Human-specific sequence aligns to pig *less* often than to any control except
mouse. It isn't from pigs.

## Test 4: Y chromosome

McCarthy's model has a pig father, so the Y is where pig DNA should have
survived best, and it's where he reports his biggest effect.

**His statistic, reproduced, with controls** (40-mer matches per Y segment,
human Y vs chimp Y):

| query 40-mers | GRCh38 Y vs chimp Y | T2T Y vs chimp Y |
|---|---|---|
| pig | **+11.8% ± 5.0** (paper: +12.4%) | −8.5% ± 4.7 |
| cow | +9.7% ± 5.6 | +6.0% ± 5.5 |
| dog | +13.9% ± 5.2 | −47.1% ± 3.4 |

We reproduce his number. Cow and dog show the same effect, and the first
complete human Y (T2T) reverses it.

**Window scan on chrY:** pig barely aligns to the human Y (886 usable windows,
against 4,000–7,500 for cow, horse, dog and elephant). Its strongest window
is a = 15, b = 3, which is noise. No pig fragments.

## Test 5: Pig-only repeat elements

This is the test that depends least on alignments or statistics. The pig
genome is full of repeat families that no primate has, mainly the PRE-1 family
of short tRNA-derived repeats (SINEs). There are about 1.4 million copies in
pig. Hybrid ancestry would bring thousands of copies along, and they stay
recognizable for tens of millions of years even after the surrounding DNA is
broken into short pieces.

We took the 133 pig repeat families whose names never appear in the human or
mouse RepeatMasker annotation (PRE-1, other pig SINEs, pig L1 subfamilies, pig
retroviruses and DNA transposons) and pulled 40 real copies of each from the
pig genome: the 20 youngest and 20 at random. Cow-, dog- and mouse-specific
families were done the same way as controls. We searched every ape genome with
BLAST (dc-megablast, e ≤ 1e-10, ≥ 80 bp), merged hits into loci, and called a
locus strong if its best hit had ≥ 80% identity over ≥ 150 bp.

**Positive controls.**

- *Real pig copies.* Searching pig chromosome 18 finds 96% of the 36,636
  pig-specific copies there: 99.8% of the youngest, 93% of copies 20–25% worn
  down from their family consensus, and 75% of the oldest.
- *Planted copies.* Inserting 300 pig copies (with 2% extra mutations) into
  human chr21: the search finds 287 (96%). On normal human chr21, the pig SINE
  queries find nothing at all.

**Strong loci (≥ 80% identity, ≥ 150 bp) in each ape genome:**

| query species | class | human GRCh38 | human T2T | chimp | bonobo | gorilla |
|---|---|---|---|---|---|---|
| pig | SINE (PRE-1 etc.) | **0** | **0** | 0 | 0 | 0 |
| pig | LTR | 10 | 10 | 8 | 6 | 8 |
| pig | DNA | 408 | 388 | 398 | 392 | 375 |
| pig | L1 | 1,087 | 1,035 | 1,039 | 1,045 | 1,058 |
| cow | LTR | 58 | 59 | 55 | 58 | 63 |
| cow | DNA | 508 | 496 | 494 | 488 | 485 |
| cow | L1 | 397 | 376 | 374 | 361 | 375 |
| dog | DNA | 2,297 | 2,236 | 2,190 | 2,179 | 2,125 |
| mouse | LTR | 102 | 89 | 86 | 82 | 82 |

(All loci, weak ones included, are in [repeats/summary.md](repeats/summary.md).)

- **Pig SINEs: no copies in any ape.** GRCh38 has 7 weak "loci", all the
  first 81 bases of one human tRNA gene (tRNA-Glu on chr6, listed 7 times
  because GRCh38 also includes 6 alternate versions of that region). PRE-1 descends
  from a tRNA, so its first ~80 bases still match. Cow and dog SINEs hit
  human tRNA genes the same way.
- **The other classes are flat across the apes.** Every strong pig DNA, LTR
  and L1 hit in human sits on a human repeat already annotated as the same
  ancient family (Tigger DNA transposons, ERV1 retroviruses, L1). Human, chimp,
  bonobo and gorilla carry them in nearly equal numbers, and dog and cow
  queries find as many or more. They are old elements every mammal inherited,
  not new arrivals.
- **L1 identities are distributed identically in every ape.** Loci with ≥ 85%
  identity to a pig L1 make up 0.147–0.156% of hits in every ape genome,
  gorilla (0.153%) included.

Because the pig-only families are absent from *all* the apes, this also
rules out pig DNA entering their common ancestor (see test 6).

## Test 6: Pig DNA in the great-ape ancestor?

If the hybridization happened before humans and chimps split, both would carry
the pig DNA and tests 1–4 couldn't see it. This is test 1 moved one level up the
tree: at sites where all four great apes agree (human = chimp = gorilla =
orangutan), Old World monkeys agree (rhesus = green monkey), and New World
monkeys give the ancestral base (marmoset = squirrel monkey), how often does
each mammal carry the ape-derived change compared with the monkey-derived one?

![D by species, great apes vs Old World monkeys](apes/D_apes_unmasked.png)

| species | ape-derived sites | T shares ape change | T shares monkey change | D ± SE |
|---|---|---|---|---|
| pig | 5,165,189 | 18.61% | 14.54% | +0.1226 ± 0.0006 |
| cow | 5,426,518 | 18.92% | 14.82% | +0.1217 ± 0.0006 |
| dolphin | 5,751,237 | 17.60% | 13.32% | +0.1385 ± 0.0006 |
| horse | 6,233,969 | 17.29% | 13.04% | +0.1402 ± 0.0006 |
| dog | 5,809,950 | 18.60% | 14.47% | +0.1248 ± 0.0006 |
| mouse | 3,942,012 | 22.30% | 18.45% | +0.0944 ± 0.0006 |
| elephant | 5,443,844 | 18.85% | 14.48% | +0.1310 ± 0.0006 |

(Non-repeat sites, autosomes, 2,700 one-Mb blocks.
[All sites](apes/summary_all.md) give the same picture.)

Every mammal leans toward the apes, which is a systematic effect of this site
pattern (for example, monkeys have evolved faster, so monkey-specific changes
are more often unique to them). Pig is again in the middle: just above cow, below
dog, dolphin, horse and elephant.

Pig's closest relative in the set, cow, gives the sharpest comparison:

| pig DNA planted in all four apes | D(pig) − D(cow) |
|---|---|
| 0 (real data) | +0.0009 ± 0.0006 (Z = 1.5) |
| 0.003% | +0.0041 ± 0.0007 (Z = 6.0) |
| 0.01% | +0.0075 ± 0.0008 |
| 0.03% | +0.0130 ± 0.0009 |

So pig DNA above about 0.003% of the genome is ruled out for the shared
great-ape ancestor too.

## Reproducing McCarthy's 40-mer test

We rebuilt his BOOMSTICK scan from the paper's description: 800,536 pig 40-mers
(his 813,194), ≥35/40 identity, no gaps, 101,136 nt segments, >50%-N and
zero-hit segments dropped, one match per query per segment, and one query per
location. Segment counts match his closely: human 26,771 vs 26,775, bonobo
25,876 vs 25,894. Our absolute match counts are 5–25× higher at every identity
level. His program evidently finds only a subset of the matches, through some
detail the paper doesn't describe. The human/bonobo comparison works the same
at any sensitivity.

**Human vs bonobo, 40-mers from four species** (mean matches per segment):

| query 40-mers | GRCh38 vs bonobo | T2T vs bonobo | chimp vs bonobo | gorilla vs bonobo |
|---|---|---|---|---|
| pig | +4.76% ± 0.57 | +3.45% ± 0.56 | −0.15% ± 0.56 | +1.12% ± 0.56 |
| cow | +3.48% ± 0.67 | +3.17% ± 0.67 | −0.82% ± 0.66 | +0.59% ± 0.67 |
| dog | +8.20% ± 0.53 | +7.66% ± 0.54 | −0.54% ± 0.50 | +2.76% ± 0.52 |
| mouse | **+15.10% ± 0.44** | +16.30% ± 0.49 | +0.12% ± 0.38 | +3.60% ± 0.41 |

(Metric: greedy, query strand only. The other three counting variants give the
same ordering.)

Paired on the same segments (pig hits ÷ control hits, each genome vs bonobo):

| ratio | human GRCh38 | human T2T | chimp | gorilla |
|---|---|---|---|---|
| pig ÷ cow | +1.27% ± 0.22 | +1.55% ± 0.22 | +0.68% ± 0.21 | +0.51% ± 0.22 |
| pig ÷ dog | −3.17% ± 0.20 | −4.24% ± 0.22 | +0.42% ± 0.20 | −1.57% ± 0.20 |
| pig ÷ mouse | −8.98% ± 0.44 | −10.87% ± 0.45 | −0.25% ± 0.49 | −2.38% ± 0.48 |

Pig is *less* human-biased than dog and mouse. It is slightly more
human-biased than cow (+1.3%, a clear statistical difference), but chimp
shows half that against bonobo, and pairwise ratios move by several percent
between assemblies. By the logic of the paper, humans would be mouse–bonobo
hybrids before pig–bonobo ones.

The statistic also depends on the assembly and the normalization. GRCh38 and
T2T, two assemblies of the same species, differ by 1.3% per segment, the size
of McCarthy's entire autosomal effect. Per Mb of sequence, the T2T human
genome scores *below* bonobo for pig 40-mers.

**Compute.** Brute force (every query against every position) takes 24
seconds on 16 cores for a *single* 101 kb segment, or about a week for one
genome, which is why the paper needed a supercomputer. Our pigeonhole index
(`kmersweep/`) gives identical results on validation segments and scans a
whole genome in 3–5 minutes on a desktop.

## Caveats

- The alignment-based tests (1–3) use older chimp (panTro4) and pig (susScr3)
  assemblies. Every comparison is relative to control species that share those
  limitations, and the spike-ins show the tests' sensitivity directly.
- Spike-ins use modern pig sequence. Real fragments from millions of years ago
  would have changed slightly (about 0.6% per lineage), which is negligible
  next to pig–ape divergence.
- The 0.003% bound applies to the aligned, non-repeat part of the genome.
  Test 3 covers the human-specific remainder.
