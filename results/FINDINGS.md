# Findings

**Bottom line: we find no trace of pig ancestry in the human genome.** We ran
four tests, each with six control mammals and with spike-in positive controls
showing the test can see planted pig DNA. Pig always behaves like the controls.
We also reproduced McCarthy's own 40-mer statistic. His numbers come out about
the same as his, but cow, dog and mouse show the same "human excess" (mouse
three times as strongly as pig), and the result changes sign depending on
which human assembly you use.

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
**Windows that light up for pig alone: 0**, at every threshold we tried. Dog
has a few (4), the only species with any.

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

Paired on the same segments, pig is *less* human-biased than dog (−3.2% ± 0.2)
and mouse (−9.0% ± 0.4), and about equal to cow (+1.3% ± 0.2, similar in size
to the chimp-vs-bonobo difference). By the logic of the paper, humans would be
mouse–bonobo hybrids before pig–bonobo ones.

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
