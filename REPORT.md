# Are humans pig–chimp hybrids? A test with public genomes

*A walk-through of six tests, a reproduction of the original analysis, and
what they show. December 2026. All code and summary data are in this
repository; see [Reproducing this](#appendix-reproducing-this).*

![The claim is about 800 times above what the tests can see](results/figures/00_headline.png)

## In short

- Eugene McCarthy, a geneticist who studies animal hybrids, proposes that
  humans descend from a cross between a pig and a chimpanzee. In 2024 he
  posted a preprint saying that where human DNA differs from bonobo DNA, the
  human version tends to match pig.
- We tested this directly with public genome data, using six different tests.
  Every test includes other mammals (cow, dog, mouse and others) as
  **controls**, and the main tests were checked by **planting pig DNA** into
  the genome to confirm they find pig ancestry when it is there.
- **Pig always behaves like the controls.** The planted DNA shows these tests
  would catch pig ancestry down to about 0.003% of the genome. The
  preprint's 72 million pig-matching positions alone would be 2.3%.
- The preprint's core claim is that where human and bonobo differ, the human
  base nearly always matches pig. Where human and chimp differ, pig matches
  the human base at **43%** of sites, and cow at 43% too.
- The strongest single result: the pig genome carries about 1.4 million
  copies of short repeat elements (PRE-1 and related families) that no
  primate has. The amount of pig DNA claimed would carry roughly 40,000 of
  them. **Human, chimp, bonobo and gorilla genomes contain none.**
- We rebuilt McCarthy's own measurement. We also find human ahead of bonobo
  for pig 40-mers, and we match his Y-chromosome number closely. But cow, dog
  and mouse 40-mers give the same kind of result, mouse three times as
  strongly as pig, so the statistic doesn't single out pig.

---

## Contents

1. [Background](#1-background)
2. [The preprint](#2-the-preprint)
3. [What pig ancestry would leave behind](#3-what-pig-ancestry-would-leave-behind)
4. [Data and general approach](#4-data-and-general-approach)
5. [Test 1: shared mutations, human vs chimp](#5-test-1-shared-mutations-human-vs-chimp)
6. [Test 2: scanning for pig fragments](#6-test-2-scanning-for-pig-fragments)
7. [Test 3: human-only DNA](#7-test-3-human-only-dna)
8. [Test 4: the Y chromosome](#8-test-4-the-y-chromosome)
9. [Test 5: pig-only repeat elements](#9-test-5-pig-only-repeat-elements)
10. [Test 6: an earlier cross, into all great apes](#10-test-6-an-earlier-cross-into-all-great-apes)
11. [Rebuilding McCarthy's measurement](#11-rebuilding-mccarthys-measurement)
12. [Did it need a supercomputer?](#12-did-it-need-a-supercomputer)
13. [What a believer could still argue](#13-what-a-believer-could-still-argue)
14. [Caveats](#14-caveats)
15. [Conclusion](#15-conclusion)

---

## 1. Background

Eugene McCarthy is a geneticist who has worked on animal hybridization for
decades, and wrote the *Handbook of Avian Hybrids of the World* (2006). On his
website (macroevolution.net) he has argued since about 2013 that humans
originated as a hybrid: a male pig crossed with a female chimpanzee, with the
offspring then backcrossed to chimpanzees for many generations. He points to
traits he sees as pig-like and unusual among primates, such as relatively
hairless skin, a layer of fat under the skin, and the shape of the nose.

Mainstream biology rejects the idea: pigs and primates last shared an
ancestor about 90 million years ago and differ in chromosome number and
structure, and no hybrid between such distant mammals has ever been
documented. But those are arguments from plausibility. The genome is direct
evidence. If humans have pig ancestry, it should be in our DNA, and our DNA,
along with the pig's, the chimp's and many others', is public.

## 2. The preprint

In August 2024 McCarthy posted *Human Autosomal Nucleotide Positions
Differing from Bonobo Instead Match Pig* on bioRxiv
([10.1101/2024.08.14.607926](https://www.biorxiv.org/content/10.1101/2024.08.14.607926v1.full)).
The method:

1. Take 813,194 short pieces of pig DNA, each 40 bases long, sampled every
   3,000 bases across the pig genome.
2. Cut the human genome (GRCh38) and the bonobo genome into ~101,000-base
   segments. Drop segments that are mostly unknown sequence (`N`) and segments
   with no matches at all.
3. In every segment, look for each pig 40-mer, counting a match when at least
   35 of the 40 bases agree. This was done by brute force: 42.8 billion
   query-by-segment searches run as about 52,000 jobs on a supercomputer.
4. Compare the mean number of matches per segment: human 55.334, bonobo 54.607.
   **Human is 1.33% higher.**

He then notes that humans and bonobos differ at about 1.3% of DNA positions,
and concludes that essentially all the positions where human and bonobo
differ have the pig version in humans. Multiplying out gives about 72 million
"pig-human unique nucleotides", around 2.3% of the genome.

Those 72 million are single positions, not stretches of DNA. Under a hybrid
origin they would sit inside pig-derived stretches, and even pure pig DNA
matches chimp at most positions. So the claim implies *at least* 2.3% of the
genome is of pig origin, and probably several times more. We use 2.3% as a
conservative figure throughout.

Before running anything, a few problems stand out (more detail in
[PAPER_NOTES.md](PAPER_NOTES.md)):

- **The units don't match.** "1.33% more matching 40-mers per segment" and
  "1.3% of positions differ" are different quantities. Nothing in the method
  connects them; they just happen to be similar numbers.
- **No controls.** If cow or dog 40-mers also match human more than bonobo,
  the result isn't about pigs at all. The paper never checks.
- **No direction.** At a position where human and bonobo differ, one of them
  changed. A distant mammal usually keeps the original base, so it will match
  whichever ape *didn't* change. Without an outgroup to tell which lineage
  changed, a "match" says nothing about ancestry.
- **Genome assemblies differ.** Match counts depend on how completely each
  genome was assembled: missing pieces, collapsed repeats, sequencing errors.
  McCarthy's own Y-chromosome numbers (chimp Y 57.24 vs bonobo Y 47.81, a 20%
  gap between two nearly identical species) show how large such effects can
  be.
- **No statistics.** No error bars or significance test ("One needs no
  statistical test", the paper says).

None of that proves the claim wrong. It means the evidence can't support it
as presented, so we set out to test it properly.

## 3. What pig ancestry would leave behind

Suppose a pig–chimp hybrid really did found the human lineage. What would we
expect to see in human DNA today?

**The pig DNA would be broken into pieces, but not erased.** Each generation,
chromosomes from the two parents swap segments (recombination), so hybrid
DNA gets cut into shorter and shorter stretches. McCarthy argues this
"scrambling" makes the pig signal hard to see. We can estimate how far it
would go:

![Recombination breaks hybrid DNA into ever-shorter pieces](results/figures/01_scrambling.png)

The typical tract length after *t* generations is roughly 1 / (*r* · *t*),
where *r* ≈ 1.2 × 10⁻⁸ is the recombination rate per base per generation.
Neanderthal DNA in living people (about 50,000 years old) comes in tracts of
tens of thousands of bases, as the curve predicts. A cross before the
human–chimp split (more than 6 million years ago) would leave pieces of a few
hundred bases.

Two points matter here:

1. **Short pieces are still detectable.** A 300-base pig tract differs from
   chimp DNA at roughly a third of its positions, about 100 differences, and
   at every one of them the human base would match pig. That is a strong
   local signal.
2. **Breaking DNA into pieces doesn't reduce the amount.** Recombination
   changes how pig DNA is arranged, not how much of it there is. Backcrossing
   to chimps dilutes it, and selection or drift can change it, but those
   effects are already built into the amount the preprint claims is still
   there today. If 2.3% of our genome were pig, it would be 2.3% in small
   pieces.

So pig ancestry should show up in several independent ways:

| signature | test |
|---|---|
| Pig shares mutations specific to the human lineage more than other mammals do | Tests 1 and 6 |
| Short stretches where human looks like pig and not like chimp | Test 2 |
| Human-only DNA (no counterpart in other apes) that matches pig | Test 3 |
| Excess on the Y chromosome (the hypothesis has a pig father) | Test 4 |
| Pig-only repeat elements carried into the human genome | Test 5 |

## 4. Data and general approach

**Data.** Everything is public:

- The UCSC 100-species alignment of the human genome (hg38 multiz100way),
  chromosomes 1–22 and Y. It lines up each human base with the matching base
  in chimp, gorilla, orangutan, rhesus and other monkeys, pig, cow, dolphin,
  horse, dog, mouse, elephant and many more. About 67 GB compressed.
- Full genome sequences for human (GRCh38, and the complete T2T-CHM13
  assembly), bonobo, chimp, gorilla, pig, cow, dog and mouse, from UCSC.
- RepeatMasker annotations (which stretches of each genome are which repeat
  elements) for pig, cow, dog, mouse and human.

**Two rules every test follows.**

1. **Controls.** Every test is run with pig *and* with six other mammals:
   cow, dolphin, horse, dog, mouse and elephant (some tests use a subset). Cow
   and dolphin are pig's fellow even-toed ungulates, the closest relatives
   in the set. Technical biases, like errors in the chimp assembly or
   alignment artifacts, tend to affect every species alike. **Pig ancestry has to make pig
   stand out from the controls.**
2. **Positive controls.** For tests 1, 2, 5 and 6 we plant pig DNA into the
   genome (copying pig bases into random 1,000-base windows of the human
   sequence, or inserting pig repeat copies) and rerun the test. This shows
   whether the test can see pig DNA, and how little it can see. Tests 3 and 4
   rely on the control species alone.

## 5. Test 1: shared mutations, human vs chimp

**Question.** When the human lineage picked up a new mutation, how often does
pig carry the same base, compared with mutations on the chimp lineage?

**Method.** Gorilla and orangutan tell us the ancestral base. Where they
agree, and human and chimp differ, whichever of human or chimp is different
from them carries the new (derived) base.

![How the polarized test works](results/figures/02_polarized_test.png)

For each mammal T we count how often T carries the human-derived base and how
often it carries the chimp-derived base, and summarize with

> D = (human rate − chimp rate) / (human rate + chimp rate)

Without any gene flow, T matches a derived base only when the same mutation
happened independently, about equally often on both sides, so D is near 0.
Pig DNA in humans would make pig match human-derived bases much more often,
giving pig a large positive D that the other mammals don't share. This is the
same logic as the ABBA-BABA tests that detected Neanderthal DNA in living
people. Error bars come from a jackknife over 1 Mb blocks of the genome.

**Result.** 2,722 one-megabase blocks, 2.7–4.5 million informative sites per
species (repeat-masked sites excluded; including them gives the same picture):

![Test 1: D by species](results/figures/03_test1_D.png)

| species | human-derived sites | T shares human change | T shares chimp change | D ± SE |
|---|---|---|---|---|
| **pig** | 3,669,864 | 15.52% | 14.77% | **+0.0249 ± 0.0009** |
| cow | 3,853,123 | 15.84% | 15.02% | +0.0266 ± 0.0010 |
| dolphin | 4,091,756 | 14.41% | 13.67% | +0.0263 ± 0.0009 |
| horse | 4,506,403 | 14.08% | 13.51% | +0.0208 ± 0.0010 |
| dog | 4,163,594 | 15.47% | 14.78% | +0.0230 ± 0.0009 |
| mouse | 2,752,081 | 19.46% | 18.30% | +0.0306 ± 0.0009 |
| elephant | 3,872,293 | 15.71% | 14.83% | +0.0287 ± 0.0009 |

Every mammal has a small positive D, around +0.02 to +0.03. That is a bias
they all share, most likely from errors in the older chimp assembly used by
the alignment (a sequencing error in chimp looks like a "chimp-derived"
change that no other species shares). **Pig sits in the middle of the
controls**, below cow, dolphin, mouse and elephant.

Pig does differ significantly from some controls (above horse by 4 standard
errors, below cow and dolphin by under 2), but in both directions and by small
amounts. Every species has its own small offset, and pig's is unremarkable.

**Sensitivity.** The hollow points are the same test after planting pig DNA
into random 1 kb windows of the human genome. With just 0.003% of 1 kb
windows replaced (about 90,000 bases of windows, of which only the bases that
align to pig actually change), pig moves above every control. At 0.03% it is
far outside. McCarthy's estimate of 2.3% would be about 800 times the amount
this test clearly detects.

**The literal claim, checked directly.** The preprint says that where human
and bonobo differ, the human base matches pig at essentially all positions.
We can count that directly. At aligned sites where human and chimp differ
(and gorilla and orangutan agree) and pig has a base, pig matches the human base at **43.3%** and
the chimp base at 41.2%. Cow gives 43.4% and 41.1%, dog 43.5% and 41.3%. No
mammal comes close to "essentially all", and pig is indistinguishable from
cow. The small lean toward human in every species is the same bias as the
positive D above.

## 6. Test 2: scanning for pig fragments

Test 1 averages over the whole genome. A pig fragment would be a local event,
so here we look window by window.

**Method.** In each 1,000-base window of the human genome, and for each
mammal T, count:

- **a** = sites where human matches T and chimp doesn't
- **b** = sites where chimp matches T and human doesn't

Normally a and b are small and similar. A pig fragment in the human genome
makes **a** large (human matches pig at every site where pig and chimp
differ) and **b** near zero.

![Test 2: windows](results/figures/04_test2_windows.png)

**Result.** The left panel shows all 1.69 million windows where pig aligns.
The distribution is nearly symmetric around the diagonal: genome-wide, total
a / total b is 1.068 for pig, and 1.064–1.072 for every other mammal.

The right panel shows what a real pig fragment looks like. On chromosome 21 we
planted pig sequence into 0.1% of windows (orange): they reach a = 54–262 with
b ≈ 0, far from anything in the real data. Real windows with b ≈ 0 top out
around a = 30, and the few real windows with higher a also have large b.

We then took every **fragment-like** window (a ≥ 20 and b ≤ a/10) and asked
whether it lights up for pig alone, or for other mammals too:

![Fragment-like windows are shared](results/figures/05_test2_unique.png)

Pig has 106 such windows, and **every one** also lights up for at least one
other mammal. These are most likely places where the *chimp* sequence is
unusual (an assembly error, a misaligned duplicate, or a burst of
chimp-specific change), so human sides with every outgroup at once. Pig has **zero** windows of its own. A few other mammals
have a handful (dog 4, horse 2, elephant 2, dolphin 1), so this is the
expected background rate, and pig falls at the bottom of it.

## 7. Test 3: human-only DNA

McCarthy points to human-specific DNA (stretches humans have and other apes
lack) as evidence of hybrid scrambling. If that DNA came from a pig, it should
look like pig DNA.

**Method.** We collected every human base that has no aligned base in chimp,
gorilla or orangutan: 71.9 million bases, 2.6% of the aligned human genome.
For each mammal we measured what fraction of those bases align to it.

![Test 3: human-specific DNA](results/figures/06_test3_human_specific.png)

**Result.** Human-specific DNA aligns to pig *less* often (1.41%) than to
any control except mouse. The identity where it does align is unremarkable
(70.4% for pig, 68–73% for the others), typical of any two mammals, not of
DNA that came from pig a few million years ago (which would be well above
90%). Human-specific sequence in this alignment is a mix of primate repeat
insertions, recent duplications, and regions missing from the older ape
assemblies. None of it looks pig-derived.

## 8. Test 4: the Y chromosome

In McCarthy's scenario the father was a pig, so the Y chromosome (passed
from father to son) is where pig DNA should have survived best. It's also
where his preprint reports its largest effect: human Y matches pig 40-mers
12.4% more than chimp Y.

**Method.** We reran his 40-mer count on the Y chromosome (see section 11 for
how), with cow and dog as controls, and with both the standard human
reference Y (GRCh38) and the first complete human Y (T2T, 2023).

![Test 4: Y chromosome](results/figures/07_test4_Y.png)

**Result.**

| 40-mers from | GRCh38 Y vs chimp Y | T2T Y vs chimp Y |
|---|---|---|
| pig | **+11.8% ± 5.0** (paper: +12.4%) | −8.5% ± 4.7 |
| cow | +9.7% ± 5.6 | +6.0% ± 5.5 |
| dog | +13.9% ± 5.2 | −47.1% ± 3.4 |

We reproduce his number almost exactly. But cow and dog 40-mers show the same
excess against the GRCh38 Y, and with the complete T2T Y the pig excess
disappears (−8.5%) while dog swings to −47%. More than half of the Y was
missing from GRCh38; T2T filled it in, mostly with large repetitive regions.
On the Y, the statistic is driven by which parts of the chromosome each
assembly contains. Note also that each Y comparison rests on only about 250
segments, so the error bars are wide (±5%); the paper's +12.4% came with
none.

The window scan from Test 2, run on the Y, finds nothing either: pig aligns
to only 886 usable windows of the human Y (versus 4,000–7,500 for cow, horse,
dog and elephant), and the strongest has a = 15, b = 3.

## 9. Test 5: pig-only repeat elements

This is the test that depends least on alignments, statistics or assembly
quality.

**Why it works.** Roughly half of a mammal genome consists of repeat
elements, sequences that copy themselves around the genome. Different
lineages have their own families. Pigs have short repeats (SINEs) called
**PRE-1** and related families, derived from tRNA genes, with about 1.4
million copies in the pig genome (about one every 1.8 kb), plus other
pig-specific repeats. No primate has them. Most of these copies are old
(typically 15–20% diverged from their family's original sequence), so they
were already in pig ancestors long before any hybridization could have
happened. Once inserted, a copy doesn't move again; it just slowly
accumulates mutations, staying recognizable for tens of millions of years
even if the DNA around it is cut into small pieces.

**How many to expect.** At one pig SINE per 1.8 kb, the claimed 2.3% of the
human genome (about 71 million bases) would carry roughly **40,000** pig SINE
copies. Even 0.01% would carry about 170.

**Method.**

1. From the pig RepeatMasker annotation, take every repeat family whose name
   never appears in the human or mouse annotations: 133 families, including
   PRE-1 and other pig SINEs, pig L1 subfamilies, pig retroviruses and DNA
   transposons.
2. Pull 40 real copies of each from the pig genome: the 20 youngest (closest
   to the original) and 20 at random.
3. Do the same for cow-only, dog-only and mouse-only families as controls.
4. Search every ape genome (human GRCh38, human T2T, chimp, bonobo, gorilla)
   with BLAST, the standard tool for finding diverged sequence matches.
   Overlapping hits are merged into loci. A locus is *strong* if its best
   hit has at least 80% identity over 150 bases.

**Positive controls.**

- *Real pig copies.* Searching pig chromosome 18 finds 96% of its 36,636
  pig-specific repeat copies: nearly all of the young ones and 75% of the
  oldest, most worn-down ones (left panel below).
- *Planted copies.* We inserted 300 pig repeat copies, with 2% extra random
  mutations, into human chromosome 21. The search found 287 of them (96%).
  On the normal human chr21 sequence, pig SINE queries find nothing at all.

![Test 5: repeats](results/figures/10_test5_repeats.png)

**Result.**

| query | class | human GRCh38 | human T2T | chimp | bonobo | gorilla |
|---|---|---|---|---|---|---|
| pig | SINE (PRE-1 etc.) | **0** | **0** | 0 | 0 | 0 |
| pig | LTR (retroviruses) | 10 | 10 | 8 | 6 | 8 |
| pig | DNA transposons | 408 | 388 | 398 | 392 | 375 |
| pig | L1 | 1,087 | 1,035 | 1,039 | 1,045 | 1,058 |
| cow | DNA transposons | 508 | 496 | 494 | 488 | 485 |
| cow | L1 | 397 | 376 | 374 | 361 | 375 |
| dog | DNA transposons | 2,297 | 2,236 | 2,190 | 2,179 | 2,125 |

*(Strong loci. All loci, including weak ones, are in
[results/repeats/summary.md](results/repeats/summary.md).)*

- **No pig SINE copies in any ape.** The human reference has 7 weak
  "hits", which are the first 81 bases of a single human tRNA gene (counted 7
  times because GRCh38 includes 6 alternate versions of that region of chr6).
  PRE-1 evolved from a tRNA gene, so its first stretch still resembles one.
  Cow and dog SINEs hit human tRNA genes the same way.
- **The other classes are flat across the apes.** All but 5 of the 1,505
  strong pig DNA transposon, retrovirus and L1 hits in GRCh38 land on a human
  repeat already annotated as the same broad family (Tigger, ERV1, L1). These
  family lineages are older than the pig–primate split (around 90 million
  years ago), so both lineages carry related copies, and a pig subfamily can
  resemble a primate one closely enough to hit. Human, chimp, bonobo and
  gorilla carry them in nearly equal numbers, and dog and cow queries find as many or more.
- **The L1 matches look the same in every ape.** The share of L1 hits with
  ≥ 85% identity to a pig L1 is 0.147–0.156% in every ape genome.

A pig–chimp hybrid would have carried pig-only repeats into its descendants:
tens of thousands for the claimed amount, and hundreds even for a trace. They
aren't there in humans, and they aren't in chimp, bonobo or gorilla either.

## 10. Test 6: an earlier cross, into all great apes

Tests 1–4 compare human with chimp. A believer could move the
hybridization earlier: if it happened before humans and chimps split, both
would carry the pig DNA and comparing them would show nothing. (This isn't
McCarthy's claim, which is specifically about humans, but it's the obvious
fallback.) Test 5 already argues against it, since the pig repeats are
missing from every ape. This test checks it with mutation patterns too.

**Method.** Test 1 moved one level up the family tree:

- **ape state:** all four great apes agree (human = chimp = gorilla = orangutan)
- **monkey state:** two Old World monkeys agree (rhesus = green monkey)
- **ancestral base:** two New World monkeys agree (marmoset = squirrel monkey)

At sites where apes and Old World monkeys differ, one side changed. Pig DNA
in the ancestor of all great apes would make pig carry the ape-side change
more often than other mammals do. For the positive control we plant pig into
all four ape sequences at once.

![Test 6: great apes vs monkeys](results/figures/11_test6_apes_D.png)

**Result.** About 5–6 million informative sites per species, 2,700 blocks.
Every mammal leans strongly toward the ape side here (D ≈ +0.09 to +0.14).
We haven't pinned down why this pattern leans so strongly; possibilities
include different mutation rates on the ape and monkey branches and errors in
the monkey assemblies. Whatever the cause, it affects every mammal, so it
isn't specific to pig. Pig is again in the middle: +0.1226, just
above cow (+0.1217) and below dog, elephant, dolphin and horse.

The controls spread widely here, so the sharpest comparison is between pig
and its closest relative in the set, cow:

![Test 6: pig minus cow](results/figures/12_test6_pig_minus_cow.png)

In the real data pig and cow are indistinguishable (+0.0009 ± 0.0006).
Planting pig DNA in just 0.003% of the apes' genome moves pig six standard
errors above cow. A cross into the ancestor of all great apes is ruled out
at the same level as a human-only one.

**What this test doesn't cover.** It uses only sites where all four great
apes agree, including orangutan. A cross *after* orangutans (or gorillas)
branched off but *before* humans and chimps split would leave pig DNA in
human and chimp but not orangutan, and those sites drop out of both this
test and Test 1. Test 5 closes that gap: the pig repeats are missing from
human, chimp, bonobo and gorilla alike, so no cross at any point in great-ape
history left them behind.

## 11. Rebuilding McCarthy's measurement

Separately from the tests above, we wanted to know why McCarthy got the
number he got. So we rebuilt his analysis from the paper's description:

- 800,536 pig 40-mers, one every 3,000 bases (his 813,194; we skip 40-mers
  containing unknown bases or low-complexity sequence, and his exact
  filtering isn't described)
- a match = at least 35 of 40 bases identical, no gaps
- 101,136-base segments; drop segments more than half `N`, and zero-match
  segments
- each 40-mer counted at most once per segment, and each genome position
  claimed by at most one 40-mer

Our segment counts match his closely (human 26,771 vs his 26,775; bonobo
25,876 vs 25,894). Our match counts are 5–25 times higher than his at every
identity level, so his program evidently finds only some of the matches,
through some detail the paper doesn't describe. That also changes the size
of the human excess: we get **+4.8%** for pig 40-mers where he reports
+1.3%. The direction is the same, and on the Y chromosome our number
(+11.8%) is close to his (+12.4%). Because we can't match his sensitivity
exactly, what matters below is the comparison between species run through
the same program.

Then we did what the paper didn't: ran it with cow, dog and mouse 40-mers,
and against the complete T2T human genome, chimp and gorilla.

![Rebuilt statistic with controls](results/figures/08_reproduction.png)

| 40-mers from | human GRCh38 | human T2T | chimp | gorilla |
|---|---|---|---|---|
| pig | +4.76% ± 0.57 | +3.45% ± 0.56 | −0.15% ± 0.56 | +1.12% ± 0.56 |
| cow | +3.48% ± 0.67 | +3.17% ± 0.67 | −0.82% ± 0.66 | +0.59% ± 0.67 |
| dog | +8.20% ± 0.53 | +7.66% ± 0.54 | −0.54% ± 0.50 | +2.76% ± 0.52 |
| mouse | **+15.10% ± 0.44** | +16.30% ± 0.49 | +0.12% ± 0.38 | +3.60% ± 0.41 |

*(Each genome compared with bonobo; mean matches per segment.)*

What this shows:

- **Human beats bonobo for every species**, not just pig. Mouse 40-mers give
  three times pig's effect and dog nearly twice. By the paper's reasoning,
  humans would be mouse–bonobo hybrids before pig–bonobo ones.
- **Compared on the same segments** (pig matches divided by control matches,
  human relative to bonobo):

  | ratio | human GRCh38 | human T2T | chimp | gorilla |
  |---|---|---|---|---|
  | pig ÷ cow | +1.27% ± 0.22 | +1.55% ± 0.22 | +0.68% ± 0.21 | +0.51% ± 0.22 |
  | pig ÷ dog | −3.17% ± 0.20 | −4.24% ± 0.22 | +0.42% ± 0.20 | −1.57% ± 0.20 |
  | pig ÷ mouse | −8.98% ± 0.44 | −10.87% ± 0.45 | −0.25% ± 0.49 | −2.38% ± 0.48 |

  Pig ancestry in humans would make all three human ratios positive. Against
  dog and mouse they're strongly *negative*. Against cow, pig does come out
  slightly ahead in human (+1.3%, statistically clear). But chimp, which no
  one proposes has pig ancestry, shows half that much against bonobo, and
  the ratios between any two query species move by several percent from one
  assembly to another (pig ÷ mouse: −9% to −11%). A 1.3% shift in one pair is
  within that range.
- **The assembly matters as much as the effect.** GRCh38 and T2T are both
  human, yet pig's excess over bonobo differs between them by 1.3 percentage
  points, the size of McCarthy's whole result. Measured per million bases of
  sequence instead of per segment, the T2T human genome scores *below*
  bonobo for pig 40-mers.

We haven't pinned down which assembly features drive these differences, or
why mouse 40-mers are affected most. But a measure that rates humans three
times more "mouse" than "pig" cannot be read as evidence of pig ancestry.

## 12. Did it need a supercomputer?

No. The brute-force approach compares every 40-mer against every segment. We
measured it: 24 seconds on 16 cores for a single 101 kb segment, or about a
week for one genome.

Indexing solves this. If a 40-mer matches with at most 5 mismatches, then
splitting it into three 13-base blocks guarantees at least one block has at
most 1 mismatch (the pigeonhole principle). So we put every block of every
query, plus all its 1-mismatch variants, into a lookup table with 4¹³ slots,
then read each genome once, looking up each position, and verify candidates
with a few bit operations. The program ([`kmersweep/`](kmersweep/), in Rust)
gives the same matches as brute force on test segments.

![Compute comparison](results/figures/09_compute.png)

Indexing instead of comparing everything with everything is also how
standard sequence-search tools (BLAST, BWA, Bowtie) work.

## 13. What a believer could still argue

Taking the hypothesis as seriously as possible, these are the remaining
escape routes and where they stand:

| argument | status |
|---|---|
| The pig DNA is in short pieces the tests miss | A 300-base piece still carries ~100 pig-matching differences; Tests 1 and 6 count every site individually, and Test 5's repeat copies are only ~300 bases long anyway. |
| The cross happened before the human–chimp split | Test 6 for a cross into all great apes; for any timing, the absence of pig repeats from human, chimp, bonobo and gorilla (Test 5). |
| The pig DNA sits where alignments don't reach (repeats, unfinished regions) | Test 3 covers human-only sequence; Test 5 searches whole genomes, including the complete T2T assembly, without any alignment. |
| Selection removed most of the pig DNA | Then the claimed 2.3% is gone too; what remains would have to be under 0.003%. |
| The father was an extinct pig relative, not a modern pig | An extinct pig relative would still share most of its DNA, and its repeat families, with modern pigs, and would be far closer to pig and cow than to mouse or elephant. Pig and cow show nothing beyond the other controls, and Test 5's pig repeat families are tens of millions of years old, so an extinct relative would carry them too. |
| The old chimp assembly biases the alignment tests | It does bias them slightly, but about equally for every species (that's what the controls are for), and Test 5 uses modern assemblies of human, chimp, bonobo and gorilla. |

The one result that would revive the hypothesis is a pig-only repeat
inserted in the human genome but absent from chimp. We looked, with a method
that finds 96% of planted copies, and found none.

## 14. Caveats

- The alignment-based tests (1, 2, 3 and 6) use the older chimp (panTro4) and
  pig (susScr3) assemblies in the UCSC alignment. Every comparison is against
  control species that share those limitations, and the planted-DNA controls
  measure sensitivity directly.
- Planted DNA is modern pig sequence. A real fragment from millions of years
  ago would differ from modern pig by a few percent (changes on both the
  human and the pig side since then), which is small compared with the ~30%
  difference between pig and ape DNA. The repeat-search control added 2%
  mutations to cover this.
- The 0.003% detection limit applies to aligned, non-repeat sequence. Tests 3
  and 5 cover the rest.
- Test 5 uses RepeatMasker family names to decide what is "pig-only". Some
  families named in pig but not human are old enough that primates carry
  related copies (which is why the non-SINE classes produce hits). That's why
  we compare across all apes and with other species' repeats rather than
  counting raw hits.
- We reproduce McCarthy's segment counts and his Y result, but our match counts
  are higher than his and our autosomal excess is larger (+4.8% vs +1.3%);
  his program apparently uses an undocumented rule. The species ordering
  (mouse > dog > pig > cow) holds under every counting variant we tried.
- The planted-DNA controls replace whole 1 kb windows, which is a simple
  model of introgression. Real pig tracts would be shorter and scattered
  (section 3), but tests 1 and 6 count sites one at a time, so what matters
  for them is the total amount of pig sequence, not how it is arranged.

## 15. Conclusion

The idea that humans descend from a pig–chimpanzee cross makes testable
predictions about our DNA. We tested six of them with public genomes:
mutation sharing across the whole genome, local pig fragments, human-only
DNA, the Y chromosome, pig-only repeat elements, and an earlier cross into all
great apes. Each test came with control species and planted-DNA checks
showing it could find pig ancestry far below the amount claimed.

None found any. Pig behaves like cow, dog and the other control mammals in
every test, and the human genome contains no copies of the pig's own repeat
elements. McCarthy's direction of effect is reproducible: human 40-mer counts
do come out above bonobo's. But mouse, dog and cow 40-mers do the same, mouse
most of all, and the size of the effect shifts with which human genome
assembly is used. Whatever it reflects, it isn't pig ancestry.

---

## Appendix: reproducing this

- Commands for every test are in the [README](README.md#running-it).
- Figures: `uv run python scripts/make_figures.py` (reads `results/`, writes
  `results/figures/`).
- Detailed tables: [results/FINDINGS.md](results/FINDINGS.md); notes on the
  preprint: [PAPER_NOTES.md](PAPER_NOTES.md).
- Raw inputs (~85 GB of alignments, genomes, BLAST databases) are downloaded
  by the scripts and not stored in the repository.

| test | script | output |
|---|---|---|
| 1 | `scripts/count_sites.py`, `scripts/summarize.py` | `results/chr*.counts.tsv` |
| 2, 3, 4 (windows) | `scripts/window_scan.py` | `results/windows/` |
| 4 (40-mers), reproduction | `kmersweep/`, `scripts/summarize_boomstick.py` | `results/boomstick/` |
| 5 | `scripts/repeat_queries.py`, `scripts/run_repeat_blast.sh`, `scripts/summarize_repeats.py` | `results/repeats/summary.md` |
| 6 | `scripts/ape_monkey_sites.py` | `results/apes/` |
