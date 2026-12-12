# Findings: chromosome 21 (first pass)

Data: UCSC hg38 multiz100way, chr21. Results use only sites that are not
soft-masked repeats in any of the four apes (the "all sites" numbers say the
same thing). About 98k polarized human/chimp differences per test species.
Errors come from a delete-one-1 Mb-block jackknife over 38 blocks. Runtime is
about 3 minutes on one laptop core.

![D by species](D_unmasked.png)

## 1. The naive "human matches pig" signal is real, but every mammal shows it

At sites where human ≠ chimp, pig matches human 42.7% of the time and chimp
40.9%. Pig does lean toward human. But so do cow (42.9 / 40.6), dog
(43.2 / 41.0), horse, dolphin, elephant, and even mouse (40.4 / 38.3).

So a McCarthy-style count *will* find that human differs from bonobo at sites
where pig matches human. It finds the same for every other mammal we tried.
That signal says nothing about pigs.

## 2. The polarized test: pig is no different from the controls

| species | T shares human-derived base | T shares chimp-derived base | D ± SE |
|---|---|---|---|
| pig | 16.29% | 15.33% | +0.030 ± 0.007 |
| cow | 16.90% | 15.57% | +0.041 ± 0.008 |
| dolphin | 15.25% | 14.42% | +0.028 ± 0.007 |
| horse | 15.08% | 14.11% | +0.034 ± 0.007 |
| dog | 16.25% | 15.13% | +0.036 ± 0.007 |
| mouse | 20.63% | 18.87% | +0.045 ± 0.007 |
| elephant | 16.83% | 15.83% | +0.031 ± 0.007 |

Every species gets the same small positive D, about +0.03 to +0.045. It's a
systematic bias shared by all of them. The likeliest causes are errors in the
older chimp assembly (panTro4), which create fake "chimp-derived" bases that
no other species shares, and alignment artifacts. Pig ancestry can't explain it,
since mouse and elephant show it as strongly as pig.

The real test is **pig minus control**. Pig would have to stand out:

| control | D(pig) − D(control) | Z |
|---|---|---|
| cow | −0.011 ± 0.008 | −1.4 |
| dolphin | +0.002 ± 0.006 | +0.3 |
| horse | −0.003 ± 0.007 | −0.5 |
| dog | −0.005 ± 0.008 | −0.7 |
| mouse | −0.014 ± 0.010 | −1.5 |
| elephant | −0.000 ± 0.008 | −0.0 |

Pig doesn't stand out. If anything it sits slightly *below* cow and mouse.

## 3. Could the test see a small pig contribution? (spike-in)

We pasted pig sequence into a random fraction of 1 kb windows of the human
chr21 sequence and reran:

| pig spiked into human | D(pig) | pig − controls, Z range | detected? |
|---|---|---|---|
| 0 (real data) | +0.030 | −1.5 … +0.3 | — |
| 1% | +0.470 | +20.6 … +28.8 | overwhelmingly |
| 0.1% | +0.127 | +3.3 … +4.3 | yes, vs every control |
| 0.03% | +0.075 | +1.2 … +2.5 | borderline |
| 0.01% | +0.057 | +0.5 … +1.5 | not on one chromosome |

Chromosome 21 alone rules out a pig contribution of about **0.1% or more**
(at least on this chromosome). Chr21 is about 1.5% of the genome. Running all
autosomes should shrink the error bars about 5×, pushing the detection floor
to roughly 0.01–0.02%.

For comparison, non-African humans carry about 2% Neanderthal DNA, and this
same kind of test detects it easily. A pig fraction of 0.1% is what you'd
expect after about nine generations of backcrossing to chimps, if no pig DNA
were lost by chance or selection.

## Caveats

- One chromosome so far. Some other chromosome could still hold a pig
  segment. Run `./run.sh chr1 chr2 ...` to check.
- The spike-in uses *modern* pig sequence. A real hybridization event millions
  of years ago would leave segments that have diverged from modern pig. They'd
  still share pig-lineage bases well above the control rate, though, so the
  test would still detect them, just a bit less strongly.
- The pig assembly here (susScr3) is old. Newer assemblies (Sscrofa11.1)
  wouldn't change the logic.
- This tests one prediction: gene flow from pig shows up as pig-specific
  sharing of human-derived bases. That's the prediction that matters for the
  2024 preprint's argument.
