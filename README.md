# Are humans pig–chimp hybrids? Checking with public genomes

Eugene McCarthy's hybrid hypothesis says humans came from a pig × chimpanzee
cross followed by many generations of backcrossing to chimps. His 2024 bioRxiv
preprint, *Human Autosomal Nucleotide Positions Differing from Bonobo Instead
Match Pig* ([10.1101/2024.08.14.607926](https://www.biorxiv.org/content/10.1101/2024.08.14.607926v1.full)),
looks at sites where human differs from bonobo and reports that the human base
often matches pig.

This repo tests that claim ourselves.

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

## Data

UCSC `hg38` 100-way vertebrate multiz alignment
(<https://hgdownload.soe.ucsc.edu/goldenPath/hg38/multiz100way/maf/>):
human hg38, chimp panTro4, gorilla gorGor3, orangutan ponAbe2, pig susScr3,
cow bosTau8, dolphin turTru2, horse equCab2, dog canFam3, mouse mm10, elephant loxAfr3.

The 100-way alignment has no bonobo, so we use chimp. Chimp and bonobo are
equally related to humans (they split from each other after the human line
split off), so the test works the same either way.

## Running it

```bash
uv sync
./run.sh chr21          # downloads ~0.9 GB, counts, summarizes
./run.sh chr21 chr22    # more chromosomes
```

Results go to `results/`. See [`results/FINDINGS.md`](results/FINDINGS.md).
