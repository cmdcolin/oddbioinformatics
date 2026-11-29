# chrY reads in XX samples

Consumer whole-genome sequencing hands people a BAM file, and an XX customer who
opens it finds hundreds of thousands of reads on chrY. This page shows where
they come from and why they don't mean a Y chromosome. The figures and counts
are reproducible from [`scripts/chry_composite`](../scripts/chry_composite),
except the reference-swap figure, which needs CHM13 alignments not committed
here.

Depth below is relative to the autosomal mean, so one copy of a chromosome is
0.5x.

## Sources of chrY reads in an XX sample

NA12878, an XX female sequenced to ~35x by 1000 Genomes, has 884,578 reads on
chrY, 14% of an XY sample's 6,118,277. They map to three kinds of sequence chrY
shares with the rest of the genome:

- **Pseudoautosomal regions.** PAR1 and PAR2 are byte-identical on chrX and chrY
  in hg38, so on a reference that keeps both copies the reads split evenly
  between them at MAPQ 0, in XX and XY samples alike. Analysis-set references
  avoid this by masking PAR on chrY with N
- **The X-transposed region.** chrY:3.05-6.23 Mb is ~99% identical to Xq21
- **Satellite arrays.** 90% of her chrY reads sit in two satellite blocks, at
  chrY:10.0-12.5 Mb and just proximal to PAR2. The arrays they came from are
  missing from GRCh38, so bwa gives the chrY copy a high MAPQ, and 96% of her
  `MAPQ >= 30` chrY reads are here

![Per-base chrY depth in three windows, XX vs XY](../img/chry_windows.png)

Outside those blocks, an XY sample has a flat 0.48x across the male-specific
region (MSY) and NA12878 has 0.015x, in short spikes rather than a plateau.

## An XX mother's chrY depth matches her XX daughter's, not her XY sons'

The Platinum Pedigree Consortium aligned NA12878's whole family with one
pipeline. Her sons' Y came from their father, so comparing her reads with theirs
measures how Y-like her artifact reads are, not kinship.

![chrY read depth for an XX mother, her XX daughter, her XY son and her XY father-in-law](../img/chry_family.png)

| region                     | NA12878 mother | NA12879 daughter | NA12882 son | NA12886 son | NA12889 father-in-law |
| -------------------------- | -------------- | ---------------- | ----------- | ----------- | --------------------- |
| X-transposed region        | 0.037          | 0.032            | 0.462       | 0.471       | 0.459                 |
| MSY, unique sequence       | 0.0039         | 0.0031           | 0.487       | 0.497       | 0.491                 |
| centromeric satellite      | 0.081          | 0.073            | 0.721       | 0.739       | 0.716                 |
| satellite proximal to PAR2 | 1.14           | 0.96             | 37.5        | 38.6        | 37.4                  |

Across chrY her window profile correlates at r = 0.99 with her daughter's and
0.24-0.25 with every man's. In the X-transposed region her daughter shares 97.7%
of her non-reference alleles and her sons about 20%, because those alleles are X
alleles.

![Window-by-window comparison of the XX mother against XX and XY relatives, and X-allele sharing](../img/chry_similarity.png)

[(Platinum Pedigree Consortium)](https://github.com/Platinum-Pedigree-Consortium/Platinum-Pedigree-Datasets)

## An XX sample's chrY reads are 99.8% identical to her son's Y

Over chrY:13-20 Mb, at positions where both samples have reads:

| comparison                                  | % identical | differing positions |
| ------------------------------------------- | ----------- | ------------------- |
| NA12882 and his grandfather NA12889, same Y | 99.9989%    | 6                   |
| NA12882 and NA12891, two unrelated Ys       | 99.9864%    | 72                  |
| NA12878 (XX) and her son NA12882            | 99.8375%    | 887                 |
| NA12878 (XX) and NA12891, an unrelated Y    | 99.8317%    | 893                 |

A 99.8% match to a Y does not show that she has one. The comparison ignores the
92% of the window where she has no reads, which is the evidence she has no Y,
and she is as close to a stranger's Y as to her son's.

![Sources of an XX sample's chrY reads, and her 99.8% match to her son's Y](../img/chry_composite.png)

Depth is what separates the groups: 0.003-0.004x for the XX samples against
0.35-0.50x for every XY sample, with nothing in between. Fetal microchimerism
from her four sons would add about ten reads across this window, far below the
~6,600 artifact reads.

## T2T-CHM13 halves an XX sample's chrY read count

With the same pipeline, NA12878 has 156,293 chrY reads on GRCh38 and 71,519 on
T2T-CHM13v2, while her son's count rises because the complete Y is 5 Mb longer.
CHM13 assembles the satellite arrays that GRCh38 leaves as N, so their reads
spread out instead of piling onto the short stretch GRCh38 has. The aligner
matters too: bwa-mem on the 1000 Genomes analysis set gives her 884,578.

![chrY depth for NA12878, an XX sample, on GRCh38 and on T2T-CHM13v2](../img/chry_reference.png)

[(marbl/HG002)](https://github.com/marbl/HG002)
[(Heng Li)](https://lh3.github.io/2017/11/13/which-human-reference-genome-to-use)
