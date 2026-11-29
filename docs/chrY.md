# chrY-aligned reads in XX samples

Standard human references include chrY, so an aligner places some reads from an
XX sample there. This page measures where those reads come from in NA12878 and
which checks tell XX from XY anyway. Counts come from the Platinum Pedigree
Consortium's DRAGEN v4.2.4 GRCh38 BAMs and are reproducible from
[`scripts/chry_composite`](../scripts/chry_composite).

Depth below is relative to the autosomal mean, so one copy of a chromosome is
0.5x.

## NA12878's chrY-aligned reads by region of GRCh38

NA12878 (XX) has 156,293 reads aligned to chrY, 23,798 of them at MAPQ >= 30.
NA12882 (XY), NA12878's son, has 4,941,948. The PARs are masked on chrY in this
reference, so no reads land there.

| GRCh38 chrY region                              | all reads | MAPQ >= 30 |
| ----------------------------------------------- | --------- | ---------- |
| X-transposed region, 3.05-6.23 Mb               | 28,298    | 3,504      |
| centromeric beta satellite, 10.0-12.5 Mb        | 61,572    | 4,125      |
| beta satellite proximal to PAR2, 56.67-56.89 Mb | 48,351    | 9,960      |
| rest of the male-specific region (MSY)          | 18,072    | 6,209      |

The X-transposed region is ~99% identical to Xq21. Across the unique sequence of
the MSY, NA12882 has 0.49x and NA12878 0.0039x.

![chrY depth in three 100 kb windows, NA12878 and NA12882](../img/chry_windows.png)

## Realignment of NA12878's chrY reads to T2T-CHM13

CHM13v2 assembles the satellite arrays on the acrocentric short arms that GRCh38
leaves as N, and its chrY comes from HG002. Realigning NA12878's MAPQ >= 30 chrY
reads to it with minimap2 (`chm13_realign.sh`):

| GRCh38 chrY region              | reads | moved to chrX or an autosome | still chrY at MAPQ >= 30 |
| ------------------------------- | ----- | ---------------------------- | ------------------------ |
| X-transposed region             | 3,504 | 55%, almost all chrX         | 39%                      |
| centromeric beta satellite      | 4,125 | 66%, mostly acrocentrics     | 26%                      |
| beta satellite proximal to PAR2 | 9,960 | 88%, mostly chr21 and chr22  | 1%                       |
| rest of the MSY                 | 6,209 | 2%                           | 95%                      |

In total 8,500 of the 23,798 reads (36%) still align to chrY at MAPQ >= 30, and
5,637 of 18,827 (30%) for NA12879, NA12878's XX daughter. Most of them, 5,929
for NA12878, are in the MSY. Their source is not established here. Candidates
include male DNA in the library and index hopping on the sequencing run, neither
of which is tested.

![chrY regions with reads in NA12878, their destinations on T2T-CHM13, and MSY depth by sample](../img/chry_composite.png)

## chrY depth by sample in one pedigree

The Platinum Pedigree Consortium aligned NA12878's family with one pipeline.
NA12882 and NA12886 carry the Y of NA12889, their paternal grandfather.

![chrY read depth for NA12878, NA12879, NA12882 and NA12889](../img/chry_family.png)

| region                     | NA12878 (XX) | NA12879 (XX) | NA12882 (XY) | NA12886 (XY) | NA12889 (XY) |
| -------------------------- | ------------ | ------------ | ------------ | ------------ | ------------ |
| X-transposed region        | 0.037        | 0.032        | 0.462        | 0.471        | 0.459        |
| MSY, unique sequence       | 0.0039       | 0.0031       | 0.487        | 0.497        | 0.491        |
| centromeric satellite      | 0.081        | 0.073        | 0.721        | 0.739        | 0.716        |
| satellite proximal to PAR2 | 1.14         | 0.96         | 37.5         | 38.6         | 37.4         |

Across chrY, NA12878's 10 kb window profile correlates at r = 0.99 with
NA12879's and 0.24-0.25 with each XY sample's. In the X-transposed region
NA12879 shares 97.7% of NA12878's non-reference alleles and NA12882 and NA12886
18-22%, consistent with those reads coming from chrX.

![Window-by-window comparison of NA12878 against XX and XY relatives, and X-allele sharing](../img/chry_similarity.png)

[(Platinum Pedigree Consortium)](https://github.com/Platinum-Pedigree-Consortium/Platinum-Pedigree-Datasets)

## MSY consensus identity between NA12878 and XY samples

Over chrY:13-20 Mb, at positions where both samples have reads:

| comparison                          | % identical | differing positions |
| ----------------------------------- | ----------- | ------------------- |
| NA12882 and NA12889, same Y lineage | 99.9989%    | 6                   |
| NA12882 and NA12891, unrelated Ys   | 99.9864%    | 72                  |
| NA12878 (XX) and NA12882            | 99.8375%    | 887                 |
| NA12878 (XX) and NA12891            | 99.8317%    | 893                 |

NA12878 has reads at only 8% of positions in the window, and is no closer to
NA12882's Y than to NA12891's, so identity over covered positions does not
indicate a Y.

## Methods that separate XX from XY despite chrY-aligned reads

- **Depth across the MSY.** Across its unique sequence the XX samples have
  0.003-0.004x and the XY samples 0.35-0.50x
- **PAR-masked analysis sets.** Masking PAR on chrY keeps PAR reads on chrX
  [(NCBI README)](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/README_analysis_sets.txt)
- **MAPQ and region filters.** Excluding the X-transposed region and the
  satellite blocks removes 74% of NA12878's MAPQ >= 30 chrY reads
- **A sex-specific reference.** Aligning XX samples to a reference without chrY
  [(Webster et al. 2019)](https://academic.oup.com/gigascience/article/8/7/giz074/5530326)
- **T2T-CHM13.** Its assembled acrocentric arrays take 82% of NA12878's MAPQ >=
  30 satellite reads off chrY
