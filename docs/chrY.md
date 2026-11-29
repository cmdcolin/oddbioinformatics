# chrY-aligned reads in XX samples

Sequencing breaks a genome into millions of short fragments, called reads, and
software places each read where it best matches a reference genome. The standard
human reference contains both an X and a Y. Parts of the Y closely resemble the
X, and other parts resemble repeats on other chromosomes that the reference
leaves out. Reads from those parts of an XX genome can be placed on the Y. A
real Y gives even coverage along its whole length; misplaced reads pile up in a
few similar-looking stretches.

In software terms:

- **What goes wrong.** NA12878, an XX sample, has about 150,000 reads on chrY. A
  sex check that counts chrY reads sees them, and a variant caller run over
  every contig treats them as chrY evidence
- **Why.** About 85% come from NA12878's own chrX and from satellite repeats
  that GRCh38 assembles on chrY but not on the acrocentric chromosomes. The
  other 15% come from male DNA, about 0.5% of this sequencing run of NA12878, a
  level that differs about 50-fold between runs
- **What pipelines do.** Infer sex from X heterozygosity or depth across the
  male-specific region (MSY), then use a sex-specific reference or haploid
  calling. See the last section

Counts come from the Platinum Pedigree Consortium's DRAGEN v4.2.4 GRCh38 BAMs
unless noted, and are reproducible from
[`scripts/chry_composite`](../scripts/chry_composite). Depth is relative to the
autosomal mean, so one copy of a chromosome is 0.5x.

## NA12878's chrY-aligned reads by region of GRCh38

NA12878 (XX) has 150,120 primary reads aligned to chrY, about 3% as many as
NA12882 (XY), NA12878's son. The PARs are masked on chrY in this reference, so
no reads land there.

| GRCh38 chrY region                              | primary reads | MAPQ >= 30 |
| ----------------------------------------------- | ------------- | ---------- |
| X-transposed region, 3.05-6.23 Mb               | 28,015        | 3,504      |
| centromeric beta satellite, 10.0-12.5 Mb        | 56,840        | 4,125      |
| beta satellite proximal to PAR2, 56.67-56.89 Mb | 47,761        | 9,960      |
| rest of the MSY                                 | 17,504        | 6,209      |

The X-transposed region is ~99% identical to Xq21. Across the unique sequence of
the MSY, NA12882 has 0.49x and NA12878 0.0039x.

![chrY depth in three 100 kb windows, NA12878 and NA12882](../img/chry_windows.png)

## Realignment of NA12878's chrY reads to T2T-CHM13

CHM13v2 assembles the satellite arrays on the acrocentric short arms that GRCh38
leaves as N, and its chrY comes from HG002. Realigning NA12878's chrY reads to
it with minimap2 (`chm13_realign.sh`):

| GRCh38 chrY region              | reads  | to chrX or an autosome      | chrY, MAPQ < 30 | chrY, MAPQ >= 30 |
| ------------------------------- | ------ | --------------------------- | --------------- | ---------------- |
| X-transposed region             | 28,015 | 60%, mostly chrX            | 30%             | 8%               |
| centromeric beta satellite      | 56,840 | 89%, mostly acrocentrics    | 4%              | 2%               |
| beta satellite proximal to PAR2 | 47,761 | 72%, mostly chr21 and chr22 | 26%             | 1%               |
| rest of the MSY                 | 17,504 | 29%                         | 30%             | 36%              |

In total 71% move to chrX or an autosome, 19% stay on chrY at MAPQ < 30, where
CHM13 still cannot tell the copies apart, and 3% are unmapped. 10,166 reads (7%)
stay on chrY at MAPQ >= 30, 6,216 of them in the MSY. The next section traces
them to male DNA in the sequencing run. NA12879, NA12878's XX daughter, gives
75% and 5%.

![chrY regions with reads in NA12878, their destinations on T2T-CHM13, and MSY depth by sample](../img/chry_composite.png)

## Male DNA in NA12878's Platinum Pedigree library

The reads that stay on chrY at MAPQ >= 30 in the MSY vary with the sequencing
run. MAPQ >= 30 reads in chrY:13-20 Mb, relative to chr20:31-32 Mb and expressed
as a percentage of NA12882's ratio (`msy_runs.sh`):

| NA12878 run                                | MSY reads | % of an XY sample's depth | mate on chrY |
| ------------------------------------------ | --------- | ------------------------- | ------------ |
| Platinum Pedigree, Illumina, DRAGEN v4.2.4 | 3,019     | 0.51%                     | 99%          |
| 10x Genomics linked reads, Long Ranger 2.1 | 18,726    | 0.66%                     | 84%          |
| Element AVITI, standard insert, GIAB       | 487       | 0.031%                    | 76%          |
| Element AVITI, long insert, GIAB           | 125       | 0.017%                    | 47%          |
| NHGRI 300x, Illumina, novoalign            | 728       | 0.014%                    | 84%          |

Every run is scaled by one XY sample from one pipeline, so each value is good to
about a factor of two, against a 47-fold range
[(GIAB HG001 data)](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/NA12878/).
Three further checks on the Platinum Pedigree BAMs (`analysis.py`):

- **Other chrY regions.** Male DNA at the level seen in the rest of the MSY,
  0.46% of NA12882's reads, predicts 1,026 centromeric-satellite reads staying
  on CHM13 chrY at MAPQ >= 30; NA12878 has 1,046. In the X-transposed region it
  predicts 983 against 1,330, and near PAR2 24 against 134, so about 460 reads
  there are X or satellite reads CHM13 still places on chrY. NA12879 matches
  within 10% in the X-transposed region and centromeric satellite
- **Autosomes.** At 784 sites on chr20:31-35 Mb where NA12878 is homozygous and
  NA12877, NA12878's husband, is homozygous for another base, 0.56% of NA12878's
  reads carry his base, against a 0.037% sequencing-error rate
- **Y lineage.** At 403 sites in chrY:13-20 Mb where the Ys of NA12882 and
  NA12891 differ, 27 of NA12878's reads carry the allele of NA12882's Y, which
  NA12877, NA12886 and NA12889 share, and 7 carry NA12891's

So about 0.5% of NA12878's Platinum Pedigree reads come from another person,
most likely NA12878's male relatives in the same dataset, through sample
contamination or index hopping. At 0.46% of NA12882's 4.92 million chrY reads,
that is about 22,500 of NA12878's 150,120.

## chrY depth by sample in one pedigree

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

## How pipelines handle chrY in XX samples

- **Sex from X heterozygosity.** peddy compares reported sex with genotypes on
  the non-PAR X [(peddy)](https://peddy.readthedocs.io/en/latest/output.html).
  `plink --check-sex` calls female below an X inbreeding coefficient of 0.2 and
  male above 0.8, optionally adding chrY call counts
  [(PLINK 1.9)](https://www.cog-genomics.org/plink/1.9/basic_stats#check_sex)
  [(PLINK 2)](https://www.cog-genomics.org/plink/2.0/basic_stats#check_sex)
- **Sex from MSY depth.** XYalign compares chromosome-wide depth and mapping
  quality. In the pedigree above the XX samples have 0.003-0.004x across the MSY
  and the XY samples 0.35-0.50x
- **A sex-specific reference.** XYalign hard-masks chrY with N in the reference
  used for XX samples, and recommends masking the chrY PARs for XY samples
  [(Webster et al. 2019)](https://academic.oup.com/gigascience/article/8/7/giz074/5530326)
- **PAR-masked analysis sets.** Masking PAR on chrY keeps PAR reads on chrX
  [(NCBI README)](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/README_analysis_sets.txt)
- **Haploid calling for XY samples.** DeepVariant takes
  `--haploid_contigs chrX,chrY` and `--par_regions_bed` and removes heterozygous
  calls outside the PARs
  [(DeepVariant)](https://github.com/google/deepvariant/blob/r1.6/docs/deepvariant-haploid-support.md)
- **T2T-CHM13.** Realigned to it, 71% of NA12878's chrY reads move to chrX or an
  autosome
