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
- **Why.** Most come from NA12878's own chrX and from satellite repeats that
  GRCh38 assembles on chrY but not on the acrocentric chromosomes. About 15%
  come from foreign DNA in this particular Illumina dataset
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
most of them to foreign DNA in this dataset. NA12879, NA12878's XX daughter,
gives 75% and 5%.

![chrY regions with reads in NA12878, their destinations on T2T-CHM13, and MSY depth by sample](../img/chry_composite.png)

## Foreign DNA in NA12878's Platinum Pedigree Illumina data

The Illumina BAM for NA12878 carries about 0.5% DNA from other people, including
male DNA, which gives about 15% of its chrY reads:

- **chrY.** Male-specific depth is 0.56% of NA12877's on Illumina. It is 20x
  lower on Element, and the HiFi and ONT data have 0-1 reads
- **chr20.** At sites where NA12878 and both parents are homozygous reference,
  only the Illumina reads carry other people's alleles above the error rate
- **Lanes.** The chrY reads are in all 20 lanes, at rates that differ by flow
  cell (0.36-0.75%). That points to the sequencing runs, such as index hopping,
  rather than the DNA sample, and argues against microchimerism

![NA12878 chrY depth by dataset, chr20 foreign alleles, rate by lane, and a JBrowse view](../img/chry_foreign_dna.png)

To be continued. Untested: whether other samples on the same flow cells are
affected, a VerifyBamID2 estimate, the same check on CHM13-aligned BAMs, a
DRAGEN-versus-bwa comparison on 1000 Genomes XX samples, and Y-lineage calls on
the foreign reads. The scripts and tables are in
[`scripts/chry_composite/foreign_dna`](../scripts/chry_composite/foreign_dna)
[(Platinum Pedigree data)](https://github.com/Platinum-Pedigree-Consortium/Platinum-Pedigree-Datasets).

## How pipelines handle chrY in XX samples

- **Sex from coverage ratios.** DRAGEN's ploidy estimator compares the coverage
  of each sex chromosome with autosomal coverage, and calls XX when the
  chrY-to-autosome ratio is under 0.25
  [(DRAGEN)](https://help.dragen.illumina.com/dragen-v4.4/product-guide/dragen-v4.4/dragen-dna-pipeline/ploidy-calling/ploidy-estimator.md).
  gnomAD combines chrX and chrY coverage outside the pseudoautosomal regions,
  normalized to chr20 coverage, with an inbreeding coefficient computed from
  chrX genotypes
  [(gnomAD v3)](https://gnomad.broadinstitute.org/news/2019-10-gnomad-v3-0)
- **Sex from X heterozygosity.** peddy compares reported sex with genotypes on
  chrX outside the pseudoautosomal regions
  [(peddy)](https://peddy.readthedocs.io/en/latest/output.html).
  `plink --check-sex` calls female below a chrX inbreeding coefficient of 0.2
  and male above 0.8, optionally adding chrY call counts
  [(PLINK 1.9)](https://www.cog-genomics.org/plink/1.9/basic_stats#check_sex)
  [(PLINK 2)](https://www.cog-genomics.org/plink/2.0/basic_stats#check_sex)
- **Sex from MSY depth.** XYalign compares chromosome-wide depth and mapping
  quality. In NA12878's family the XX samples have 0.003-0.004x across the MSY
  and the XY samples 0.35-0.50x (panel D above)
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
