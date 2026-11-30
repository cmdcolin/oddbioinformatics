# oddbioinformatics

Quirks in bioinformatics data, file formats and reference genomes that trip up
genome browsers, annotation pipelines, aligners and variant callers

Figures keep the licenses of their original sources; the text is CC0

## File formats

### 0-based vs 1-based coordinates

- 0-based, half-open: BED, BAM, BCF, 2bit, and the htslib/pysam APIs
- 1-based, closed: GFF3, GTF, SAM, VCF, wig, and the locstrings people type into
  genome browsers
- 0-based, closed: AGC region strings, so `ctg:0-99` is the first 100 bases
  [(OpenHGL)](https://github.com/lh3/OpenHGL)

![The same four bases as BED 2-6 and as GFF 3-6](img/coordinates.svg)

One feature is `chr1 100 200` in BED and `chr1 101 200` in GFF. samtools uses
both at once: 1-based region strings on its command line, a 0-based C API
underneath. Bioconductor's GRanges is 1-based, so rtracklayer's import()
adds 1 to every BED start, and logic ported between R and Python comes out off
by one.

[(UCSC blog)](https://genome-blog.gi.ucsc.edu/blog/2016/12/12/the-ucsc-genome-browser-coordinate-counting-systems/)
[(rtracklayer)](https://bioconductor.org/packages/release/bioc/html/rtracklayer.html)

### chr1 or 1, chrM or MT

- UCSC: `chr1`, `chrM`
- Ensembl and GRCh37 "b37": `1`, `MT`
- NCBI RefSeq: `NC_000001.11`

Intersecting a `chr1` BED with a `1` BAM usually finds zero overlaps and reports
no error.

To convert names, use the NCBI assembly report. It is a primary source and
usually has the most information, but it is harder to parse. Each row gives
the NCBI name, GenBank and RefSeq accessions, UCSC-style name, length, and
sequence role (assembled chromosome, unplaced scaffold, alt, patch).
[(GRCh38 assembly report)](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_assembly_report.txt)

### GFF phase is not reading frame

GFF3 phase is the number of bases to skip to reach the first complete codon.
"Frame" in other tools often counts the other way, the position of the first
base within its codon. The two agree at 0 and swap 1 and 2, so copying the
number across mistranslates every exon where it isn't 0.
[(GFF3 spec)](https://github.com/the-sequence-ontology/specifications/blob/master/gff3.md)

### GTF files disagree on whether the CDS includes the stop codon

GFF3 includes the stop codon in the CDS. GTF 2.2 leaves it out of both the CDS
and the 3'UTR and gives it a `stop_codon` line of its own. The last CDS of OR4F5
on GRCh38, stop codon chr1:70006-70008:

```
GTF   GENCODE, Ensembl, RefSeq, UCSC   CDS  69037  70005
GTF   gffread 0.12.7 -T                CDS  69037  70008
GFF3  GENCODE, Ensembl, RefSeq         CDS  69037  70008
```

gffread folds the stop codon into the CDS even when writing GTF. AUGUSTUS does
too by default but keeps the `stop_codon` line, so the two overlap:

```
default                           CDS         6494  6903
                                  stop_codon  6901  6903
--stopCodonExcludedFromCDS=true   CDS         6494  6900
```

[(GTF2.2 spec)](http://mblab.wustl.edu/GTF22.html)
[(AUGUSTUS manual)](https://github.com/Gaius-Augustus/Augustus/blob/master/docs/RUNNING-AUGUSTUS.md)

### Minus-strand coordinates in PSL and MAF

On the `-` strand, PSL's qStart and qEnd are forward-strand positions but its
qStarts are on the reverse complement, and MAF's start counts from the end of
the source sequence. A parser that reads them all as forward-strand puts
minus-strand blocks at their mirror image.
[(UCSC formats)](https://genome.ucsc.edu/FAQ/FAQformat.html)

### Non-ACGT letters in fasta files

NCBI's GRCh38.p14, including its analysis sets, contains IUPAC ambiguity codes
other than N:

```
B 2   K 8   M 8   R 29   S 5   W 15   Y 36
```

UCSC's hg38.fa.gz and mouse GRCm38.p5 have none. Count them with
[count_fasta_letters.pl](count_fasta_letters.pl).
[(NCBI RefSeq)](https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/annotation/GRCh38_latest/refseq_identifiers/GRCh38_latest_genomic.fna.gz)

### Colons, commas and pipes in FASTA sequence names

The Broad's hg38 FASTA has HLA contigs named like `HLA-A*01:01:01:01`, whose
colons clash with region strings like `chr1:1-100`. A survey of real reference
names found 1,577 with `:`, 496 with `,` and over a million with `|`
[(hts-specs #291)](https://github.com/samtools/hts-specs/issues/291). The SAM
spec now bans commas (they clash with the SA tag) and recommends
`{HLA-A*01:01:01:01}:1-100`
[(SAM spec)](https://samtools.github.io/hts-specs/SAMv1.pdf)

### The `*` allele in VCF

An ALT of `*` means "this position is deleted on this haplotype by a deletion
recorded earlier". Sample A has a deletion spanning sample B's SNP:

```
#CHROM  POS  REF   ALT   FORMAT  A    B
chr1    100  ACGT  A     GT      0/1  0/0
chr1    102  G     T,*   GT      0/2  0/1
```

A tool that counts every ALT as a variant counts A's deletion twice, and after
`bcftools norm -m-` the `*` becomes a record of its own, `chr1 102 G *`, that
looks like a variant and isn't. `<*>`, in angle brackets, is unrelated: gVCF's
"any other allele", which GATK writes `<NON_REF>`.
[(VCF spec)](https://samtools.github.io/hts-specs/VCFv4.3.pdf)

### One indel, several VCF records

Adding a `CA` to `TCACACAG` at chr1:100 can be written at any position in the
repeat:

```
chr1    100  T  TCA
chr1    102  A  ACA
chr1    104  A  ACA
```

Matching records on position and alleles calls these different variants.
`bcftools norm` left-aligns them
[(Tan et al. 2015)](https://doi.org/10.1093/bioinformatics/btv112), SPDI and VRS
expand them to the whole repeat
[(VRS)](https://vrs.ga4gh.org/en/stable/conventions/normalization.html), and
vcfeval and hap.py compare the resulting haplotypes instead
[(Krusche et al. 2019)](https://doi.org/10.1038/s41587-019-0054-x)

### Chromosomes too long for BAI and BAM

Wheat chromosomes average 806 Mbp, past BAI/TBI's 2^29 (~536 Mbp) limit, which
is why CSI exists. Axolotl chromosomes reach 3.14 Gbp
[(Smith et al. 2019)](https://genome.cshlp.org/content/29/2/317.long), past the
2^31 limit in BAM and CRAM, so they get bgzipped SAM
[(hts-specs #655)](https://github.com/samtools/hts-specs/issues/655). See also
the [BAM index visualizer](https://cmdcolin.github.io/bam_index_visualizer/)

### CIGAR strings too long for BAM

BAM counts CIGAR operations in 16 bits. An ultra-long read with more than 65,535
of them stores a placeholder `kSmN` CIGAR and puts the real one in a `CG` tag,
so a tool that ignores `CG` sees the read as entirely soft-clipped
[(SAM spec)](https://samtools.github.io/hts-specs/SAMv1.pdf)

### Excel turns genes into dates

Excel turns SEPT2 into 2-Sep and MARCH1 into 1-Mar, in 31% of papers with Excel
gene lists from 2014 to 2020
[(Abeysooriya et al. 2021)](https://doi.org/10.1371/journal.pcbi.1008984). HGNC
renamed them SEPTIN2 and MARCHF1
[(Bruford et al. 2020)](https://doi.org/10.1038/s41588-020-0669-3), so joining
an older table to a current annotation drops those genes.

### R reads a column of T alleles as TRUE

R's `read.table` accepts `T` as TRUE, so an allele column that is all `T` comes
back logical and is written out as `TRUE`. pandas turns the string `nan` into
NaN, and `nan` is a Drosophila gene.
[(R type.convert)](https://stat.ethz.ch/R-manual/R-devel/library/utils/html/type.convert.html)
[(pandas read_csv)](https://pandas.pydata.org/docs/reference/api/pandas.read_csv.html)

## Reference genome quirks

### PAR genes are annotated twice

GENCODE annotates pseudoautosomal genes on both chrX and chrY. In releases 25 to
43 the chrY copy is the chrX ID plus `_PAR_Y`, so stripping the version gives
the same ID twice; from release 44 the copies have unrelated IDs. Either way a
quantifier splits the reads between them.
[(GENCODE)](https://www.gencodegenes.org/pages/faq.html)

### Transcripts with an incomplete CDS

A GENCODE CDS tagged `cds_start_NF` need not start with ATG or on a codon
boundary, so translating from its first base without reading the phase gives the
wrong protein [(GENCODE)](https://www.gencodegenes.org/pages/tags.html)

### Some CDS features are not translated with the standard genetic code

NCBI records that depart from the standard code say so in qualifiers on the
CDS. Human GPX1 (NM_000581.4) has `transl_except=(pos:220..222,aa:Sec)`, an
in-frame `TGA` that is read as selenocysteine instead of a stop. Every CDS in
the human mitochondrial genome (NC_012920.1) has `transl_table=2`, and six also
have `transl_except=(...,aa:TERM)`: the DNA ends in `T` or `TA`, and the stop
codon `TAA` is completed by polyadenylation of the mRNA. The GFF3 version of
the GPX1 record keeps the qualifier as a plain `transl_except` attribute. A tool
that ignores it and translates with the standard code truncates GPX1 after
residue 48 and reads the mitochondrial `TGA` codons, which code for tryptophan,
as stops
[(INSDC feature table)](https://www.insdc.org/submitting-standards/feature-table/)
[(NCBI genetic codes)](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi)

### Protein positions with and without the first methionine

Sickle-cell Glu6Val is p.Glu7Val in HGVS, which counts the initiator methionine
that the mature protein has lost. Proteins that lose a signal peptide are off by
more, so check a paper's numbering before matching its variants to a database
[(HGVS)](https://hgvs-nomenclature.org/)

### GRCh38 has false duplications

About 1.2 Mbp of GRCh38 is falsely duplicated, so reads from genes such as KCNE1
and U2AF1 get MAPQ 0 and variant callers skip them. T2T-CHM13 fixes it, and
FixItFelix and the GIAB reference genomes mask the false copies
[(Aganezov et al. 2022)](https://doi.org/10.1126/science.abl3533)
[(Behera et al. 2023)](https://doi.org/10.1186/s13059-023-02863-7)

### GRCh38 is several different FASTA files

Files called "GRCh38" share coordinates, not sequence. NCBI's analysis sets mask
the chrY PARs and duplicate centromeric arrays and add chrEBV
[(NCBI README)](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/README_analysis_sets.txt).
The full assembly has ALT contigs, which give MAPQ 0 in the MHC to an aligner
that doesn't know about them
[(bwa README-alt)](https://github.com/lh3/bwa/blob/master/README-alt.md). GIAB's
version also masks the false duplications and turns IUPAC letters into N
[(GIAB notes)](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/references/GRCh38/GRCh38_reference_update_to_GIABv3.ipynb).
hg19, b37 and hs37d5 differ the same way
[(Heng Li)](https://lh3.github.io/2017/11/13/which-human-reference-genome-to-use)

### GRCh38 has the minor allele at two million sites

About 70% of GRCh38 is one donor, so at ~2 million sites it carries the rarer
allele [(Ballouz et al. 2019)](https://doi.org/10.1186/s13059-019-1774-4).
There, a sample homozygous for the common allele gets a hom-alt call, and one
homozygous for the minor allele has no VCF record
[(Barbitoff et al. 2018)](https://doi.org/10.1038/gim.2017.168)

### The mitochondrial reference keeps an N for numbering

The rCRS deleted an erroneous base from the 1981 mtDNA sequence but kept an `N`
at position 3107 so later positions wouldn't shift
[(Andrews et al. 1999)](https://doi.org/10.1038/13779). hg19's chrM is a
different sequence, 2 bp longer, so mitochondrial variants differ between hg19
and b37 [(NCBI)](https://www.ncbi.nlm.nih.gov/nuccore/NC_012920)

## Alignment

### XX samples get reads aligned to chrY

Standard human reference genomes include chrY whatever the sample's sex, so an
aligner places some reads from an XX sample on chrY; NA12878 has about 150,000
([docs/chrY.md](docs/chrY.md)). Production pipelines infer sex from coverage
ratios and X-chromosome heterozygosity rather than from whether chrY has any
reads:

- DRAGEN's ploidy estimator compares the coverage of each sex chromosome with
  autosomal coverage, and calls XX when the chrY-to-autosome ratio is under 0.25
  [(DRAGEN)](https://help.dragen.illumina.com/dragen-v4.4/product-guide/dragen-v4.4/dragen-dna-pipeline/ploidy-calling/ploidy-estimator.md)
- gnomAD combines chrX and chrY coverage outside the pseudoautosomal regions,
  normalized to chr20 coverage, with an inbreeding coefficient computed from
  chrX genotypes
  [(gnomAD v3)](https://gnomad.broadinstitute.org/news/2019-10-gnomad-v3-0)
- peddy and `plink --check-sex` use heterozygosity on chrX
  [(peddy)](https://peddy.readthedocs.io/en/latest/output.html)
  [(PLINK)](https://www.cog-genomics.org/plink/1.9/basic_stats#check_sex)

For variant calling, XYalign masks chrY in the reference genome used for XX
samples
[(Webster et al. 2019)](https://academic.oup.com/gigascience/article/8/7/giz074/5530326),
and DeepVariant calls chrX and chrY as haploid in XY samples when given
`--haploid_contigs`
[(DeepVariant)](https://github.com/google/deepvariant/blob/r1.6/docs/deepvariant-haploid-support.md)

### STAR writes MAPQ 255 for uniquely mapped reads

The SAM spec reserves 255 for "unavailable", and STAR writes it for every unique
read. GATK filters MAPQ 255, hence STAR's `--outSAMmapqUnique 60`
[(STAR manual)](https://github.com/alexdobin/STAR/blob/master/doc/STARmanual.pdf)

### Three tags for transcript strand: XS, TS and minimap2's ts

TopHat, HISAT2 and STAR write the transcript strand of a spliced read as `XS:A`,
which Cufflinks and StringTie read. In bwa and bowtie2, `XS:i` is the
second-best alignment score instead. The SAM spec standardized the strand as
`TS:A` in 2020, equivalent to `XS:A`. minimap2 writes `ts:A` relative to the
read instead, so on a reverse-strand alignment it is the opposite of `TS:A`
[(SAM tags)](https://samtools.github.io/hts-specs/SAMtags.pdf)
[(minimap2 format.c)](https://github.com/lh3/minimap2/blob/master/format.c)

### Unmapped reads with a position and a CIGAR

BWA flags a read that aligns across the junction between two concatenated
chromosomes as unmapped but leaves its position and CIGAR. The SAM spec also
gives unmapped reads their mate's position. A tool that counts records with a
position as aligned, without checking flag 0x4, counts both
[(SAM spec)](https://samtools.github.io/hts-specs/SAMv1.pdf)

### Only the primary record is sure to hold the whole read

The SAM spec recommends setting SEQ and QUAL of secondary alignments to `*` to
save space, and minimap2 does so unless given `--secondary-seq`. bwa-mem and
minimap2 also hard-clip supplementary alignments by default, so those records
keep only the part of the read that aligned; `-Y` switches to soft clipping. A
tool that takes the read sequence from a non-primary record gets `*` or a
fragment [(SAM spec)](https://samtools.github.io/hts-specs/SAMv1.pdf)
[(minimap2)](https://lh3.github.io/minimap2/minimap2.html)
[(bwa)](https://github.com/lh3/bwa/blob/master/bwa.1)
[(SV and SAM post)](https://cmdcolin.github.io/posts/2022-02-06-sv-sam/#what-are-secondary-alignmentsmulti-mappers)

### TLEN has no agreed definition

The SAM spec says there has been "no clear consensus on the definitions of the
template mapped start and end", so TLEN, the template length used as the insert
size of a read pair, is implementation-defined. Early versions of the spec
measured it from 5′ end to 5′ end and later ones from the leftmost to the
rightmost aligned base, so insert sizes from different tools are not directly
comparable [(SAM spec)](https://samtools.github.io/hts-specs/SAMv1.pdf)
[(SV and SAM post)](https://cmdcolin.github.io/posts/2022-02-06-sv-sam/#caveat-about-tlen)

### The SA tag grows with the square of the number of pieces

Each record of a split (chimeric) alignment carries an SA tag listing every
other piece, so a read split into n pieces stores n(n−1) SA entries across its
records. Long contigs or assembled chromosomes aligned to a reference genome can
split many times, and their SA tags grow quadratically
[(SAM tags spec)](https://samtools.github.io/hts-specs/SAMtags.pdf)
[(SV and SAM post)](https://cmdcolin.github.io/posts/2022-02-06-sv-sam/#what-is-the-sa-tag)

## Sequencers

### FASTQ records are not always four lines

Nearly every tool, and every `split -l` or `head -n` one-liner, treats a FASTQ
record as four lines. The format allows the sequence and the qualities to be
wrapped over several lines, and some older tools write them that way. Because
`@` and `+` are valid quality characters, a wrapped record can only be read by
counting quality characters until they match the sequence length, which is
what Biopython does
[(Cock et al. 2010)](https://doi.org/10.1093/nar/gkp1137). A line-counting
parser or splitter on wrapped input cuts records in the wrong place. Splitting
on lines that start with `@` fails for the same reason. A footnote from the
past: Illumina 1.3 to 1.7 files use Phred plus 64 instead of plus 33, so the
offset had to be guessed from the characters.

## See also

- [oddgenes](https://github.com/cmdcolin/oddgenes): biology that breaks the
  assumptions built into bioinformatics software
- [oddbiology](https://github.com/cmdcolin/oddbiology): weird biology in general

## Send PRs for more things!
