# oddbioinformatics

Quirks in bioinformatics data, file formats and reference genomes that trip up
genome browsers, annotation pipelines, aligners and variant callers

Figures keep the licenses of their original sources; the text is CC0

## File formats

### 0-based vs 1-based coordinates

- 0-based, half-open: BED, BAM, BCF, 2bit, and the htslib/pysam APIs
- 1-based, closed: GFF3, GTF, SAM, VCF, wig, and the locstrings people type into
  genome browsers

![The same four bases as BED 2-6 and as GFF 3-6](img/coordinates.svg)

One feature is `chr1 100 200` in BED and `chr1 101 200` in GFF. samtools uses
both at once: 1-based region strings on its command line, a 0-based C API
underneath. Bioconductor's GRanges is 1-based, so rtracklayer's import() quietly
adds 1 to every BED start, and logic ported between R and Python comes out off
by one. AGC, the archive format OpenHGL ships in, is 0-based and closed:
`ctg:0-99` is the first 100 bases.

[(UCSC blog)](https://genome-blog.gi.ucsc.edu/blog/2016/12/12/the-ucsc-genome-browser-coordinate-counting-systems/)
[(rtracklayer)](https://bioconductor.org/packages/release/bioc/html/rtracklayer.html)
[(OpenHGL)](https://github.com/lh3/OpenHGL)

### chr1 or 1, chrM or MT

UCSC says `chr1`, Ensembl and b37 say `1`, RefSeq says `NC_000001.11`, and the
mitochondrion is `chrM` or `MT`. Intersecting a `chr1` BED with a `1` BAM
usually finds zero overlaps and reports no error.
[(Conversion tables)](https://github.com/dpryan79/ChromosomeMappings)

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

Its manual calls the default the exception, and the fly parameter file's comment
describes the option backwards.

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

### rs SNP identifiers occurring in multiple places

dbSNP places a variant by aligning its flanking sequence, so an rs ID in a
repeat or duplicated gene can map to several positions
[(Biostars)](https://www.biostars.org/p/2323/)

### Weird characters in FASTA sequence names

The Broad's hg38 FASTA has HLA contigs named like `HLA-A*01:01:01:01`, whose
colons clash with region strings like `chr1:1-100`. A survey of real reference
names found 1,577 with `:`, 496 with `,` and over a million with `|`
[(hts-specs #291)](https://github.com/samtools/hts-specs/issues/291). The SAM
spec now bans commas (they clash with the SA tag) and recommends
`{HLA-A*01:01:01:01}:1-100`
[(SAM spec)](https://samtools.github.io/hts-specs/SAMv1.pdf)

### Lowercase bases in reference FASTA mark repeats

UCSC and Ensembl FASTAs write repeats in lowercase, about half the human genome.
Uppercasing the input discards that annotation, and treating lowercase as masked
skips those bases [(UCSC FAQ)](https://genome.ucsc.edu/FAQ/FAQdownloads.html)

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

### RefSeq and Ensembl disagree about transcripts

A gene can have different exons in RefSeq and Ensembl, so a variant can be
missense in one and intronic in the other, and RefSeq transcripts can differ in
sequence from the genome. MANE Select is the one transcript per gene they agree
on [(Morales et al. 2022)](https://www.nature.com/articles/s41586-022-04558-8)

### Transcripts with an incomplete CDS

A GENCODE CDS tagged `cds_start_NF` need not start with ATG or on a codon
boundary, so translating from its first base without reading the phase gives the
wrong protein [(GENCODE)](https://www.gencodegenes.org/pages/tags.html)

### Protein positions with and without the first methionine

Sickle-cell Glu6Val is p.Glu7Val in HGVS, which counts the initiator methionine
that the mature protein has lost. Proteins that lose a signal peptide are off by
more, so check a paper's numbering before matching its variants to a database
[(HGVS)](https://hgvs-nomenclature.org/)

### GRCh38 has false duplications

About 1.2 Mbp of GRCh38 is falsely duplicated, so reads from genes such as KCNE1
and U2AF1 get MAPQ 0 and variant callers skip them. T2T-CHM13 fixes it, and
FixItFelix and the GIAB references mask the false copies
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
There, a person with two common alleles gets a hom-alt call, and a person with
two rare, possibly pathogenic, alleles has no VCF record at all
[(Barbitoff et al. 2018)](https://doi.org/10.1038/gim.2017.168)

### T2T-CHM13's chrY comes from a different person

CHM13 has no Y, so the chrY in T2T-CHM13v2.0 comes from HG002, an unrelated man.
HG002 is also an HPRC sample, so a collection with both, such as OpenHGL, counts
the same Y as two haplotypes [(OpenHGL)](https://github.com/lh3/OpenHGL)
[(Rhie et al. 2023)](https://doi.org/10.1038/s41586-023-06457-y)

### Reference assemblies inherit cell-line artifacts

HPRC assemblies come from cell lines grown for years, and its release 2 notes
list EBV joined onto chr14q in HG02738, probable partial loss of Y in HG02145, a
possible culture translocation in NA18612 and a suspect chrX inversion in
HG00272
[(HPRC)](https://github.com/human-pangenomics/hprc_intermediate_assembly/blob/main/data_tables/sample/noteworthy_samples.md)

### The mitochondrial reference keeps an N for numbering

The rCRS deleted an erroneous base from the 1981 mtDNA sequence but kept an `N`
at position 3107 so later positions wouldn't shift
[(Andrews et al. 1999)](https://doi.org/10.1038/13779). hg19's chrM is a
different sequence, 2 bp longer, so mitochondrial variants differ between hg19
and b37 [(NCBI)](https://www.ncbi.nlm.nih.gov/nuccore/NC_012920)

## Alignment

### XX genomes from consumer sequencing have reads on chrY

People who buy consumer whole-genome sequencing get a BAM file and open it in a
genome browser, and an XX customer finds hundreds of thousands of reads on chrY.
NA12878, an XX female, has 14% as many chrY reads as an XY sample. They come
from sequence chrY shares with the rest of the genome, and they don't mean she
has a Y. Depth across the male-specific region does tell XX from XY.
[docs/chrY.md](docs/chrY.md) has the numbers
[(Webster et al. 2019)](https://academic.oup.com/gigascience/article/8/7/giz074/5530326)

### STAR writes MAPQ 255, "unavailable", for its best reads

The SAM spec reserves 255 for "unavailable", and STAR writes it for every unique
read. GATK filters MAPQ 255, hence STAR's `--outSAMmapqUnique 60`
[(STAR manual)](https://github.com/alexdobin/STAR/blob/master/doc/STARmanual.pdf)

### XS is an alignment score in bwa and a strand in HISAT2

In bwa and bowtie2, `XS:i` is the second-best alignment score. In TopHat, HISAT2
and STAR, `XS:A` is the transcript strand of a spliced read, which Cufflinks and
StringTie rely on
[(HISAT2 manual)](https://daehwankimlab.github.io/hisat2/manual/)

### Unmapped reads with a position and a CIGAR

BWA flags a read that aligns across the junction between two concatenated
chromosomes as unmapped but leaves its position and CIGAR. The SAM spec also
gives unmapped reads their mate's position. A tool that counts records with a
position as aligned, without checking flag 0x4, counts both
[(SAM spec)](https://samtools.github.io/hts-specs/SAMv1.pdf)

## Sequencers

### FASTQ has two quality offsets

Quality characters are Phred plus 33, or plus 64 in Illumina 1.3 to 1.7, and the
offset has to be guessed from the characters. `@` is a valid Phred+33 quality,
so a parser that splits records on lines starting with `@` breaks
[(Cock et al. 2010)](https://doi.org/10.1093/nar/gkp1137)

### Poly-G tails on two-color sequencers

NextSeq and NovaSeq call a cycle with no signal as G, so reads that run past a
short insert end in a run of G's
[(fastp)](https://github.com/OpenGene/fastp#polyg-tail-trimming)

## See also

- [oddgenes](https://github.com/cmdcolin/oddgenes): biology that breaks the
  assumptions built into bioinformatics software
- [oddbiology](https://github.com/cmdcolin/oddbiology): weird biology in general

## Send PRs for more things!
