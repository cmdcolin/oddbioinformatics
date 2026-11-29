# oddbioinformatics

A list of quirks in bioinformatics data, file formats and reference genomes that
trip up genome browsers, annotation pipelines, aligners and variant callers

See also [oddgenes](https://github.com/cmdcolin/oddgenes/) for biology that
breaks the assumptions built into bioinformatics software, and
[oddbiology](https://github.com/cmdcolin/oddbiology/) for more weird bio

Figures are reproduced from their original sources with attribution and keep
their original licenses; the text of this repo is CC0

## File formats

### 0-based vs 1-based coordinates

Half the formats in bioinformatics count positions from 0 and half count from 1,
and they also disagree about whether the end coordinate belongs to the feature.

- 0-based, half-open: BED, BAM, BCF, 2bit, and the htslib/pysam APIs
- 1-based, closed: GFF3, GTF, SAM, VCF, wig, and the locstrings people type into
  genome browsers

![The same four bases as BED 2-6 and as GFF 3-6](img/coordinates.svg)

The same feature is `chr1 100 200` in BED and `chr1 101 200` in GFF. Half-open
arithmetic is the nicer one to compute with — length is just end - start, and
abutting features share a number — but write it out as though it were 1-based
and every start shifts by one, an error small enough to survive review and large
enough to change a codon. samtools hands you both conventions at once: the
region strings on its command line are 1-based and closed, while the C API
underneath is 0-based and half-open.

[(UCSC Genome Browser blog)](https://genome-blog.gi.ucsc.edu/blog/2016/12/12/the-ucsc-genome-browser-coordinate-counting-systems/)

R makes it funnier. R indexes vectors from 1, so Bioconductor's GRanges is
1-based closed throughout and lines up with GFF rather than BED. rtracklayer's
import() quietly adds 1 to every BED start and export() takes it back off again,
so the conversion is invisible right until you combine an imported GRanges with
coordinates you parsed yourself. Python, indexing from 0 and slicing half-open,
agrees with BED instead — so the same logic ported between the two languages
ends up off by one in whichever direction nobody checked.

[(rtracklayer)](https://bioconductor.org/packages/release/bioc/html/rtracklayer.html)

### chr1 or 1, chrM or MT

The same chromosome has a different name in each source: UCSC calls it `chr1`,
Ensembl and the GRCh37 "b37" reference call it `1`, and NCBI RefSeq calls it
`NC_000001.11`. The mitochondrion is `chrM` at UCSC and `MT` at Ensembl. A tool
that intersects a `chr1` BED file with a `1` BAM file finds no overlaps and
usually reports zero results with no error.

Tables for converting between the naming schemes
[(Devon Ryan)](https://github.com/dpryan79/ChromosomeMappings)

### GFF phase is not reading frame

Column 8 of a GFF3 CDS line is the phase: the number of bases to skip at the
start of that CDS segment to reach the first complete codon. Phase 0 means the
segment starts on the first base of a codon, phase 1 means one base is left over
from the previous codon, and phase 2 means two are.

"Frame" in other tools often means the opposite count, the position of the
segment's first base inside its codon. The two agree at 0 and swap 1 and 2, so a
converter that copies the number across shifts the translation of every exon
whose value is not 0.

[(GFF3 spec)](https://github.com/the-sequence-ontology/specifications/blob/master/gff3.md)

### Non-ACGT letters in fasta files

The human genome as distributed by NCBI contains IUPAC ambiguity codes beyond
ACGTN [(Paul Stothard)](https://www.bioinformatics.org/sms/iupac.html)

Here is the incidence of non-ACGTN IUPAC letters in the entire human genome
GRCh38.p14 from
[(NCBI RefSeq)](https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/annotation/GRCh38_latest/refseq_identifiers/GRCh38_latest_genomic.fna.gz)
(same for the "analysis set" files in
[(NCBI FTP)](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/))

```
{
  'B' => 2,
  'K' => 8,
  'Y' => 36,
  'M' => 8,
  'R' => 29,
  'W' => 15,
  'S' => 5
};
```

Did you expect that in your bioinformatics software? Note that the mouse genome
(GRCm38.p5) as far as I could tell does not contain any non-ACGT IUPAC letters

See [count_fasta_letters.pl](count_fasta_letters.pl) for a script to count this.
The UCSC hg38.fa.gz does not have any non-ACGTN letters.

### rs SNP identifiers occurring in multiple places

dbSNP places a variant on the genome by aligning the sequence around it. When
that sequence matches more than one place, as in a repeat or a duplicated gene,
one rs ID maps to several positions
[(Biostars)](https://www.biostars.org/p/2323/)

### Weird characters in FASTA sequence names

In response to hg38 including a colon in sequence names, which conflicts with
commonly used representation of a range as chr1:1-100 for example (note:
SAMv1.pdf contains a regex to help resolve this), people analyzed meta-character
frequencies in sequence names
[(hts-specs #291)](https://github.com/samtools/hts-specs/issues/291)

```
ENA
#   16927
*   1
,   231
-   122563947
.   521540419
/   236951
\   0
:   30181
;   72892
=   186611
@   3713
|   949

Reference sequences
 # 203
 % 203
 * 525
 + 1
 , 496
 - 154226
 . 1826561
 : 1577
 = 26
 _ 4961932
 | 1098333
```

The SAM specification now forbids commas, backslashes, quotes and brackets in
reference names. Commas clash with the supplementary alignment tag (SA), which
is itself comma separated. For names with colons, the specification recommends
wrapping the name in curly braces in a region string, as in
`{HLA-A*01:01:01:01}:1-100`
[(SAM spec)](https://samtools.github.io/hts-specs/SAMv1.pdf)

### Lowercase means repeat

UCSC and Ensembl reference FASTA files are soft-masked: bases that RepeatMasker
and Tandem Repeats Finder flag are written in lowercase, about half the human
genome. A tool that uppercases its input discards the repeat annotation without
a warning, and a tool that treats lowercase as masked skips those bases
[(UCSC FAQ)](https://genome.ucsc.edu/FAQ/FAQdownloads.html)

### The `*` allele in VCF

An ALT allele of `*` is not a base and not a variant of its own. It means "on
this haplotype, this position does not exist, because a deletion recorded
earlier in the file removed it". It appears in multi-sample VCFs when one
sample's deletion spans another sample's SNP.

Sample A is heterozygous for a 3 bp deletion of chr1:101-103, and sample B is
heterozygous for a G>T SNP at chr1:102, inside that deletion:

```
#CHROM  POS  REF   ALT   FORMAT  A    B
chr1    100  ACGT  A     GT      0/1  0/0
chr1    102  G     T,*   GT      0/2  0/1
```

Read sample A's `0/2` at position 102 as: one copy of chromosome 1 has the
reference G here, and on the other copy position 102 is gone, deleted by the
variant at position 100. Before `*` existed, A's genotype at 102 had to be
written `0/0`, which claims two copies of G, or `./.`, which throws away the
fact that one copy was confidently called.

The deletion is described once, at position 100. The `*` at 102 points back at
it, so a tool that counts every ALT allele as a variant counts sample A's
deletion twice, and an allele frequency computed for `*` repeats the deletion's.
A parser that expects ALT to be bases fails on it, and an annotation tool has no
consequence to report for it. Split the multiallelic record with
`bcftools norm -m-` and the `*` becomes a separate record, `chr1 102 G *`, which
looks like a variant and is not one.

`<*>`, with angle brackets, is a different allele: a symbolic allele meaning
"any alternate allele not listed", which gVCF records use to hold the likelihood
of the reference against everything else. GATK writes it as `<NON_REF>`.

[(VCF spec)](https://samtools.github.io/hts-specs/VCFv4.3.pdf)

### Humongous chromosomes

Chromosomes keep outgrowing the formats built to hold them. Wheat chromosomes
average 806Mbp, past the 2^29-1 (~536Mbp) ceiling that the BAI/TBI binning
strategy imposes, which is why the CSI index format exists.

The axolotl goes further: individual chromosomes of 3.14 Gbp
[(Smith et al. 2019)](https://genome.cshlp.org/content/29/2/317.long) (2019),
almost the size of the whole human genome, and past the 2^31-1 (~2.15Gbp) limit
on chromosome length in BAM and CRAM, so bgzip/tabix SAM gets used instead
(discussion
[(hts-specs #655)](https://github.com/samtools/hts-specs/issues/655))

Bonus: I made a web tool to visualize BAI files and show how the binning index
works [(BAM index visualizer)](https://cmdcolin.github.io/bam_index_visualizer/)

### Humongous CIGAR strings

BAM holds the number of CIGAR operations in 16 bits, so an alignment with more
than 65,535 of them, which ultra-long reads can reach, cannot store its CIGAR in
the CIGAR field. Instead the record holds a placeholder CIGAR of the form `kSmN`
(k = read length, m = reference span) and the real one goes in a `CG:B,I` tag. A
tool that ignores `CG` sees every such read as entirely soft-clipped. CRAM
stores alignments as a list of differences from the reference, so it needs no
such workaround.

[(SAM spec)](https://samtools.github.io/hts-specs/SAMv1.pdf)

## Reference genome quirks

### PAR genes are annotated twice

The pseudoautosomal regions are the same sequence on chrX and chrY (see sex
chromosomes), and GENCODE annotates the genes in them on both. In releases 25 to
43 the chrY copy has the chrX gene ID with `_PAR_Y` appended, so a script that
strips everything after the dot to remove the version number gets the same gene
ID twice. From release 44 the chrY copies have separate IDs, so one gene has two
unrelated IDs. In both cases a quantifier given both copies splits the reads
between them.

[(GENCODE)](https://www.gencodegenes.org/pages/faq.html)

### RefSeq and Ensembl disagree about transcripts

RefSeq and Ensembl annotate the same genes independently, so the same gene can
have different transcripts, different exon boundaries and a different
"canonical" transcript in each. A variant can be missense in one annotation and
intronic in the other. Some RefSeq transcripts also differ in sequence from the
reference genome, because RefSeq transcripts are built from mRNA sequences and
not from the assembly.

MANE Select fixes this for human protein-coding genes: one transcript per gene
that is identical in RefSeq and Ensembl and matches GRCh38 exactly
[(Morales et al. 2022)](https://www.nature.com/articles/s41586-022-04558-8)

### Transcripts with an incomplete CDS

Some annotated transcripts are known to be partial. GENCODE marks them with the
tags `cds_start_NF` and `cds_end_NF` ("not found"), with `mRNA_start_NF` and
`mRNA_end_NF` for the transcript ends. A CDS tagged `cds_start_NF` need not
begin with ATG or at the start of a codon, so translating it from its first base
gives the wrong protein unless the tool reads the phase column (see GFF phase).

[(GENCODE)](https://www.gencodegenes.org/pages/tags.html)

### GRCh38 has false duplications

GRCh38 contains about 1.2 Mbp of falsely duplicated sequence, including regions
on chr21. Reads from a real single-copy gene split between the true copy and the
false one, both get MAPQ 0, and variant callers skip the gene; medically
relevant genes such as KCNE1 and U2AF1 are affected. T2T-CHM13 fixes this, and
for GRCh38 the FixItFelix reference masks the false copies while keeping the
coordinates

[(Aganezov et al. 2022)](https://doi.org/10.1126/science.abl3533)
[(Behera et al. 2023)](https://doi.org/10.1186/s13059-023-02863-7)

### The mitochondrial reference keeps an N for numbering

The revised Cambridge Reference Sequence (rCRS) for human mtDNA corrected an
extra base in the 1981 original, but deleting it would have shifted every
position after it, so the rCRS keeps an `N` at position 3107 as a placeholder
[(Andrews et al. 1999)](https://doi.org/10.1038/13779)

UCSC hg19 did not use the rCRS at all. Its chrM is an older sequence, NC_001807,
16,571 bp against the rCRS's 16,569, so mitochondrial coordinates and variants
differ between hg19 and GRCh37/b37 even though their nuclear chromosomes match.
hg38 switched chrM to the rCRS
[(NCBI)](https://www.ncbi.nlm.nih.gov/nuccore/NC_012920)

## Alignment

### XX samples have hundreds of thousands of reads on chrY

An XX genome aligned to GRCh38 has reads on chrY, because chrY shares sequence
with the rest of the genome: the pseudoautosomal regions are identical on chrX
and chrY, the X-transposed region is ~99% identical to Xq21, and satellite
arrays resemble arrays on other chromosomes. NA12878, a karyotypically XX
female, has 14% as many chrY reads as an XY sample. To tell XX from XY, measure
depth across the male-specific region instead of counting reads.
[docs/chrY.md](docs/chrY.md) has the numbers, figures and commands

[(Webster et al. 2019)](https://academic.oup.com/gigascience/article/8/7/giz074/5530326)

[(Heng Li)](https://lh3.github.io/2017/11/13/which-human-reference-genome-to-use)

## See also

- [oddgenes](https://github.com/cmdcolin/oddgenes): biology that breaks the
  assumptions built into bioinformatics software
- [oddbiology](https://github.com/cmdcolin/oddbiology): weird biology in general

## Send PRs for more things!
