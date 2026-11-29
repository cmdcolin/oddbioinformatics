# oddbioinformatics

A list of quirks in bioinformatics data, file formats and reference genomes that
trip up genome browsers, annotation pipelines, aligners and variant callers

This document was split off from
[oddgenes](https://github.com/cmdcolin/oddgenes/). See that document for
interesting genome related things that could break the assumptions built into
bioinformatics software, and
[oddbiology](https://github.com/cmdcolin/oddbiology/) for more general weird bio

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

Some tools mix the two halves. AGC, the compressed archive format used to
distribute collections of human assemblies such as OpenHGL, takes region strings
that are 0-based and closed, so `ctg:0-99` is the first 100 bases. The same
region is `ctg:1-100` for `samtools faidx` and `ctg 0 100` in BED.

[(OpenHGL)](https://github.com/lh3/OpenHGL)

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

### GTF leaves the stop codon out of the CDS, except when it doesn't

In GFF3 the stop codon is part of the CDS feature, and in GTF it is not. The GTF
2.2 spec says so directly: "Unlike Genbank annotation, the stop codon is not
included in the CDS for the terminal exon." It also excludes the stop codon from
the `3UTR` feature, so in GTF those three bases belong to neither the coding
sequence nor the UTR, and get a `stop_codon` line of their own.

The last CDS segment of OR4F5 (ENST00000641515, NM_001005484) on GRCh38, whose
stop codon is chr1:70006-70008, as written by each source:

```
GTF   GENCODE v47              CDS  69037  70005
GTF   Ensembl 113              CDS  69037  70005
GTF   RefSeq                   CDS  69037  70005
GTF   UCSC hg38.ncbiRefSeq     CDS  69037  70005
GTF   gffread 0.12.7 -T        CDS  69037  70008
GFF3  GENCODE v47              CDS  69037  70008
GFF3  Ensembl 113              CDS  69037  70008
GFF3  RefSeq                   CDS  69037  70008
GFF3  gffread 0.12.7           CDS  69037  70008
```

The databases follow both conventions, so a converter that copies CDS
coordinates from one format to the other makes every CDS three bases too long or
too short, and on the minus strand the difference is in the start coordinate
instead of the end.

gffread is the odd row. It merges the stop codon into the CDS when it reads a
GTF and keeps it there when it writes one, so even a compliant GTF passed
through `gffread -T` comes out with a CDS that ends at 70008 and no `stop_codon`
line.

AUGUSTUS, which writes GTF unless asked for GFF3, also includes the stop codon
by default, and unlike gffread it still writes the `stop_codon` line, so the two
features overlap. AUGUSTUS 3.5.0 on its own example sequence with
`--species=human`:

```
default                           CDS         6494  6903
                                  stop_codon  6901  6903
--stopCodonExcludedFromCDS=true   CDS         6494  6900
                                  stop_codon  6901  6903
```

The option is false in the source and in the human, fly and arabidopsis
parameter files, and the documentation disagrees with itself about what that
means: the manual says "The CDS excludes the stop codon (unless
stopCodonExcludedFromCDS=false)", describing the default as the exception, and
the comment in the fly parameter file says to "make this 'true' if the CDS
includes the stop codon", which is the reverse of what the option does. Whether
the CDS in a given GTF includes the stop codon depends on the program that wrote
it.

[(GTF2.2 spec)](http://mblab.wustl.edu/GTF22.html)
[(GFF3 spec)](https://github.com/the-sequence-ontology/specifications/blob/master/gff3.md)
[(AUGUSTUS source)](https://github.com/Gaius-Augustus/Augustus/blob/master/src/gene.cc)
[(AUGUSTUS manual)](https://github.com/Gaius-Augustus/Augustus/blob/master/docs/RUNNING-AUGUSTUS.md)

### Minus-strand coordinates in PSL and MAF

UCSC's alignment formats count some minus-strand positions from the far end of
the sequence. In a PSL line on the `-` strand, qStart and qEnd are positions on
the forward strand of the query, but the block starts in qStarts are positions
on the reverse complement, so a block's forward-strand start is qSize -
(qStarts[i] + blockSizes[i]). In MAF, the start of a row on the `-` strand
counts from the end of the source sequence, so the forward-strand start is
srcSize - start - size. A parser that reads every number as a forward-strand
position puts minus-strand blocks at their mirror image on the sequence.

[(UCSC formats)](https://genome.ucsc.edu/FAQ/FAQformat.html)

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

Widely used hg38 FASTAs, such as the Broad's `Homo_sapiens_assembly38.fasta`,
include HLA allele contigs named like `HLA-A*01:01:01:01`. The colons clash with
region strings such as `chr1:1-100`, and the VCF spec at the time banned colons
in contig names outright, to keep breakend notation parseable
[(hts-specs #258)](https://github.com/samtools/hts-specs/issues/258). In
response, people counted the punctuation that appears in real sequence names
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

### One indel, several VCF records

An indel inside a repeat can be written at any position in the repeat. With
`TCACACAG` at chr1:100-107, inserting one more `CA` gives `TCACACACAG`, and each
of these records describes that insertion:

```
chr1    100  T  TCA
chr1    102  A  ACA
chr1    104  A  ACA
chr1    106  A  ACA
```

Two callers, or one caller run on two samples, can write the same insertion at
different positions, and a comparison that matches records on position and
alleles reports two different variants. There are three kinds of fix:

- **Left-align and trim.** `bcftools norm -f ref.fa` and `vt normalize` shift
  each indel to the leftmost position in the repeat and trim alleles to the
  shortest form, here the record at 100. `bcftools norm -m-` also splits
  multiallelic records, so that each ALT can be matched on its own
  [(Tan et al. 2015)](https://doi.org/10.1093/bioinformatics/btv112)
- **Expand to the whole repeat.** NCBI's SPDI and GA4GH's VRS use "fully
  justified" normalization, which writes the variant as a replacement of the
  entire ambiguous region (`CACACA` becoming `CACACACA`), so no position is
  chosen arbitrarily
  [(Holmes et al. 2020)](https://doi.org/10.1093/bioinformatics/btz856)
  [(VRS)](https://vrs.ga4gh.org/en/stable/conventions/normalization.html)
- **Compare haplotypes.** Normalization cannot merge a variant that one caller
  writes as a single complex record and another as several nearby SNPs and
  indels. RTG vcfeval and hap.py apply each file's variants to the reference and
  compare the resulting haplotype sequences, which is how GIAB benchmarks are
  scored [(Krusche et al. 2019)](https://doi.org/10.1038/s41587-019-0054-x)

### Humongous chromosomes

Chromosomes keep outgrowing the formats built to hold them. Wheat chromosomes
average 806Mbp, past the 2^29-1 (~536Mbp) ceiling that the BAI/TBI binning
strategy imposes, which is why the CSI index format exists.

The axolotl goes further: individual chromosomes of 3.14 Gbp
[(Smith et al. 2019)](https://genome.cshlp.org/content/29/2/317.long), almost
the size of the whole human genome, and past the 2^31-1 (~2.15Gbp) limit on
chromosome length in BAM and CRAM, so bgzip/tabix SAM gets used instead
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

### Excel turns genes into dates

Excel converts gene symbols that look like dates when it opens a file, so SEPT2
becomes 2-Sep and MARCH1 becomes 1-Mar, and it converts RIKEN clone IDs such as
2310009E13 into numbers in scientific notation. A scan of supplementary files
found the errors in about a fifth of papers with Excel gene lists
[(Ziemann et al. 2016)](https://doi.org/10.1186/s13059-016-1044-7), and a
follow-up found them in 31% of such papers from 2014 to 2020
[(Abeysooriya et al. 2021)](https://doi.org/10.1371/journal.pcbi.1008984).

In 2020 HGNC renamed the affected genes, so SEPT1 is now SEPTIN1 and MARCH1 is
MARCHF1 [(Bruford et al. 2020)](https://doi.org/10.1038/s41588-020-0669-3).
Datasets and annotations from before the rename still use the old symbols, so a
join between an old table and a current annotation drops those genes.

### R reads a column of T alleles as TRUE

R's `read.table` and `read.csv` guess the type of each column, and they accept
`T` and `F` as spellings of TRUE and FALSE. An allele column in which every row
is `T`, which is common in a small or filtered table, comes back as a logical
column of TRUE, and writing the table out again prints `TRUE` where the thymines
were. Passing `colClasses = "character"` prevents it.

pandas does the same thing with missing values: `read_csv` turns the strings
`NA`, `nan` and `NULL` into NaN, and `nan` (nanchung) is a Drosophila gene
symbol, so that gene loses its name on the way in unless the call passes
`keep_default_na=False`.

[(R type.convert)](https://stat.ethz.ch/R-manual/R-devel/library/utils/html/type.convert.html)
[(pandas read_csv)](https://pandas.pydata.org/docs/reference/api/pandas.read_csv.html)

## Reference genome quirks

### PAR genes are annotated twice

The pseudoautosomal regions are the same sequence on chrX and chrY (see XX
samples have reads on chrY), and GENCODE annotates the genes in them on both. In
releases 25 to 43 the chrY copy has the chrX gene ID with `_PAR_Y` appended, so
a script that strips everything after the dot to remove the version number gets
the same gene ID twice. From release 44 the chrY copies have separate IDs, so
one gene has two unrelated IDs. In both cases a quantifier given both copies
splits the reads between them.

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

### Protein positions with and without the first methionine

The sickle-cell mutation is known as Glu6Val, but its HGVS name is p.Glu7Val
(HBB c.20A>T). The older name counts from the first residue of the mature
protein, and the cell removes the initiator methionine from β-globin after
translation. HGVS counts from the initiator methionine, so every residue number
in the older literature for HBB is one lower. Proteins that lose a signal
peptide have the same offset with a larger number, so check which numbering a
paper used before matching its variants to a database.

[(HGVS)](https://hgvs-nomenclature.org/)

### GRCh38 has false duplications

GRCh38 contains about 1.2 Mbp of falsely duplicated sequence, including regions
on chr21. Reads from a real single-copy gene split between the true copy and the
false one, both get MAPQ 0, and variant callers skip the gene; medically
relevant genes such as KCNE1 and U2AF1 are affected. T2T-CHM13 fixes this, and
for GRCh38 the FixItFelix and GIAB references mask the false copies while
keeping the coordinates (see GRCh38 is several different FASTA files)

[(Aganezov et al. 2022)](https://doi.org/10.1126/science.abl3533)
[(Behera et al. 2023)](https://doi.org/10.1186/s13059-023-02863-7)

### GRCh38 is several different FASTA files

The FASTA files distributed as "GRCh38" share coordinates but not sequence.
NCBI's analysis sets, the usual choice for alignment, replace the chrY PARs and
duplicate copies of centromeric arrays on chr5, 14, 19, 21 and 22 with N, so
reads from those regions align to one copy instead of two, and they add an
Epstein-Barr virus contig, chrEBV, to collect reads from the virus used to
immortalize lymphoblastoid cell lines
[(NCBI README)](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/README_analysis_sets.txt).
The full assembly instead includes ALT contigs, alternate haplotypes of regions
such as the MHC, and an aligner that does not know which contigs are ALTs gives
every read in those regions MAPQ 0, because it matches the chromosome and the
ALT equally well
[(bwa README-alt)](https://github.com/lh3/bwa/blob/master/README-alt.md).

Genome in a Bottle's GRCh38,
`GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta.gz`,
goes further: it also replaces the false duplications above with N, adds decoys
for MAP2K3, KMT2C and KCNJ18, and turns the non-ACGTN letters (see Non-ACGT
letters) into N, while keeping GRCh38 coordinates
[(GIAB notes)](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/references/GRCh38/GRCh38_reference_update_to_GIABv3.ipynb).
GRCh37 has the same problem: UCSC hg19, b37 and hs37d5 differ in chromosome
names, chrM (see mitochondrial reference), decoys and EBV
[(Heng Li)](https://lh3.github.io/2017/11/13/which-human-reference-genome-to-use).

### The reference carries the minor allele at two million sites

The human reference is mostly one random person: about 70% of it comes from a
single donor, RP11, so at around two million sites in the 1000 Genomes data the
reference base is the less common allele
[(Ballouz et al. 2019)](https://doi.org/10.1186/s13059-019-1774-4).

A VCF lists differences from the reference, so at these sites its meaning runs
backwards. A person homozygous for the common allele gets a homozygous alternate
call, and a person with two copies of the rare allele, which may be the
pathogenic one, matches the reference and has no record at all. A clinical
pipeline that reads only variant records misses those genotypes, and annotation
tools have been built to add the reference-minor sites back
[(Barbitoff et al. 2018)](https://doi.org/10.1038/gim.2017.168).

Replacing each minor allele with the major allele gives a consensus reference.
In Ballouz et al.'s test it reduced the homozygous variants called per genome
from about 1.5 million to about 0.5 million, and a pan-human consensus reference
reduced RNA-seq mapping errors for every individual tested
[(Kaminow et al. 2022)](https://doi.org/10.1101/gr.275613.121).

### T2T-CHM13 is two people

CHM13 is a cell line from a complete hydatidiform mole, a conception that
carries two copies of one sperm's genome, which made it nearly homozygous and
easy to assemble. That sperm carried an X, so the cell line has no Y chromosome.
The chrY in T2T-CHM13v2.0 was assembled from HG002, an unrelated man from the
Genome in a Bottle Ashkenazi trio, so the first complete human genome is the
autosomes and X of one individual plus the Y of another. HG002 is also one of
the Human Pangenome Reference Consortium samples, so a collection that includes
both CHM13 and the HPRC assemblies, such as OpenHGL, has the same Y twice and
counts it as two haplotypes [(OpenHGL)](https://github.com/lh3/OpenHGL).

[(Nurk et al. 2022)](https://doi.org/10.1126/science.abj6987)
[(Rhie et al. 2023)](https://doi.org/10.1038/s41586-023-06457-y)

### Reference assemblies inherit cell-line artifacts

The Human Pangenome Reference Consortium's samples are mostly 1000 Genomes
lymphoblastoid cell lines, immortalized with Epstein-Barr virus and grown for
years, so an assembly contains changes that arose in the cell line as well as
the person's genome. HPRC's notes on its release 2 samples list:

- **EBV in a chromosome.** The HG02738 and NA19159 assemblies had EBV sequence
  joined to the end of a contig, in HG02738's case on chr14q, possibly near the
  IGH locus, and HPRC cut it out of the released assemblies because it could not
  tell a real integration from a cell-line artifact
- **A lost Y.** HG02145 has about 10x coverage on chrY against about 35x
  elsewhere, probably because some cells in the line have lost the Y
- **Translocations and mutations.** NA18612 was left out over a chr16-chr17
  translocation that may have arisen in culture, and HG02683 over a large number
  of de novo variants and a RAD51 mutation in its cell line
- **A suspected misassembly.** HG00272 has a large chrX inversion, so it is in
  the release but left out of the pangenome graph

[(HPRC noteworthy samples)](https://github.com/human-pangenomics/hprc_intermediate_assembly/blob/main/data_tables/sample/noteworthy_samples.md)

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

### STAR writes MAPQ 255, "unavailable", for its best reads

The SAM spec reserves MAPQ 255 to mean the mapping quality is unavailable. STAR
writes 255 for every uniquely mapped read, and 3, 1 or 0 for reads that map to
2, 3 to 4, or more places, so its most confident alignments carry the value the
spec uses for no information. GATK filters out reads with MAPQ 255, and STAR's
`--outSAMmapqUnique 60` option exists to make its output usable there.

[(SAM spec)](https://samtools.github.io/hts-specs/SAMv1.pdf)
[(STAR manual)](https://github.com/alexdobin/STAR/blob/master/doc/STARmanual.pdf)

### The XS tag means two unrelated things

Tags that start with X are left to each program by the SAM spec, and two groups
of aligners chose `XS` for different things. In bwa and bowtie2, `XS:i` is an
integer, the score of the best alignment other than the one reported. In TopHat
and HISAT2, and in STAR when run with `--outSAMstrandField intronMotif`, `XS:A`
is a character, `+` or `-`, the strand of the transcript that a spliced read
came from. Cufflinks and StringTie read `XS:A` to assign strand to unstranded
RNA-seq reads, and a tool written against one group of aligners gets a value of
the wrong type from the other.

[(bowtie2 manual)](https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml)
[(HISAT2 manual)](https://daehwankimlab.github.io/hisat2/manual/)

### Unmapped reads with a position and a CIGAR

A read with the unmapped flag (0x4) set can still have a chromosome, a position
and a CIGAR string. BWA joins all the reference sequences into one long sequence
before indexing it, so a read can align across the junction between the end of
one chromosome and the start of the next. BWA flags such a read as unmapped and
leaves the coordinates and CIGAR in the record.

The SAM spec produces the more common case on purpose: it recommends giving an
unmapped read the chromosome and position of its mapped mate, so that the pair
stays together after coordinate sorting. A tool that counts every record with a
position as aligned, without checking the flag, counts both kinds.

[(BWA FAQ)](https://bio-bwa.sourceforge.net/)
[(SAM spec)](https://samtools.github.io/hts-specs/SAMv1.pdf)

## Sequencers

### FASTQ has two quality offsets

Each quality character in a FASTQ file is a Phred score plus an ASCII offset.
Sanger and Illumina 1.8 onward add 33, so `I` is quality 40, while Illumina 1.3
to 1.7 added 64, so `h` is quality 40. Which offset a file uses has to be
guessed from the range of characters in it. Read a Phred+64 file as Phred+33 and
every base gains 31 points of quality; read it the other way and every score
below 31 goes negative. Illumina pipelines before 1.3 wrote Solexa scores, a
log-odds of error that goes down to -5, with the same offset of 64.

`@` is ASCII 64, quality 31 under Phred+33, so a quality line can start with the
same character as a record header. A parser that finds records by looking for
lines that start with `@` splits records in the wrong place.

[(Cock et al. 2010)](https://doi.org/10.1093/nar/gkp1137)

### Poly-G tails on two-color sequencers

NextSeq and NovaSeq read each base with two dyes, and G has neither, so the
sequencer calls a cycle with no signal as G. When a read runs past the end of a
short insert, or a cluster fades, the end of the read becomes a run of G's.
These poly-G tails do not match the genome and get soft-clipped or misaligned.
fastp trims them by default when the read names show NextSeq or NovaSeq data.

[(fastp)](https://github.com/OpenGene/fastp#polyg-tail-trimming)

## See also

- [oddgenes](https://github.com/cmdcolin/oddgenes): biology that breaks the
  assumptions built into bioinformatics software
- [oddbiology](https://github.com/cmdcolin/oddbiology): weird biology in general

## Send PRs for more things!
