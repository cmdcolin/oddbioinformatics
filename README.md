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

- 0-based, half-open: BED, BAM, BCF, 2bit, and the htslib/pysam APIs
- 1-based, closed: GFF3, GTF, SAM, VCF, wig, and the locstrings people type into
  genome browsers
- 0-based, closed: AGC region strings, so `ctg:0-99` is the first 100 bases
  [(OpenHGL)](https://github.com/lh3/OpenHGL)

![The same four bases as BED 2-6 and as GFF 3-6](img/coordinates.svg)

- The same feature is `chr1 100 200` in BED and `chr1 101 200` in GFF
- samtools uses both: 1-based closed region strings on the command line, 0-based
  half-open in the C API
- Bioconductor's GRanges is 1-based closed, so rtracklayer's import() adds 1 to
  every BED start and export() subtracts it again
  [(rtracklayer)](https://bioconductor.org/packages/release/bioc/html/rtracklayer.html)

[(UCSC Genome Browser blog)](https://genome-blog.gi.ucsc.edu/blog/2016/12/12/the-ucsc-genome-browser-coordinate-counting-systems/)

### chr1 or 1, chrM or MT

- UCSC: `chr1`, `chrM`
- Ensembl and GRCh37 "b37": `1`, `MT`
- NCBI RefSeq: `NC_000001.11`

Intersecting a `chr1` BED file with a `1` BAM file gives zero overlaps and
usually no error. Conversion tables:
[(Devon Ryan)](https://github.com/dpryan79/ChromosomeMappings)

### GFF phase is not reading frame

GFF3 phase is the number of bases to skip at the start of a CDS segment to reach
the first complete codon. "Frame" in other tools often means the position of the
segment's first base inside its codon. The two agree at 0 and swap 1 and 2, so a
converter that copies the number shifts the translation of every exon whose
value is not 0.

[(GFF3 spec)](https://github.com/the-sequence-ontology/specifications/blob/master/gff3.md)

### GTF leaves the stop codon out of the CDS, except when it doesn't

The GFF3 CDS includes the stop codon. The GTF 2.2 spec excludes it from both the
CDS and the `3UTR` and gives it a `stop_codon` line. The last CDS segment of
OR4F5 on GRCh38, whose stop codon is chr1:70006-70008:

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

- A converter that copies CDS coordinates between the formats makes every CDS
  three bases too long or too short
- `gffread -T` writes a GTF whose CDS includes the stop codon, with no
  `stop_codon` line
- AUGUSTUS GTF also includes the stop codon by default and still writes the
  `stop_codon` line, so the two features overlap. Its manual describes the
  default as excluding it

```
default                           CDS         6494  6903
                                  stop_codon  6901  6903
--stopCodonExcludedFromCDS=true   CDS         6494  6900
                                  stop_codon  6901  6903
```

[(GTF2.2 spec)](http://mblab.wustl.edu/GTF22.html)
[(GFF3 spec)](https://github.com/the-sequence-ontology/specifications/blob/master/gff3.md)
[(AUGUSTUS source)](https://github.com/Gaius-Augustus/Augustus/blob/master/src/gene.cc)
[(AUGUSTUS manual)](https://github.com/Gaius-Augustus/Augustus/blob/master/docs/RUNNING-AUGUSTUS.md)

### Minus-strand coordinates in PSL and MAF

UCSC's alignment formats count some minus-strand positions from the far end of
the sequence, so a parser that reads every number as a forward-strand position
mirrors the minus-strand blocks.

- PSL: qStart and qEnd are forward-strand, but qStarts are on the reverse
  complement. Forward start = qSize - (qStarts[i] + blockSizes[i])
- MAF: a `-` row's start counts from the end of the source sequence. Forward
  start = srcSize - start - size

[(UCSC formats)](https://genome.ucsc.edu/FAQ/FAQformat.html)

### Non-ACGT letters in fasta files

GRCh38.p14 from
[(NCBI RefSeq)](https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/annotation/GRCh38_latest/refseq_identifiers/GRCh38_latest_genomic.fna.gz)
contains IUPAC ambiguity codes beyond ACGTN
[(Paul Stothard)](https://www.bioinformatics.org/sms/iupac.html), as do the
"analysis set" files
[(NCBI FTP)](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/)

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

Did you expect that in your bioinformatics software? UCSC hg38.fa.gz has none,
and as far as I could tell neither does mouse GRCm38.p5. Counted with
[count_fasta_letters.pl](count_fasta_letters.pl)

### rs SNP identifiers occurring in multiple places

dbSNP places a variant by aligning the sequence around it, so in a repeat or a
duplicated gene one rs ID maps to several positions
[(Biostars)](https://www.biostars.org/p/2323/)

### Weird characters in FASTA sequence names

Common hg38 FASTAs include HLA contigs named like `HLA-A*01:01:01:01`. The
colons clash with region strings such as `chr1:1-100`
[(hts-specs #258)](https://github.com/samtools/hts-specs/issues/258). Counts of
punctuation in real sequence names
[(hts-specs #291)](https://github.com/samtools/hts-specs/issues/291):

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

The SAM spec now forbids commas, backslashes, quotes and brackets in reference
names, and recommends curly braces for names with colons:
`{HLA-A*01:01:01:01}:1-100`
[(SAM spec)](https://samtools.github.io/hts-specs/SAMv1.pdf)

### Lowercase means repeat

UCSC and Ensembl FASTA files write repeats in lowercase, about half the human
genome. A tool that uppercases its input discards the repeat annotation, and a
tool that treats lowercase as masked skips those bases
[(UCSC FAQ)](https://genome.ucsc.edu/FAQ/FAQdownloads.html)

### The `*` allele in VCF

An ALT allele of `*` means "this position is missing on this haplotype, because
a deletion recorded earlier in the file removed it". Sample A has a 3 bp
deletion of chr1:101-103, and sample B has a SNP inside it:

```
#CHROM  POS  REF   ALT   FORMAT  A    B
chr1    100  ACGT  A     GT      0/1  0/0
chr1    102  G     T,*   GT      0/2  0/1
```

- A tool that counts every ALT allele as a variant counts A's deletion twice
- A parser that expects ALT to be bases fails on it
- `bcftools norm -m-` splits it into `chr1 102 G *`, which looks like a variant
  and is not one
- `<*>`, with angle brackets, is a different allele: "any alternate allele not
  listed" in gVCF, which GATK writes as `<NON_REF>`

[(VCF spec)](https://samtools.github.io/hts-specs/VCFv4.3.pdf)

### One indel, several VCF records

An indel inside a repeat can be written at any position in the repeat. With
`TCACACAG` at chr1:100-107, each of these records inserts one more `CA`:

```
chr1    100  T  TCA
chr1    102  A  ACA
chr1    104  A  ACA
chr1    106  A  ACA
```

A comparison that matches records on position and alleles reports different
variants. The fixes:

- **Left-align and trim** with `bcftools norm -f ref.fa` or `vt normalize`
  [(Tan et al. 2015)](https://doi.org/10.1093/bioinformatics/btv112)
- **Expand to the whole repeat**, as SPDI and VRS do (`CACACA` becoming
  `CACACACA`)
  [(Holmes et al. 2020)](https://doi.org/10.1093/bioinformatics/btz856)
  [(VRS)](https://vrs.ga4gh.org/en/stable/conventions/normalization.html)
- **Compare haplotypes** with RTG vcfeval or hap.py, which also matches one
  complex record against several nearby SNPs and indels
  [(Krusche et al. 2019)](https://doi.org/10.1038/s41587-019-0054-x)

### Humongous chromosomes

- Wheat chromosomes average 806Mbp, past the 2^29-1 (~536Mbp) limit of BAI/TBI
  binning, which is why the CSI index exists
- Axolotl chromosomes reach 3.14 Gbp
  [(Smith et al. 2019)](https://genome.cshlp.org/content/29/2/317.long), past
  the 2^31-1 (~2.15Gbp) limit of BAM and CRAM, so bgzip/tabix SAM gets used
  instead [(hts-specs #655)](https://github.com/samtools/hts-specs/issues/655)

Bonus: I made a web tool to visualize BAI files and show how the binning index
works [(BAM index visualizer)](https://cmdcolin.github.io/bam_index_visualizer/)

### Humongous CIGAR strings

BAM holds the number of CIGAR operations in 16 bits. An ultra-long read with
more than 65,535 of them gets a placeholder CIGAR, `kSmN` (k = read length, m =
reference span), and the real one goes in a `CG:B,I` tag. A tool that ignores
`CG` sees the read as entirely soft-clipped.

[(SAM spec)](https://samtools.github.io/hts-specs/SAMv1.pdf)

### Excel turns genes into dates

- SEPT2 becomes 2-Sep, MARCH1 becomes 1-Mar, and RIKEN clone ID 2310009E13
  becomes a number in scientific notation
- About a fifth of papers with Excel gene lists had the errors
  [(Ziemann et al. 2016)](https://doi.org/10.1186/s13059-016-1044-7), and 31% of
  those from 2014 to 2020
  [(Abeysooriya et al. 2021)](https://doi.org/10.1371/journal.pcbi.1008984)
- HGNC renamed the genes in 2020 (SEPT1 to SEPTIN1, MARCH1 to MARCHF1), so a
  join between an old table and a current annotation drops them
  [(Bruford et al. 2020)](https://doi.org/10.1038/s41588-020-0669-3)

### R reads a column of T alleles as TRUE

- R's `read.table` and `read.csv` read an allele column in which every row is
  `T` as logical TRUE. `colClasses = "character"` prevents it
  [(R type.convert)](https://stat.ethz.ch/R-manual/R-devel/library/utils/html/type.convert.html)
- pandas `read_csv` turns the string `nan` into NaN, and `nan` (nanchung) is a
  Drosophila gene symbol. `keep_default_na=False` prevents it
  [(pandas read_csv)](https://pandas.pydata.org/docs/reference/api/pandas.read_csv.html)

## Reference genome quirks

### PAR genes are annotated twice

GENCODE annotates pseudoautosomal genes on both chrX and chrY, and a quantifier
given both copies splits the reads between them.

- Releases 25 to 43: the chrY copy is the chrX gene ID plus `_PAR_Y`, so
  stripping everything after the dot gives the same ID twice
- Release 44 onward: the chrY copies have separate, unrelated IDs

[(GENCODE)](https://www.gencodegenes.org/pages/faq.html)

### RefSeq and Ensembl disagree about transcripts

RefSeq and Ensembl annotate the same genes independently, so a variant can be
missense in one and intronic in the other. Some RefSeq transcripts also differ
in sequence from the reference genome, because they are built from mRNA.

MANE Select gives one transcript per human protein-coding gene that is identical
in both and matches GRCh38
[(Morales et al. 2022)](https://www.nature.com/articles/s41586-022-04558-8)

### Transcripts with an incomplete CDS

GENCODE tags partial transcripts `cds_start_NF`, `cds_end_NF`, `mRNA_start_NF`
and `mRNA_end_NF` ("not found"). A `cds_start_NF` CDS need not begin with ATG or
at the start of a codon, so translating it from its first base gives the wrong
protein unless the tool reads the phase column.

[(GENCODE)](https://www.gencodegenes.org/pages/tags.html)

### Protein positions with and without the first methionine

The sickle-cell mutation is known as Glu6Val, but its HGVS name is p.Glu7Val
(HBB c.20A>T). The older name counts from the mature protein, which has lost its
initiator methionine, and HGVS counts from the methionine. Proteins that lose a
signal peptide have a larger offset.

[(HGVS)](https://hgvs-nomenclature.org/)

### GRCh38 has false duplications

GRCh38 contains about 1.2 Mbp of falsely duplicated sequence. Reads from genes
such as KCNE1 and U2AF1 split between the true copy and the false one, both get
MAPQ 0, and variant callers skip the gene. T2T-CHM13 fixes this, and the
FixItFelix and GIAB references mask the false copies.

[(Aganezov et al. 2022)](https://doi.org/10.1126/science.abl3533)
[(Behera et al. 2023)](https://doi.org/10.1186/s13059-023-02863-7)

### GRCh38 is several different FASTA files

The FASTA files distributed as "GRCh38" share coordinates but not sequence.

- **Full assembly**: includes ALT contigs, and an aligner that does not know
  which contigs are ALTs gives reads in those regions MAPQ 0
  [(bwa README-alt)](https://github.com/lh3/bwa/blob/master/README-alt.md)
- **NCBI analysis sets**: replace the chrY PARs and duplicate centromeric arrays
  with N, and add an Epstein-Barr virus contig, chrEBV
  [(NCBI README)](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/README_analysis_sets.txt)
- **GIAB**: also replaces the false duplications and non-ACGTN letters with N,
  and adds decoys for MAP2K3, KMT2C and KCNJ18
  [(GIAB notes)](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/references/GRCh38/GRCh38_reference_update_to_GIABv3.ipynb)
- **GRCh37**: UCSC hg19, b37 and hs37d5 differ in chromosome names, chrM, decoys
  and EBV
  [(Heng Li)](https://lh3.github.io/2017/11/13/which-human-reference-genome-to-use)

### The reference carries the minor allele at two million sites

About 70% of the human reference comes from one donor, RP11, so at around two
million sites the reference base is the less common allele
[(Ballouz et al. 2019)](https://doi.org/10.1186/s13059-019-1774-4)

- A person homozygous for the common allele gets a homozygous alternate call
- A person with two copies of the rare allele, which may be the pathogenic one,
  has no VCF record at all
  [(Barbitoff et al. 2018)](https://doi.org/10.1038/gim.2017.168)
- A consensus reference with the major allele at each site reduced homozygous
  calls per genome from about 1.5 million to about 0.5 million, and reduced
  RNA-seq mapping errors
  [(Kaminow et al. 2022)](https://doi.org/10.1101/gr.275613.121)

### T2T-CHM13 is two people

CHM13 is a cell line from a hydatidiform mole with no Y chromosome, so the chrY
in T2T-CHM13v2.0 comes from HG002, an unrelated man. HG002 is also an HPRC
sample, so a collection with both CHM13 and the HPRC assemblies, such as
OpenHGL, has the same Y twice and counts it as two haplotypes
[(OpenHGL)](https://github.com/lh3/OpenHGL)

[(Nurk et al. 2022)](https://doi.org/10.1126/science.abj6987)
[(Rhie et al. 2023)](https://doi.org/10.1038/s41586-023-06457-y)

### Reference assemblies inherit cell-line artifacts

HPRC samples are mostly EBV-immortalized lymphoblastoid cell lines, so an
assembly contains changes that arose in culture. From HPRC's release 2 notes:

- **EBV in a chromosome.** HG02738 and NA19159 had EBV sequence joined to the
  end of a contig, which HPRC cut out
- **A lost Y.** HG02145 has about 10x coverage on chrY against about 35x
  elsewhere
- **Translocations and mutations.** NA18612 was left out over a chr16-chr17
  translocation, and HG02683 over many de novo variants and a RAD51 mutation
- **A suspected misassembly.** HG00272 has a large chrX inversion, so it is left
  out of the pangenome graph

[(HPRC noteworthy samples)](https://github.com/human-pangenomics/hprc_intermediate_assembly/blob/main/data_tables/sample/noteworthy_samples.md)

### The mitochondrial reference keeps an N for numbering

- The rCRS corrected an extra base in the 1981 sequence but keeps an `N` at
  position 3107, so later positions did not shift
  [(Andrews et al. 1999)](https://doi.org/10.1038/13779)
- UCSC hg19's chrM is an older sequence, NC_001807, 16,571 bp against the rCRS's
  16,569, so mitochondrial coordinates differ between hg19 and GRCh37/b37. hg38
  uses the rCRS [(NCBI)](https://www.ncbi.nlm.nih.gov/nuccore/NC_012920)

## Alignment

### XX samples have hundreds of thousands of reads on chrY

chrY shares sequence with the rest of the genome: the pseudoautosomal regions
are identical to chrX, the X-transposed region is ~99% identical to Xq21, and
its satellite arrays resemble others. NA12878, an XX sample, has 14% as many
chrY reads as an XY sample. To tell XX from XY, measure depth across the
male-specific region. [docs/chrY.md](docs/chrY.md) has the numbers, figures and
commands

[(Webster et al. 2019)](https://academic.oup.com/gigascience/article/8/7/giz074/5530326)
[(Heng Li)](https://lh3.github.io/2017/11/13/which-human-reference-genome-to-use)

### STAR writes MAPQ 255, "unavailable", for its best reads

The SAM spec reserves MAPQ 255 for "unavailable". STAR writes 255 for every
uniquely mapped read, and 3, 1 or 0 for reads that map to 2, 3 to 4, or more
places. GATK filters out MAPQ 255, which `--outSAMmapqUnique 60` works around.

[(SAM spec)](https://samtools.github.io/hts-specs/SAMv1.pdf)
[(STAR manual)](https://github.com/alexdobin/STAR/blob/master/doc/STARmanual.pdf)

### The XS tag means two unrelated things

- bwa and bowtie2: `XS:i`, the score of the best alignment other than the one
  reported
- TopHat, HISAT2, and STAR with `--outSAMstrandField intronMotif`: `XS:A`, `+`
  or `-`, the strand of the transcript a spliced read came from, which Cufflinks
  and StringTie read

[(bowtie2 manual)](https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml)
[(HISAT2 manual)](https://daehwankimlab.github.io/hisat2/manual/)

### Unmapped reads with a position and a CIGAR

A read with the unmapped flag (0x4) can still have a chromosome, a position and
a CIGAR, so a tool that counts every record with a position as aligned
overcounts.

- BWA joins the reference sequences into one before indexing. A read aligned
  across the junction between two chromosomes is flagged unmapped but keeps its
  coordinates and CIGAR [(BWA FAQ)](https://bio-bwa.sourceforge.net/)
- The SAM spec recommends giving an unmapped read the chromosome and position of
  its mapped mate, to keep the pair together after sorting
  [(SAM spec)](https://samtools.github.io/hts-specs/SAMv1.pdf)

## Sequencers

### FASTQ has two quality offsets

- Sanger and Illumina 1.8 onward: Phred+33, so `I` is quality 40
- Illumina 1.3 to 1.7: Phred+64, so `h` is quality 40
- Illumina before 1.3: Solexa scores, which go down to -5, also with offset 64

The offset has to be guessed from the range of characters in the file. `@` is
quality 31 under Phred+33, so a quality line can start with the same character
as a record header, and a parser that finds records by lines starting with `@`
splits them in the wrong place.

[(Cock et al. 2010)](https://doi.org/10.1093/nar/gkp1137)

### Poly-G tails on two-color sequencers

NextSeq and NovaSeq read each base with two dyes, and G has neither, so a cycle
with no signal is called as G. A read that runs past a short insert, or a
cluster that fades, ends in a run of G's that gets soft-clipped or misaligned.
fastp trims them by default for NextSeq and NovaSeq read names.

[(fastp)](https://github.com/OpenGene/fastp#polyg-tail-trimming)

## See also

- [oddgenes](https://github.com/cmdcolin/oddgenes): biology that breaks the
  assumptions built into bioinformatics software
- [oddbiology](https://github.com/cmdcolin/oddbiology): weird biology in general

## Send PRs for more things!
