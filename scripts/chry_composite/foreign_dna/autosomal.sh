#!/bin/bash
# NA12877's alleles in each NA12878 dataset, at chr20:31-35 Mb sites where both of
# NA12878's parents are homozygous reference, so NA12878 must be too.
set -euo pipefail
B=https://platinum-pedigree-data.s3.amazonaws.com/data
I=$B/illumina/mapped/GRCh38
mkdir -p idx
[ -f chr20.fa.fai ] || { curl -sSfO https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr20.fa.gz && gunzip -f chr20.fa.gz && samtools faidx chr20.fa; }
cd idx
# NA12878 NA12879 NA12877 NA12882 NA12886 NA12889 NA12891 NA12892
[ -s ../family8.ad.tsv ] || bcftools mpileup -f ../chr20.fa -r chr20:31000000-35000000 -q 30 -Q 20 -B \
  -a AD --max-depth 1000 $I/2188.v4.2.4.grc38.bam $I/2216.v4.2.4.grc38.bam $I/2209.v4.2.4.grc38.bam \
  $I/2212.v4.2.4.grc38.bam $I/2189.v4.2.4.grc38.bam $I/2281.v4.2.4.grc38.bam $I/2214.v4.2.4.grc38.bam \
  $I/2213.v4.2.4.grc38.bam 2>/dev/null | bcftools query -f '%POS\t%REF\t%ALT[\t%AD]\n' > ../family8.ad.tsv
cd ..
python sites.py family8.ad.tsv > sites.tsv
cut -f1,2 sites.tsv | tail -n +2 > sites.regions
cd idx
count() {
  bcftools mpileup -f ../chr20.fa -r chr20:31000000-35000000 -q 30 -Q "$2" -B -a AD --max-depth 10000 \
    "$B/$3" 2>/dev/null | bcftools query -f '%POS\t%REF\t%ALT\t[%AD]\n' \
    | python ../tally.py ../sites.tsv "$1" > "../autosomal.$4.tsv"
}
count Illumina 20 illumina/mapped/GRCh38/2188.v4.2.4.grc38.bam 1 &
count Element 20 element/mapped/GRCh38/2188-E.GRCh38.merged.sort.bam 2 &
count HiFi 20 hifi/mapped/GRCh38/NA12878.GRCh38.haplotagged.bam 3 &
count "HiFi Revio cell line" 20 hifi/mapped/GRCh38/NA12878-cell-line-revio.GRCh38.haplotagged.bam 4 &
count ONT 10 ont/mapped/GRCh38/NA12878.minimap2.bam 5 &
wait
{ printf 'platform\tclass\talt_reads\tdepth\n'; cat ../autosomal.[1-5].tsv; } > ../autosomal_platforms.tsv
