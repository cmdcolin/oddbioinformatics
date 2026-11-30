#!/bin/bash
# MAPQ >= 30 primary reads in chrY:13-20 Mb (MSY) and chr20:31-32 Mb for NA12878
# and NA12877 on each Platinum Pedigree platform.
set -euo pipefail
B=https://platinum-pedigree-data.s3.amazonaws.com/data
mkdir -p idx && cd idx
printf 'platform\tsample\tmsy_reads\tauto_reads\n' > ../msy_platforms.tsv
while IFS='|' read -r platform sample path; do
  y=$(samtools view -c -F 0x904 -q 30 "$B/$path" chrY:13000001-20000000)
  a=$(samtools view -c -F 0x904 -q 30 "$B/$path" chr20:31000001-32000000)
  printf '%s\t%s\t%s\t%s\n' "$platform" "$sample" "$y" "$a" >> ../msy_platforms.tsv
done <<'RUNS'
Illumina|NA12878|illumina/mapped/GRCh38/2188.v4.2.4.grc38.bam
Illumina|NA12877|illumina/mapped/GRCh38/2209.v4.2.4.grc38.bam
Element|NA12878|element/mapped/GRCh38/2188-E.GRCh38.merged.sort.bam
Element|NA12877|element/mapped/GRCh38/2209-E.GRCh38.merged.sort.bam
HiFi|NA12878|hifi/mapped/GRCh38/NA12878.GRCh38.haplotagged.bam
HiFi|NA12877|hifi/mapped/GRCh38/NA12877.GRCh38.haplotagged.bam
HiFi Revio cell line|NA12878|hifi/mapped/GRCh38/NA12878-cell-line-revio.GRCh38.haplotagged.bam
ONT|NA12878|ont/mapped/GRCh38/NA12878.minimap2.bam
ONT|NA12877|ont/mapped/GRCh38/NA12877.minimap2.bam
RUNS
