#!/bin/bash
# MAPQ >= 30 slices of chrY:13.9-14.1 Mb for each dataset, rendered with JBrowse.
set -euo pipefail
export PATH=$HOME/.local/node/bin:$PATH
B=https://platinum-pedigree-data.s3.amazonaws.com/data
R=chrY:13900001-14100000
rm -rf slices && mkdir -p slices && cd slices
while IFS='|' read -r name bam; do
  samtools view -b -q 30 -F 0x904 -o "$name.bam" "$B/$bam" "$R"
  samtools index "$name.bam"
  echo "$name $(samtools view -c "$name.bam")"
done <<'RUNS'
NA12877_XY_Illumina|illumina/mapped/GRCh38/2209.v4.2.4.grc38.bam
NA12878_XX_Illumina|illumina/mapped/GRCh38/2188.v4.2.4.grc38.bam
NA12878_XX_Element|element/mapped/GRCh38/2188-E.GRCh38.merged.sort.bam
NA12878_XX_HiFi|hifi/mapped/GRCh38/NA12878.GRCh38.haplotagged.bam
NA12878_XX_ONT|ont/mapped/GRCh38/NA12878.minimap2.bam
RUNS
rm -f ./*.bai.tmp
cd ../jb
args=()
for n in NA12877_XY_Illumina NA12878_XX_Illumina NA12878_XX_Element NA12878_XX_HiFi NA12878_XX_ONT; do
  args+=(--bam "../slices/$n.bam" height:110)
done
npx jb2export --fasta ../chrY.fa --loc "$R" --width 1600 "${args[@]}" --out ../jb_msy_q30.png 2>&1 | grep -v rsvg || true
