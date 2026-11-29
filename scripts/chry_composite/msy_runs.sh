#!/bin/bash
# msy_runs.sh — MAPQ >= 30 read depth across chrY:13-20 Mb, in the
# male-specific region, for NA12878 (XX) sequenced in five independent runs,
# and for NA12882 (XY) as the one-copy reference. Reads are counted over HTTP
# range requests, so only the two windows are transferred.
#
#   usage:  ./msy_runs.sh [workdir]        (default: ./work, for BAM indexes)
#
# Writes data/msy_runs.tsv. depth_ratio is MSY reads per bp over autosomal
# reads per bp in chr20:31-32 Mb, so one copy of a chromosome is about 0.5.
# The mate columns count where each MSY read's mate aligned.

set -euo pipefail
OUT=$(cd "$(dirname "$0")" && pwd)/data/msy_runs.tsv
WORK=${1:-work}
mkdir -p "$WORK"
cd "$WORK"
PLAT=https://platinum-pedigree-data.s3.amazonaws.com/data/illumina/mapped/GRCh38
GIAB=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/NA12878

RUNS="NA12878|Platinum Pedigree, Illumina, DRAGEN v4.2.4|$PLAT/2188.v4.2.4.grc38.bam
NA12878|NHGRI 300x, Illumina, novoalign|$GIAB/NIST_NA12878_HG001_HiSeq_300x/NHGRI_Illumina300X_novoalign_bams/HG001.GRCh38_full_plus_hs38d1_analysis_set_minus_alts.300x.bam
NA12878|10x Genomics linked reads, Long Ranger 2.1|$GIAB/10Xgenomics_ChromiumGenome_LongRanger2.1_09302016/NA12878_GRCh38/NA12878_GRCh38_phased_possorted_bam.bam
NA12878|Element AVITI, standard insert|$GIAB/Element_AVITI_20240920/HG001_Element-StdInsert_81x_GRCh38-GIABv3.bam
NA12878|Element AVITI, long insert|$GIAB/Element_AVITI_20240920/HG001_Element-LngInsert_30x_GRCh38-GIABv3.bam
NA12882|Platinum Pedigree, Illumina, DRAGEN v4.2.4|$PLAT/2212.v4.2.4.grc38.bam"

printf 'sample\trun\tmsy_reads\tauto_reads\tdepth_ratio\tmate_chrY\tmate_elsewhere\tmate_unmapped\n' > "$OUT"
while IFS='|' read -r sample run url; do
  y=$(samtools view -F 0x904 -q 30 "$url" chrY:13000001-20000000 2>/dev/null \
      | awk '{ m = $7 == "=" ? "chrY" : $7
               n++; if (m == "chrY") y++; else if (m == "*") u++; else o++ }
             END { printf "%d\t%d\t%d\t%d", n, y, o, u }')
  a=$(samtools view -c -F 0x904 -q 30 "$url" chr20:31000001-32000000 2>/dev/null)
  read -r n my mo mu <<< "$y"
  printf '%s\t%s\t%s\t%s\t%.5f\t%s\t%s\t%s\n' "$sample" "$run" "$n" "$a" \
    "$(echo "$n / 7 / $a" | bc -l)" "$my" "$mo" "$mu" >> "$OUT"
done <<< "$RUNS"
