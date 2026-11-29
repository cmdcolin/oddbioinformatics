#!/bin/bash
# chm13_realign.sh — realigns the chrY reads of the XX samples NA12878 and
# NA12879, and of NA12882 (XY) for comparison, from their GRCh38 BAMs to T2T-CHM13v2 and tabulates where each GRCh38
# region's reads land, split by their GRCh38 MAPQ.
#
# Needs samtools, minimap2 and about 15 GB of RAM and 5 GB of scratch for the
# CHM13 index.
#
#   usage:  ./chm13_realign.sh [workdir]        (default: ./work)
#
# Writes data/chm13_realign.tsv: sample, GRCh38 region, GRCh38 MAPQ, CHM13
# destination, reads.

set -euo pipefail
WORK=${1:-work}
OUT=$(cd "$(dirname "$0")" && pwd)/data/chm13_realign.tsv
BUCKET=https://platinum-pedigree-data.s3.amazonaws.com/data/illumina/mapped/GRCh38
mkdir -p "$WORK"
cd "$WORK"

[ -f chm13v2.0.fa.gz ] || curl -sSfO \
  https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz
[ -f chm13.sr.mmi ] || minimap2 -t 6 -x sr -d chm13.sr.mmi chm13v2.0.fa.gz 2> chm13_index.log

printf 'sample\tgrch38_region\tgrch38_mapq\tchm13_destination\treads\n' > "$OUT"
for pair in 2188:NA12878 2216:NA12879 2212:NA12882; do
  id=${pair%%:*}; s=${pair##*:}
  [ -f "$s.chrY.primary.bam" ] || samtools view -b -F 0x904 -o "$s.chrY.primary.bam" \
    "$BUCKET/$id.v4.2.4.grc38.bam" chrY
  samtools view -h "$s.chrY.primary.bam" \
    | awk 'BEGIN { OFS = "\t" }
           /^@/ { print; next }
           { p = $4
             r = (p >= 3050000 && p < 6234000)    ? "X-transposed" :
                 (p >= 10000000 && p < 12500000)  ? "centromeric_satellite" :
                 (p >= 56670000 && p < 56887902)  ? "proximal_PAR2_satellite" : "other_MSY"
             $1 = r "|" ($5 >= 30 ? "MAPQ30" : "below30") "|" $1; print }' \
    | samtools fastq - 2>/dev/null \
    | minimap2 -t 6 -ax sr chm13.sr.mmi - 2>/dev/null \
    | samtools view -F 0x900 - \
    | awk -v s="$s" 'BEGIN { OFS = "\t" }
           { split($1, a, "|")
             d = $3 == "*"                       ? "unmapped" :
                 $3 == "chrY" && $5 >= 30        ? "chrY_MAPQ30" :
                 $3 == "chrY"                    ? "chrY_lowMAPQ" :
                 $3 == "chrX"                    ? "chrX" :
                 $3 ~ /^chr(13|14|15|21|22)$/    ? "acrocentric" : "other_autosome"
             n[a[1] "\t" a[2] "\t" d]++ }
           END { for (k in n) print s, k, n[k] }' \
    | sort -k2,3 -k5,5nr >> "$OUT"
done
