#!/bin/bash
# Flow-cell lanes of NA12878's Illumina MSY reads against all reads, and how the
# Element MSY reads cluster.
set -euo pipefail
B=https://platinum-pedigree-data.s3.amazonaws.com/data
cd idx
lane() { awk '{n = split($1, f, ":"); print f[n - 4] ":" f[n - 3] }'; }
samtools view -F 0x904 -q 30 "$B/illumina/mapped/GRCh38/2188.v4.2.4.grc38.bam" chrY:13000001-20000000 \
  | lane | sort | uniq -c | awk '{print "msy\t" $2 "\t" $1}' > ../lanes.tsv
samtools view -F 0x904 -q 30 "$B/illumina/mapped/GRCh38/2188.v4.2.4.grc38.bam" chr20:31000001-32000000 \
  | lane | sort | uniq -c | awk '{print "chr20\t" $2 "\t" $1}' >> ../lanes.tsv
samtools view -F 0x904 -q 30 "$B/element/mapped/GRCh38/2188-E.GRCh38.merged.sort.bam" chrY:13000001-20000000 \
  | awk '{ m = ($7 == "=") ? "chrY" : $7; n++; if (m == "chrY") y++; b[int($4 / 10000)]++ }
         END { for (k in b) { nb++; if (b[k] > top) top = b[k] }
               printf "element\treads=%d\tmate_chrY=%d\tbins10kb=%d\tmax_bin=%d\n", n, y, nb, top }' >> ../lanes.tsv
samtools view -F 0x904 -q 30 "$B/illumina/mapped/GRCh38/2188.v4.2.4.grc38.bam" chrY:13000001-20000000 \
  | awk '{ b[int($4 / 10000)]++; n++ } END { for (k in b) { nb++; if (b[k] > top) top = b[k] }
         printf "illumina\treads=%d\tbins10kb=%d\tmax_bin=%d\n", n, nb, top }' >> ../lanes.tsv
