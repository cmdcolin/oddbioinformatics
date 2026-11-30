#!/usr/bin/env Rscript
# combo.R — builds img/chry_foreign_dna.png from the tables the other scripts in
# this directory write: msy_platforms.sh, autosomal.sh (with sites.py and
# tally.py), lanes.sh and jb_slices.sh, which renders jb_msy_q30.png with
# @jbrowse/img. Run those on a server with samtools, bcftools and Node; they
# read the Platinum Pedigree BAMs over HTTP.
#
#   usage:  Rscript combo.R [output.png]
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(patchwork); library(png); library(grid)
})

SURFACE <- "#ffffff"; INK <- "#111111"; INK2 <- "#444444"; MUTED <- "#8a8a8a"; GRIDC <- "#e6e6e6"
ILLUMINA <- "#c8323c"; OTHER <- "#7f7f7f"
FC <- c(HNW5WCCXX = "#1b7f7a", HNWF2CCXX = "#7a4fa3", HNYCJCCXX = "#3a6db5")
DATASETS <- c("Illumina", "Element", "HiFi", "HiFi Revio cell line", "ONT")

theme_set(theme_minimal(base_size = 11) +
  theme(plot.background = element_rect(fill = SURFACE, colour = NA),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = GRIDC, linewidth = 0.3),
        axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK2, size = 9.5),
        plot.title = element_text(colour = INK, size = 11, face = "bold"),
        plot.title.position = "plot", legend.position = "none",
        plot.tag = element_text(size = 14, face = "bold")))

pois <- function(k, q) ifelse(k == 0, 0, qchisq(q, 2 * k) / 2)
pois_hi <- function(k) qchisq(0.975, 2 * (k + 1)) / 2

msy <- read.delim("msy_platforms.tsv")
male <- msy %>% filter(sample == "NA12877") %>% transmute(platform, male = msy_reads / auto_reads)
male <- bind_rows(male, male %>% filter(platform == "HiFi") %>% mutate(platform = "HiFi Revio cell line"))
a <- msy %>% filter(sample == "NA12878") %>% inner_join(male, by = "platform") %>%
  mutate(scale = 100 / auto_reads / male,
         pct = msy_reads * scale, lo = pois(msy_reads, 0.025) * scale, hi = pois_hi(msy_reads) * scale,
         lo = pmax(lo, 0.001),
         label = ifelse(msy_reads == 0, sprintf("0 reads, < %.2g%%", hi),
                        sprintf("%.2g%%  (%s read%s)", pct, format(msy_reads, big.mark = ",", trim = TRUE),
                                ifelse(msy_reads == 1, "", "s"))),
         platform = factor(platform, levels = rev(DATASETS)),
         hot = platform == "Illumina")

pA <- ggplot(a, aes(y = platform, colour = hot)) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0, linewidth = 1.1) +
  geom_point(aes(x = pct), data = filter(a, msy_reads > 0), size = 3) +
  geom_text(aes(x = hi, label = label), hjust = -0.08, size = 3.3, colour = INK2) +
  scale_colour_manual(values = c(`TRUE` = ILLUMINA, `FALSE` = OTHER)) +
  scale_x_log10(limits = c(0.001, 12), breaks = c(0.001, 0.01, 0.1, 1),
                labels = c("0.001%", "0.01%", "0.1%", "1%")) +
  labs(title = "chrY: Illumina has 20x more male reads than Element",
       x = "male-specific chrY depth, % of NA12877 (XY) on the same platform", y = NULL)

b <- read.delim("autosomal_platforms.tsv") %>%
  mutate(pct = 100 * alt_reads / depth,
         lo = 100 * pois(alt_reads, 0.025) / depth, hi = 100 * pois_hi(alt_reads) / depth,
         class = factor(class, levels = c("NA12877_homalt", "NA12877_het", "NA12889_only", "control"),
                        labels = c("NA12877 hom", "NA12877 het", "NA12889 only", "error rate")),
         platform = factor(platform, levels = rev(DATASETS)),
         hot = platform == "Illumina" & class != "error rate")
ont <- data.frame(platform = factor("ONT", levels = rev(DATASETS)), x = 0.2, label = "not tested (ONT error rate too high)")
labels_b <- b %>% filter(platform == "Illumina", class != "error rate") %>%
  mutate(text = sprintf("%s: %d reads", class, alt_reads))

pB <- ggplot(filter(b, class != "error rate"), aes(y = platform)) +
  geom_point(aes(x = pct), data = filter(b, class == "error rate"), shape = 124, size = 7, colour = INK) +
  geom_errorbar(aes(xmin = lo, xmax = hi, colour = hot, group = class), orientation = "y", width = 0,
                linewidth = 0.8, position = position_dodge(width = 0.65)) +
  geom_point(aes(x = pct, colour = hot, shape = class, group = class), size = 2.6,
             position = position_dodge(width = 0.65)) +
  geom_text(data = ont, aes(x = x, label = label), size = 3.1, colour = MUTED) +
  annotate("text", x = 0.5, y = 5.42, label = "| = error rate", size = 3.1, colour = INK, hjust = 1) +
  scale_colour_manual(values = c(`TRUE` = ILLUMINA, `FALSE` = OTHER)) +
  scale_shape_manual(values = c(16, 17, 15)) +
  geom_text(data = labels_b, aes(x = hi, label = sprintf("%d reads", alt_reads), group = class),
            position = position_dodge(width = 0.65), hjust = -0.15, size = 3, colour = ILLUMINA) +
  scale_x_continuous(limits = c(0, 0.5), labels = function(x) paste0(x, "%")) +
  scale_y_discrete(limits = rev(DATASETS)) +
  guides(colour = "none", shape = guide_legend(title = NULL, override.aes = list(colour = INK2))) +
  theme(legend.position = "bottom", legend.text = element_text(size = 9)) +
  labs(title = "chr20: only Illumina carries alleles NA12878 cannot have",
       x = "% of NA12878 reads with a relative's allele", y = NULL)

illumina_male <- with(filter(msy, platform == "Illumina", sample == "NA12877"), msy_reads / auto_reads)
ln <- read.delim("lanes.tsv", header = FALSE, col.names = c("kind", "lane", "n"), fill = TRUE) %>%
  filter(kind %in% c("msy", "chr20")) %>% mutate(n = as.numeric(n)) %>%
  pivot_wider(names_from = kind, values_from = n) %>%
  mutate(scale = 100 / chr20 / illumina_male,
         pct = msy * scale, lo = pois(msy, 0.025) * scale, hi = pois_hi(msy) * scale,
         flowcell = sub(":.*", "", lane), lane = factor(lane, levels = lane))

pC <- ggplot(ln, aes(lane, pct, colour = flowcell)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.9) +
  geom_point(size = 2.6) +
  scale_colour_manual(values = FC, name = "flow cell") +
  scale_y_continuous(limits = c(0, NA), labels = function(x) paste0(x, "%")) +
  scale_x_discrete(labels = function(x) sub(".*:", "", x)) +
  theme(panel.grid.major.y = element_line(colour = GRIDC, linewidth = 0.3), panel.grid.major.x = element_blank(),
        legend.position = "right") +
  labs(title = "Illumina male reads are in all 20 lanes, at rates that differ by flow cell",
       x = "lane", y = "male chrY depth,\n% of NA12877")

jb <- readPNG("jb_msy_q30.png")
pD <- ggplot() +
  annotation_custom(rasterGrob(jb, interpolate = TRUE), xmin = 0, xmax = 1, ymin = 0, ymax = 1) +
  coord_fixed(ratio = dim(jb)[1] / dim(jb)[2], xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  theme_void() +
  theme(plot.title = element_text(size = 11, face = "bold"), plot.title.position = "plot",
        plot.subtitle = element_text(size = 9.5, colour = INK2), plot.tag = element_text(size = 14, face = "bold")) +
  labs(title = "Illumina chrY reads are scattered like a male's; Element's cluster",
       subtitle = "JBrowse 2, chrY:13.9-14.1 Mb, MAPQ >= 30. Tracks: NA12877 Illumina, then NA12878 Illumina, Element, HiFi, ONT")

fig <- (pA / pB / pC / pD) +
  plot_layout(heights = c(1, 1.3, 0.9, 1.75)) +
  plot_annotation(tag_levels = "A")
OUT <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(OUT)) OUT <- "chry_foreign_dna.png"
ggsave(OUT, fig, width = 8, height = 11.6, dpi = 220, bg = SURFACE)
