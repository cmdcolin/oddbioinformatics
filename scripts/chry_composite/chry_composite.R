#!/usr/bin/env Rscript
# chry_composite.R — builds img/chry_composite.png
#
#   A  chrY ideogram with the regions where XX samples get reads
#   B  chrY depth for NA12882 (XY) and NA12878 (XX), with their PAR1 reads
#      realigned to a reference that keeps chrY PAR
#   C  where NA12878's chrY reads go when realigned to T2T-CHM13
#   D  depth across the MSY, which separates XX from XY samples
#
# Samples are CEPH pedigree 1463 from the Platinum Pedigree Consortium, DRAGEN
# v4.2.4 against GRCh38.
#
#   usage:  Rscript chry_composite.R [data_dir] [output.png]
#
# make_inputs.sh and chm13_realign.sh regenerate data_dir from the public BAMs.

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
DATA <- if (length(args) >= 1) args[1] else "data"
OUT  <- if (length(args) >= 2) args[2] else "chry_composite.png"

CHRY <- 57227415 / 1e6
FLOOR <- 0.004; YTOP <- 120

SURFACE <- "#fcfcfb"; INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
GRIDC <- "#e1e0d9"; AXISC <- "#c3c2b7"
MALE <- "#2a78d6"; FEMALE <- "#eb6834"
MALE_L <- "#a9c9f0"; FEMALE_L <- "#f6b79a"

BARW <- 3.8

base_theme <- theme_minimal(base_size = 12) +
  theme(plot.background = element_rect(fill = SURFACE, colour = NA),
        panel.background = element_rect(fill = SURFACE, colour = NA),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = GRIDC, linewidth = 0.3),
        axis.text = element_text(colour = MUTED, size = 9.6),
        axis.title = element_text(colour = INK2, size = 10),
        plot.title = element_text(colour = INK, size = 12, face = "plain", hjust = 0),
        plot.subtitle = element_text(colour = MUTED, size = 9.4, hjust = 0),
        plot.margin = margin(3, 4, 3, 4),
        legend.position = "none")

## ---------------------------------------------------------------- where the reads land
norm <- read.delim(file.path(DATA, "counts.tsv"), header = FALSE,
                   col.names = c("sample", "reads", "q30", "auto"))
wdr <- read.delim(file.path(DATA, "windows.tsv"))

LV <- c("NA12882", "NA12882 · PAR kept", "NA12878", "NA12878 · PAR kept")

parbins <- function(f, sample) {
  a <- norm$auto[norm$sample == sample]
  read.delim(gzfile(file.path(DATA, f)), header = FALSE, col.names = c("chr","start","end","dep")) %>%
    filter(chr == "chrY", start >= 300000, start < 2781479) %>%
    transmute(mb = start / 1e6, rel = pmax(dep / a, FLOOR))
}

cov <- bind_rows(
  wdr %>% transmute(mb = start/1e6,
                    rel = ifelse(nfrac >= 0.5, NA_real_, pmax(NA12882_son, FLOOR)),
                    series = LV[1], panel = "XY  NA12882"),
  parbins("NA12882_son.parwin.regions.bed.gz", "NA12882_son") %>%
    mutate(series = LV[2], panel = "XY  NA12882"),
  wdr %>% transmute(mb = start/1e6,
                    rel = ifelse(nfrac >= 0.5, NA_real_, pmax(NA12878_mother, FLOOR)),
                    series = LV[3], panel = "XX  NA12878"),
  parbins("NA12878_mother.parwin.regions.bed.gz", "NA12878_mother") %>%
    mutate(series = LV[4], panel = "XX  NA12878")
) %>% mutate(series = factor(series, levels = LV),
             panel = factor(panel, levels = c("XY  NA12882", "XX  NA12878")))

REGIONS <- tribble(
  ~start, ~end,   ~label,           ~kind,
  0.01,   2.781,  "PAR1",           "pseudoautosomal (masked here)",
  56.888, 57.217, "PAR2",           "pseudoautosomal (masked here)",
  3.050,  6.234,  "XTR",            "X-transposed (~99% like Xq21)",
  10.0,   12.5,   "beta satellite", "beta satellite array",
  56.673, 56.888, "",               "beta satellite array",
  26.673, 56.673, "Yq12",           "heterochromatin — 30 Mb of N in the reference")
KIND_COL <- c("pseudoautosomal (masked here)" = "#4a3aa7",
              "X-transposed (~99% like Xq21)" = "#1baf7a",
              "beta satellite array" = "#eda100",
              "heterochromatin — 30 Mb of N in the reference" = "#c3c2b7")

cyto <- read_tsv(file.path(DATA, "cytoband_chrY.tsv"), show_col_types = FALSE) %>%
  mutate(x1 = start / 1e6, x2 = end / 1e6)
STAIN <- c(gneg = "#f7f7f5", gpos25 = "#c9c8c2", gpos50 = "#9d9c95",
           gpos75 = "#6f6e68", gpos100 = "#3d3c38", acen = "#c0392b", gvar = "#dfe6ef")

pA <- ggplot() +
  geom_rect(data = cyto, aes(xmin = x1, xmax = x2, ymin = 0.55, ymax = 1.0, fill = stain),
            colour = AXISC, linewidth = 0.15) +
  scale_fill_manual(values = STAIN, guide = "none") +
  geom_rect(data = REGIONS, aes(xmin = start, xmax = end, ymin = 0.05, ymax = 0.40, colour = kind),
            fill = NA, linewidth = 0.9) +
  scale_colour_manual(values = KIND_COL, guide = "none") +
  geom_text(data = REGIONS %>% filter(label != "") %>%
              mutate(lx = ifelse(label == "PAR2", start - 0.4, (start + end) / 2),
                     lh = ifelse(label == "PAR2", 1, 0.5)),
            aes(x = lx, y = -0.25, label = label, hjust = lh), size = 3.2, colour = INK2) +
  scale_x_continuous(limits = c(0, CHRY), expand = c(0.005, 0)) +
  scale_y_continuous(limits = c(-0.5, 1.05), breaks = c(0, 0.5, 1), labels = c("0.01", "0.5", "100")) +
  labs(title = "A · chrY regions with reads in XX samples",
       subtitle = "PAR masked here · XTR ~99% like Xq21 · Yq12 is 30 Mb of N",
       y = "Y depth / autosomal depth", x = NULL) +
  base_theme +
  theme(axis.text.x = element_blank(), axis.text.y = element_text(colour = NA, size = 8.5),
        axis.title.y = element_text(colour = NA, size = 9), panel.grid = element_blank())

parlab <- data.frame(mb = 3.4, rel = 25, panel = factor("XY  NA12882", levels = levels(cov$panel)))

pB <- ggplot(cov, aes(x = mb)) +
  geom_ribbon(aes(ymin = FLOOR, ymax = rel, fill = series), outline.type = "upper") +
  geom_text(data = parlab, aes(x = mb, y = rel), inherit.aes = FALSE, hjust = 0, size = 3.2,
            colour = MUTED, label = "pale = PAR1 remapped to a reference that keeps PAR") +
  geom_hline(yintercept = 0.5, colour = AXISC, linetype = "22", linewidth = 0.4) +
  annotate("text", x = CHRY, y = 0.55, label = "one copy", hjust = 1, vjust = 0, size = 3.2, colour = MUTED) +
  facet_wrap(~panel, ncol = 1) +
  scale_fill_manual(values = setNames(c(MALE, MALE_L, FEMALE, FEMALE_L), LV), guide = "none") +
  scale_y_log10(limits = c(FLOOR, YTOP), breaks = c(0.01, 0.1, 0.5, 10, 100),
                labels = c("0.01", "0.1", "0.5", "10", "100")) +
  scale_x_continuous(limits = c(0, CHRY), expand = c(0.005, 0)) +
  labs(title = "B · chrY depth, NA12882 (XY) and NA12878 (XX)",
       y = "Y depth / autosomal depth", x = "chrY position (Mb)") +
  base_theme +
  theme(strip.text = element_text(colour = INK, size = 10.5, hjust = 0))

## ---------------------------------------------------------------- realignment to CHM13
DEST <- c(chrX = "chrX", acrocentric = "acrocentric autosome", other_autosome = "other autosome",
          unmapped = "unmapped", chrY_lowMAPQ = "chrY, MAPQ < 30", chrY_MAPQ30 = "chrY, MAPQ >= 30")
DEST_COL <- c("chrX" = "#1baf7a", "acrocentric autosome" = "#eda100", "other autosome" = "#f5d48a",
              "unmapped" = "#e1e0d9", "chrY, MAPQ < 30" = "#a9a8a0", "chrY, MAPQ >= 30" = "#3d3c38")
REGION_LAB <- c(`X-transposed` = "X-transposed region", centromeric_satellite = "centromeric beta satellite",
                proximal_PAR2_satellite = "beta satellite near PAR2", other_MSY = "rest of the MSY")
re <- read.delim(file.path(DATA, "chm13_realign.tsv")) %>%
  filter(sample == "NA12878") %>%
  group_by(grch38_region, chm13_destination) %>% summarise(reads = sum(reads), .groups = "drop") %>%
  mutate(dest = factor(DEST[chm13_destination], levels = rev(DEST)),
         region = factor(REGION_LAB[grch38_region], levels = rev(REGION_LAB))) %>%
  group_by(region) %>% mutate(pct = 100 * reads / sum(reads), n = sum(reads)) %>% ungroup()
totals <- re %>% distinct(region, n)
pC <- ggplot(re, aes(pct, region, fill = dest)) +
  geom_col(width = 0.62) +
  geom_text(data = totals, aes(x = 101.5, y = region, label = format(n, big.mark = ",")),
            inherit.aes = FALSE, hjust = 0, size = 3.3, colour = INK2) +
  scale_fill_manual(values = DEST_COL, breaks = unname(DEST), name = NULL) +
  scale_x_continuous(limits = c(0, 112), breaks = c(0, 50, 100), expand = c(0, 0)) +
  labs(title = "C · NA12878's chrY reads realigned to T2T-CHM13",
       subtitle = "by GRCh38 region · % of reads by CHM13 destination · read count at right",
       x = NULL, y = NULL) +
  base_theme +
  theme(axis.text.y = element_text(size = 9, colour = INK2), legend.position = "bottom",
        legend.text = element_text(size = 8.6, colour = INK2), legend.key.size = unit(9, "pt")) +
  guides(fill = guide_legend(nrow = 2))

w <- read.delim(file.path(DATA, "windows.tsv")) %>% filter(nfrac < 0.5, class == "MSY unique")
g <- w %>%
  select(NA12878_mother, NA12879_daughter, NA12882_son, NA12886_son2, NA12877_father,
         NA12889_unrel_male, NA12891_her_father) %>%
  pivot_longer(everything(), names_to = "sample", values_to = "depth") %>%
  mutate(karyo = ifelse(grepl("mother|daughter", sample), "XX", "XY"),
         sample = sub("_.*", "", sample), depth = pmax(depth, 0.001))
g$sample <- factor(g$sample, levels = rev(c("NA12878","NA12879","NA12882","NA12886","NA12877","NA12889","NA12891")))
pD <- ggplot(g, aes(depth, sample, colour = karyo)) +
  geom_jitter(height = 0.18, size = 0.25, alpha = 0.25) +
  stat_summary(fun = median, geom = "point", size = 2.6, shape = 18) +
  geom_vline(xintercept = 0.5, linetype = "22", colour = AXISC, linewidth = 0.4) +
  annotate("text", x = Inf, y = 7.8, label = "one Y", hjust = 1, size = 3.4, colour = INK2) +
  annotate("text", x = 0.00105, y = 7.8, label = "no Y", hjust = 0, size = 3.4, colour = INK2) +
  scale_colour_manual(values = c(XX = FEMALE, XY = MALE)) +
  scale_x_log10(breaks = c(0.001, 0.01, 0.1, 0.5, 1), labels = c("0.001","0.01","0.1","0.5","1"),
                expand = expansion(mult = c(0.02, 0.06))) +
  scale_y_discrete(expand = expansion(add = c(0.6, 1.25)),
                   labels = function(x) paste(ifelse(x %in% c("NA12878", "NA12879"), "XX", "XY"), x, sep = "  ")) +
  coord_cartesian(clip = "off") +
  labs(title = "D · depth in chrY windows with no chrX counterpart",
       subtitle = "10 kb windows · diamond = median",
       x = "Y depth / autosomal depth", y = NULL) + base_theme

left  <- pA / pB + plot_layout(heights = c(0.58, 2.55))
right <- pC / pD + plot_layout(heights = c(1.35, 2.3))

fig <- (wrap_elements(full = left) | wrap_elements(full = right)) +
  plot_layout(widths = c(1, 1.18)) +
  plot_annotation(
    title = "chrY-aligned reads in an XX sample, NA12878: where they align, where they go on T2T-CHM13, and MSY depth by sample",
    subtitle = "CEPH pedigree 1463 · Platinum Pedigree DRAGEN v4.2.4 on GRCh38 · depth ratios from 10 kb windows over a 5 Mb chr20 baseline",
    theme = theme(plot.title = element_text(size = 12, colour = INK),
                  plot.subtitle = element_text(size = 8, colour = MUTED),
                  plot.background = element_rect(fill = SURFACE, colour = NA)))

ggsave(OUT, fig, width = 14.4, height = 7.6, dpi = 172, bg = SURFACE)
cat("wrote", OUT, "\n")
