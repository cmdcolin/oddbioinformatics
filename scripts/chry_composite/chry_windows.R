#!/usr/bin/env Rscript
# chry_windows.R — builds img/chry_windows.png
#
# Depth in 200 bp bins across three 100 kb chrY windows for NA12878 (XX) and
# NA12882 (XY): PAR1 from reads realigned to a reference that keeps chrY PAR,
# a beta satellite window and a window of unique male-specific sequence.
#
#   usage:  Rscript chry_windows.R [data_dir] [output.png]

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
DATA <- if (length(args) >= 1) args[1] else "data"
OUT  <- if (length(args) >= 2) args[2] else "chry_windows.png"

FLOOR <- 0.002
SURFACE <- "#fcfcfb"; INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
GRIDC <- "#e1e0d9"
MALE <- "#2a78d6"; FEMALE <- "#eb6834"

auto <- read.delim(file.path(DATA, "counts.tsv"), header = FALSE,
                   col.names = c("sample", "reads", "q30", "auto"))

WINDOWS <- c(PAR1 = "PAR1 · chrY:1.50–1.60 Mb\nreference keeps both copies of PAR",
             beta_satellite = "Beta satellite · chrY:11.30–11.40 Mb\narrays also on the acrocentric chromosomes",
             MSY = "Male-specific region · chrY:14.00–14.10 Mb\nunique sequence")
SAMPLES <- c(NA12882_son = "XY  NA12882", NA12878_mother = "XX  NA12878")

d <- read.delim(file.path(DATA, "windows_perbase.tsv")) %>%
  inner_join(auto, by = "sample") %>%
  mutate(rel = pmax(depth / auto, FLOOR),
         window = factor(WINDOWS[window], levels = WINDOWS),
         sample = factor(SAMPLES[sample], levels = SAMPLES))

fig <- ggplot(d, aes(offset_kb, rel, colour = sample, fill = sample)) +
  geom_ribbon(aes(ymin = FLOOR, ymax = rel), alpha = 0.3, colour = NA) +
  geom_line(linewidth = 0.45) +
  geom_hline(yintercept = 0.5, linetype = "22", colour = MUTED, linewidth = 0.35) +
  facet_wrap(~window, nrow = 1) +
  scale_colour_manual(values = c(MALE, FEMALE), name = NULL) +
  scale_fill_manual(values = c(MALE, FEMALE), name = NULL) +
  scale_y_log10(limits = c(FLOOR, 300), breaks = c(0.01, 0.1, 0.5, 1, 10, 100),
                labels = c("0.01", "0.1", "0.5", "1", "10", "100")) +
  scale_x_continuous(breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
  labs(subtitle = "Depth in 200 bp bins ÷ autosomal mean, log axis · dashed line: one copy (0.5x) · Platinum Pedigree DRAGEN v4.2.4 on GRCh38",
       x = "position within window (kb)", y = "depth ÷ autosomal mean") +
  theme_minimal(base_size = 12) +
  theme(plot.background = element_rect(fill = SURFACE, colour = NA),
        panel.background = element_rect(fill = SURFACE, colour = NA),
        panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = GRIDC, linewidth = 0.3),
        axis.text = element_text(colour = MUTED), axis.title = element_text(colour = INK2),
        strip.text = element_text(colour = INK, size = 11.5, hjust = 0),
        plot.subtitle = element_text(colour = INK2, size = 10.5),
        legend.position = "bottom", legend.text = element_text(colour = INK2, size = 11),
        panel.spacing.x = unit(18, "pt"))

ggsave(OUT, fig, width = 14.4, height = 5.2, dpi = 120, bg = SURFACE)
cat("wrote", OUT, "\n")
