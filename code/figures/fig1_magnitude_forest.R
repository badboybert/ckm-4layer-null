#!/usr/bin/env Rscript
# Fig 1 (panel B, the spine) — cross-layer MAGNITUDE null forest.
# Cliff's delta [bootstrap 95% CI] for all 13 layer x intervention x tissue analyses,
# grouped + coloured by layer; the lone CI excluding 0 (raw DIRECT-PLUS) flagged as the
# baseline-variance confound resolved in Fig 2. Locked project theme; vector PDF + 300dpi PNG.
# Source data: ../source_data/magnitude_effects.csv (13 panels; sign-convention-corrected).
suppressMessages({ library(ggplot2); library(cowplot); library(scales) })
ROOT <- "C:/Users/Bert/Downloads/CKM papers"
source(file.path(ROOT, "paper 3.eas/analysis/tools/theme_publication_ckm.R"))
HERE <- file.path(ROOT, "weight-loss.omics/4-layers null")
mag <- read.csv(file.path(HERE, "source_data/magnitude_effects.csv"))

# layer order (top -> bottom on the plot): proteome, transcriptome, metabolite, methylation
mag$layer <- factor(mag$layer, levels = c("methylation", "metabolite", "transcriptome", "proteome"))
mag <- mag[order(mag$layer, mag$cliffs_delta), ]
# cosmetic label tidy (kept unique — proteome keeps assay prefix to avoid collision with metabolite)
mag$lab <- mag$label
mag$lab <- gsub("(GSE84046)", "", mag$lab, fixed = TRUE)
mag$lab <- gsub("(diet+bariatric)", "(diet+bari.)", mag$lab, fixed = TRUE)
mag$lab <- trimws(mag$lab)
mag$lab <- factor(mag$lab, levels = mag$lab)
mag$excl0 <- (mag$ci_lo > 0) | (mag$ci_hi < 0)

LAYCOL <- c(proteome = "#0072B2", transcriptome = "#009E73",
            metabolite = "#CC79A7", methylation = "#D55E00")  # Okabe-Ito, color-blind safe

f1 <- ggplot(mag, aes(cliffs_delta, lab, color = layer)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.28, linewidth = 0.5) +
  geom_point(aes(shape = excl0), size = 2.2, stroke = 0.7, fill = "white") +
  scale_color_manual(values = LAYCOL, name = "Layer",
                     breaks = c("proteome", "transcriptome", "metabolite", "methylation")) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 18), guide = "none") +  # diamond = CI excludes 0
  scale_x_continuous(limits = c(-0.34, 0.36), breaks = c(-0.2, 0, 0.2)) +
  labs(x = expression("Cliff's "*delta*"   ( ← causal persist   |   causal reverse more → )"),
       y = NULL,
       title = "Genetic nomination is not consistently associated with greater molecular-response magnitude (12/13 cross δ = 0)") +
  # flag the confound cell
  annotate("segment", x = 0.16, xend = 0.075, y = "DIRECT-PLUS (diet)", yend = "DIRECT-PLUS (diet)",
           color = "grey30", linewidth = 0.3, arrow = arrow(length = unit(4, "pt"), type = "closed")) +
  annotate("text", x = 0.17, y = "DIRECT-PLUS (diet)", hjust = 0, size = 2.4, color = "grey30",
           label = "baseline-variance\nconfound (Fig 2)") +
  theme_publication_ckm(legend_position = "bottom") +
  theme(legend.key.size = unit(8, "pt"))

OUT <- file.path(HERE, "figures")
ggsave(file.path(OUT, "Fig1_magnitude_forest.pdf"), f1, width = 183, height = 95, units = "mm", device = cairo_pdf)
ggsave(file.path(OUT, "Fig1_magnitude_forest.png"), f1, width = 183, height = 95, units = "mm", dpi = 300)
cat("wrote Fig1_magnitude_forest.{pdf,png};", nrow(mag), "panels;", sum(mag$excl0), "excluding 0:",
    paste(mag$label[mag$excl0], collapse = ", "), "\n")
