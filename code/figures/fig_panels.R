#!/usr/bin/env Rscript
# Fig 5 (directional restorative forest), Fig 4 (node concordance), Fig 1C (power exclusion).
# Locked project theme; vector PDF + 300dpi PNG each. Source = ../source_data/.
suppressMessages({ library(ggplot2); library(cowplot); library(scales) })
ROOT <- "C:/Users/Bert/Downloads/CKM papers"
source(file.path(ROOT, "paper 3.eas/analysis/tools/theme_publication_ckm.R"))
HERE <- file.path(ROOT, "weight-loss.omics/4-layers null")
SD <- file.path(HERE, "source_data"); OUT <- file.path(HERE, "figures")
LAYCOL <- c(proteome = "#0072B2", transcriptome = "#009E73",
            metabolite = "#CC79A7", methylation = "#D55E00", pooled = "#000000")

## ---------------- FIG 5: directional restorative-OR forest (non-robust) ----------------
mr <- read.csv(file.path(SD, "methylation_restorative_or.tsv"), sep = "\t")
g <- function(d) mr[mr$dataset == d, ]
mb <- read.csv(file.path(SD, "metabolome_restorative.tsv"), sep = "\t")  # final metabolome ORs (traceable)
mbg <- function(p) mb[mb$panel == p, ]
dir <- data.frame(
  layer = c("proteome","proteome","proteome","proteome",
            "transcriptome","transcriptome","metabolite","metabolite","metabolite",
            "methylation","methylation","methylation","methylation","methylation","pooled"),
  lab = c("Olink coloc (bariatric)","SomaScan MR (diet)","Olink MR (bariatric)","Olink EMPEROR (SGLT2i)",
          "liver MR (diet+bari.)","liver coloc",
          "Bagheri (bariatric)","BBS (bariatric)","DiRECT met. (diet)",
          "DIRECT-PLUS (diet)","PREDIMED (diet)","Leipzig (bariatric)","Benton (RYGB)","DRIFT2 (behavioral)",
          "POOLED 3-modality"),
  OR = c(2.39,1.51,1.07,1.36, 0.80,0.99,
         mbg("Bagheri (bariatric)")$OR, mbg("BBS (bariatric)")$OR, mbg("DiRECT (diet)")$OR,
         g("DIRECT-PLUS")$OR, g("PREDIMED")$OR, g("Leipzig")$OR, g("Benton(adipose)")$OR, g("DRIFT2")$OR, 1.132),
  lo = c(0.91,0.97,0.67,0.83, 0.47,0.45,
         mbg("Bagheri (bariatric)")$lo, mbg("BBS (bariatric)")$lo, mbg("DiRECT (diet)")$lo,
         g("DIRECT-PLUS")$lo, g("PREDIMED")$lo, g("Leipzig")$lo, g("Benton(adipose)")$lo, g("DRIFT2")$lo, 0.859),
  hi = c(6.27,2.37,1.72,2.23, 1.37,2.19,
         mbg("Bagheri (bariatric)")$hi, mbg("BBS (bariatric)")$hi, mbg("DiRECT (diet)")$hi,
         g("DIRECT-PLUS")$hi, g("PREDIMED")$hi, g("Leipzig")$hi, g("Benton(adipose)")$hi, g("DRIFT2")$hi, 1.493))
dir$layer <- factor(dir$layer, levels = c("pooled","methylation","metabolite","transcriptome","proteome"))
dir <- dir[order(dir$layer), ]; dir$lab <- factor(dir$lab, levels = dir$lab)
f5 <- ggplot(dir, aes(OR, lab, color = layer)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.28, linewidth = 0.5) +
  geom_point(aes(shape = layer == "pooled"), size = 2.2, stroke = 0.7, fill = "white") +
  scale_color_manual(values = LAYCOL, name = "Layer",
                     breaks = c("proteome","transcriptome","metabolite","methylation","pooled")) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 18), guide = "none") +
  scale_x_continuous(trans = "log", breaks = c(0.5,1,2,4), limits = c(0.42, 6.6)) +
  labs(x = "Restorative OR (nominated moves toward health vs comparison)", y = NULL,
       title = "Directional axis: an exploratory toward-health asymmetry (all CIs cross 1)",
       subtitle = "Olink 2.4, SomaScan 1.5 (P≈0.07); nominated-only n.s. (binomial P 0.12, 0.23); not replicated; pooled n.s.") +
  theme_publication_ckm(legend_position = "bottom") +
  theme(legend.key.size = unit(8, "pt"), plot.subtitle = element_text(size = 7, color = "grey30"))
ggsave(file.path(OUT, "Fig5_directional_forest.pdf"), f5, width = 168, height = 100, units = "mm", device = cairo_pdf)
ggsave(file.path(OUT, "Fig5_directional_forest.png"), f5, width = 168, height = 100, units = "mm", dpi = 300)

## ---------------- FIG 4: cross-layer node concordance (underpowered hint) ----------------
nd <- data.frame(
  grp = factor(c("All layer-pairs","Methylome-involving","Methylome-free"),
               levels = c("Methylome-free","Methylome-involving","All layer-pairs")),
  pct = c(54, 48, 76), lo = c(43, 36, 53), hi = c(64, 60, 90), n = c(84, 67, 17))
f4 <- ggplot(nd, aes(pct, grp)) +
  annotate("rect", xmin = 50, xmax = 65, ymin = -Inf, ymax = Inf, fill = "grey92") +
  geom_vline(xintercept = 50, linetype = "dashed", color = "grey45", linewidth = 0.3) +
  geom_vline(xintercept = 65, linetype = "dotted", color = "grey45", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.22, linewidth = 0.5, color = "#0072B2") +
  geom_point(size = 2.4, color = "#0072B2") +
  geom_text(aes(label = paste0(pct, "% (n=", n, ")")), vjust = -1.1, size = 2.5) +
  scale_x_continuous(limits = c(30, 95), breaks = c(40,50,65,80)) +
  labs(x = "Cross-layer restorative concordance (%)", y = NULL,
       title = "Node concordance is underpowered, not a finding") +
  annotate("text", x = 50, y = 0.45, label = "chance", size = 2.2, color = "grey40", hjust = 0.5) +
  annotate("text", x = 65, y = 0.45, label = "80% power", size = 2.2, color = "grey40", hjust = 0.5) +
  annotate("text", x = 95, y = "Methylome-free", hjust = 1, vjust = 2.2, size = 2.2, color = "grey30",
           label = "methylome-free 76% is underpowered (n=17)\nAND structurally confounded (methylome Δβ≈0=noise)") +
  theme_publication_ckm(legend_position = "none")
ggsave(file.path(OUT, "Fig4_node_concordance.pdf"), f4, width = 150, height = 78, units = "mm", device = cairo_pdf)
ggsave(file.path(OUT, "Fig4_node_concordance.png"), f4, width = 150, height = 78, units = "mm", dpi = 300)

## ---------------- FIG 1C: power-bounded exclusion per analysis ----------------
mag <- read.csv(file.path(SD, "magnitude_effects.csv"))
mag$Pexcl <- 100 * (pmax(abs(mag$ci_lo), abs(mag$ci_hi)) + 1) / 2  # P(reverse-more) excluded ~ |larger CI bound|
mag$layer <- factor(mag$layer, levels = c("methylation","metabolite","transcriptome","proteome"))
mag <- mag[order(mag$layer, mag$Pexcl), ]
mag$lab <- factor(mag$label, levels = mag$label)
f1c <- ggplot(mag, aes(Pexcl, lab, color = layer)) +
  geom_vline(xintercept = 50, linetype = "dashed", color = "grey50", linewidth = 0.3) +
  geom_segment(aes(x = 50, xend = Pexcl, yend = lab), linewidth = 0.5) +
  geom_point(aes(size = log10(n_causal)), show.legend = FALSE) +
  scale_color_manual(values = LAYCOL, name = "Layer",
                     breaks = c("proteome","transcriptome","metabolite","methylation")) +
  scale_size_continuous(range = c(1.2, 3.2)) +
  scale_x_continuous(limits = c(50, 84), breaks = c(50,55,60,65)) +
  labs(x = "Causal>bystander rank advantage excluded at the CI (%)", y = NULL,
       title = "Bounded exclusion: well-powered methylome excludes >53%") +
  theme_publication_ckm(legend_position = "bottom") + theme(legend.key.size = unit(8, "pt"))
ggsave(file.path(OUT, "Fig1C_power_exclusion.pdf"), f1c, width = 150, height = 95, units = "mm", device = cairo_pdf)
ggsave(file.path(OUT, "Fig1C_power_exclusion.png"), f1c, width = 150, height = 95, units = "mm", dpi = 300)

## ---------------- FIG 3: robustness (eGFR dominance + stringency-tier) ----------------
# (a) eGFR causal-set dominance (metabolome, representative of every layer)
ed <- read.csv(file.path(SD, "egfr_dominance.csv"))
ed$outcome <- factor(ed$outcome, levels = ed$outcome[order(ed$n_causal)])
f3a <- ggplot(ed, aes(n_causal, outcome, fill = quantitative)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = n_causal), hjust = -0.2, size = 2.5) +
  scale_fill_manual(values = c(yes = "#D55E00", no = "#56B4E9"), guide = "none") +
  scale_x_continuous(limits = c(0, 330), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "nominated metabolites (n)", y = NULL,
       title = "eGFR dominates nominated sets by GWAS power",
       subtitle = "set size ∝ GWAS power (ρ = 0.86), not biology\n→ leave-eGFR-out is primary") +
  coord_cartesian(clip = "off") +
  theme_publication_ckm(legend_position = "none") +
  theme(plot.title = element_text(size = 11),
        plot.subtitle = element_text(size = 8, color = "grey30"))

# (b) the null is stringency-robust (perm P across causal-stringency tiers, all > 0.05)
st <- read.csv(file.path(SD, "stringency_robustness.csv"))
st$layer <- factor(st$layer, levels = c("methylation","metabolite","transcriptome","proteome"))
st <- st[order(st$layer, st$perm_p), ]; st$tier <- factor(st$tier, levels = st$tier)
f3b <- ggplot(st, aes(perm_p, tier, color = layer)) +
  annotate("rect", xmin = 0, xmax = 0.05, ymin = -Inf, ymax = Inf, fill = "#fde0dd") +
  geom_vline(xintercept = 0.05, linetype = "dashed", color = "grey45", linewidth = 0.3) +
  geom_point(size = 2.2) +
  scale_color_manual(values = LAYCOL, name = "Layer",
                     breaks = c("proteome","transcriptome","metabolite","methylation")) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0.05, 0.25, 0.5, 0.75, 1)) +
  labs(x = "nominated-vs-comparison permutation P", y = NULL,
       title = "The null is stringency-robust",
       subtitle = "every tier × layer is null (perm P > 0.05)") +
  coord_cartesian(clip = "off") +
  theme_publication_ckm(legend_position = "bottom") +
  theme(plot.subtitle = element_text(size = 7, color = "grey30"), legend.key.size = unit(7, "pt"),
        legend.text = element_text(size = 7), legend.title = element_text(size = 7),
        axis.title.x = element_text(size = 9), plot.margin = margin(5.5, 11, 5.5, 5.5))

# SupplFig: eGFR-set dominance ONLY (single panel). The former stringency-robustness
# panel (f3b) is dropped because it duplicates main Figure 5a (same stringency_robustness.csv);
# f3b code is retained above but no longer composited into the deposited supplementary figure.
ggsave(file.path(OUT, "Fig3_robustness.pdf"), f3a, width = 120, height = 95, units = "mm", device = cairo_pdf)
ggsave(file.path(OUT, "Fig3_robustness.png"), f3a, width = 120, height = 95, units = "mm", dpi = 300)

cat("wrote Fig5_directional_forest, Fig4_node_concordance, Fig1C_power_exclusion, Fig3_robustness (pdf+png)\n")
cat("Fig5 entries:", nrow(dir), "| Fig1C panels:", nrow(mag), "| Fig3 tiers:", nrow(st),
    "all null:", all(st$perm_p > 0.05), "\n")
