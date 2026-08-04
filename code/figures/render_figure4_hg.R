#!/usr/bin/env Rscript
# Figure 4 (methylome baseline-variance confound, 4 panels) rendered with the LOCKED publication
# theme (theme_publication_ckm) for stylistic consistency with Figures 1-3,5,6, and with the
# de-overclaimed nominated/comparison labels. Faithful to the data in 4-layers null/source_data/
# and the enrichment/adjustment constants from the original generate_publication_figures.R.
# Supersedes render_figure4.py. Writes 4-layers null/figures/Figure_4.{png,pdf}.
suppressMessages({ library(ggplot2); library(cowplot); library(scales) })
ROOT <- "C:/Users/Bert/Downloads/CKM papers"
source(file.path(ROOT, "paper 3.eas/analysis/tools/theme_publication_ckm.R"))
H  <- file.path(ROOT, "weight-loss.omics/4-layers null"); SD <- file.path(H, "source_data"); OUT <- file.path(H, "figures")
th <- function(...) theme_publication_ckm(...)
# nominated = #E69F00 (amber), matching figAB.R:9 and figG.R:49, which is what Figures 3
# and 5 already draw. It was #D55E00 here -- but #D55E00 is the METHYLOME colour in every
# layer palette (figFinal/figCDEF/render_figure2/the graphical abstract), so one colour
# meant two things. #E69F00 became free when Figure 1a started reading the layer palette
# instead of carrying its own amber methylome swatch.
NOM <- "#E69F00"; CMP <- "#999999"   # nominated (amber), comparison (grey) -- Okabe-Ito

## (a) baseline-variance distribution: nominated lower-variance, two cohorts
vd <- read.csv(file.path(SD, "variance_dist_sample.csv"))
vd$group <- factor(ifelse(vd$group == "causal", "nominated", "comparison"), levels = c("comparison", "nominated"))
vmed <- aggregate(base_sd ~ dataset + group, vd, median)
sA <- ggplot(vd, aes(base_sd, color = group, fill = group)) +
  geom_density(alpha = 0.22, linewidth = 0.55) +
  geom_vline(data = vmed, aes(xintercept = base_sd, color = group), linetype = "dotted", linewidth = 0.5) +
  facet_wrap(~dataset, scales = "free", nrow = 1) +
  scale_color_manual(values = c(comparison = CMP, nominated = NOM), name = NULL) +
  scale_fill_manual(values = c(comparison = CMP, nominated = NOM), name = NULL) +
  labs(x = expression("baseline inter-individual SD ("*beta*")"), y = "density") +
  th(legend_position = "top") + theme(legend.key.size = unit(7, "pt"))

## (b) signal vanishes on adjustment
# The raw and matched points are READ from the contrast summary, at the smr_primary tier --
# the tier whose nominated count is the one Table 2 and Figure 2 print. They used to be eight
# typed literals, so nothing tied this panel to the numbers beside it, and re-running the
# engine could not update it. The "+mean" and "M-value" stages come from two separate
# hardening scripts (hardening_enrich_meanadj.py, hardening_mvalue.py) that write no file;
# they remain literals and are labelled as such until those scripts deposit their output.
.ms <- read.delim(file.path(H, "source_data", "methylation_contrast_summary.tsv"))
.ms <- .ms[.ms$tier == "smr_primary", ]
.get <- function(ds, col) {
  v <- .ms[[col]][.ms$dataset == ds]
  stopifnot(length(v) == 1)
  round(as.numeric(v), 3)
}
MEANADJ <- c(Benton = 0.883, `DIRECT-PLUS` = 0.509)   # hardening_enrich_meanadj.py
MVALUE  <- c(Benton = 0.126, `DIRECT-PLUS` = 0.067)   # hardening_mvalue.py
van <- data.frame(
  stage = factor(rep(c("raw |Δβ|", "matched\n(SD×ext)", "matched\n(+mean)", "M-value"), 2),
                 levels = c("raw |Δβ|", "matched\n(SD×ext)", "matched\n(+mean)", "M-value")),
  p = c(.get("Benton", "raw_perm_p"), .get("Benton", "matched_perm_p"),
        MEANADJ[["Benton"]], MVALUE[["Benton"]],
        .get("DIRECT-PLUS", "raw_perm_p"), .get("DIRECT-PLUS", "matched_perm_p"),
        MEANADJ[["DIRECT-PLUS"]], MVALUE[["DIRECT-PLUS"]]),
  set = rep(c("Benton", "DIRECT-PLUS"), each = 4))
cat("Fig 4b read from the contrast summary:", paste(van$set, van$stage, van$p), sep = "\n  ")
sB <- ggplot(van, aes(stage, p, color = set, group = set, shape = set)) +
  geom_hline(yintercept = 0.05, linetype = "dashed", color = "red", linewidth = 0.4) +
  geom_line(linewidth = 0.6) + geom_point(size = 2.2) +
  scale_color_manual(values = c("Benton" = NOM, "DIRECT-PLUS" = "#0072B2"), name = NULL) +
  scale_shape_manual(values = c(16, 15), name = NULL) + scale_y_continuous(limits = c(0, 1)) +
  annotate("text", x = 0.7, y = 0.14, label = "P = 0.05", color = "red", size = 2.4, hjust = 0) +
  labs(x = NULL, y = "nominated-vs-comparison perm P") +
  th(legend_position = "top") + theme(legend.key.size = unit(7, "pt"))

## (c) island/promoter enrichment
enr <- data.frame(feat = c("CpG island", "Promoter", "CpG island", "Promoter"),
                  dataset = c("DIRECT-PLUS", "DIRECT-PLUS", "Benton", "Benton"),
                  OR = c(1.21, 1.35, 1.20, 1.31), lo = c(1.08, 1.22, 1.07, 1.18), hi = c(1.36, 1.50, 1.36, 1.46))
enr$row <- factor(paste0(enr$feat, " (", enr$dataset, ")"), levels = rev(paste0(enr$feat, " (", enr$dataset, ")")))
sC <- ggplot(enr, aes(OR, row, color = dataset)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.2, linewidth = 0.5) + geom_point(size = 2.1) +
  scale_color_manual(values = c("DIRECT-PLUS" = "#0072B2", "Benton" = NOM), guide = "none") +
  scale_x_continuous(limits = c(0.95, 1.6)) +
  labs(x = "enrichment OR\n(nominated vs comparison)", y = NULL) +
  th(legend_position = "none") +
  theme(plot.margin = margin(5.5, 9, 5.5, 5.5))

## (d) matched null across datasets x tiers
sm <- read.csv(file.path(SD, "methylation_contrast_summary.tsv"), sep = "\t")
sm$tier <- factor(sm$tier, levels = c("mr_sig", "smr_primary", "smr_heidi"))
sm$dataset <- factor(sm$dataset, levels = c("DIRECT-PLUS", "PREDIMED", "Leipzig", "Benton", "DRIFT2"))
sm <- sm[!is.na(sm$tier), ]
sD <- ggplot(sm, aes(matched_perm_p, dataset, color = tier, shape = tier)) +
  geom_vline(xintercept = 0.05, linetype = "dashed", color = "red", linewidth = 0.4) +
  geom_point(size = 2, position = position_dodge(width = 0.5)) +
  scale_color_manual(values = c(mr_sig = "#6BAED6", smr_primary = "#2171B5", smr_heidi = "#08306B"),
                     name = "Nomination tier", labels = c("MR-significant", "SMR-primary", "SMR-HEIDI")) +
  scale_shape_manual(values = c(16, 17, 15), name = "Nomination tier",
                     labels = c("MR-significant", "SMR-primary", "SMR-HEIDI")) + scale_x_continuous(limits = c(0, 1)) +
  labs(x = "variance-matched perm P", y = NULL) +
  th(legend_position = "right") + theme(legend.key.size = unit(7, "pt"))

## (e) cell-composition adjustment removes the single-cohort signal (leave-eGFR-out)
##     Source: 4-layers null/supp/S10a_cellcomp_contrast.tsv (= submission package S10a).
##     Paired before->after of the variance-matched permutation P, BEFORE (matchP_unadj)
##     vs AFTER (matchP_celladj) adjusting each CpG's within-person change for the
##     within-person change in blood cell composition (EpiDISH RPC), under the
##     leave-eGFR-out nomination. One connected line per cohort x nomination tier.
##     DIRECT-PLUS's blip (broadest/mr_sig tier, P=2e-4) and its next tier (smr_primary,
##     P=0.011) rise ABOVE 0.05 after adjustment (to 0.085 and 0.46), while Leipzig and
##     DRIFT2 sit at/above 0.05 throughout -> the single-cohort signal reflects the
##     leukocyte-proportion shift that accompanies weight loss, NOT a property of
##     nominated CpGs. The DIRECT-PLUS before-point is a baseline cell-composition
##     CONFOUND, annotated as such (descriptive; never a finding).
cc <- read.csv(file.path(SD, "..", "supp", "S10a_cellcomp_contrast.tsv"), sep = "\t")
cc <- cc[cc$config == "leave_eGFR_out", ]
cc$cohort <- factor(c(directplus = "DIRECT-PLUS", leipzig = "Leipzig", drift2 = "DRIFT2")[cc$cohort],
                    levels = c("DIRECT-PLUS", "Leipzig", "DRIFT2"))
ccl <- rbind(
  data.frame(cohort = cc$cohort, tier = cc$tier, x = "before",            p = cc$matchP_unadj),
  data.frame(cohort = cc$cohort, tier = cc$tier, x = "after\ncell-comp adj", p = cc$matchP_celladj))
ccl$x <- factor(ccl$x, levels = c("before", "after\ncell-comp adj"))
ccl$grp <- paste(ccl$cohort, ccl$tier)
# split DIRECT-PLUS (the cohort carrying the blip; bold orange) from the comparison
# cohorts (Leipzig, DRIFT2; thin grey) so the before->after story reads cleanly.
ccl_cmp <- ccl[ccl$cohort != "DIRECT-PLUS", ]
ccl_dp  <- ccl[ccl$cohort == "DIRECT-PLUS", ]
# the DIRECT-PLUS broadest-tier before-point = the confounded blip to annotate
blip <- ccl_dp[ccl_dp$tier == "mr_sig" & ccl_dp$x == "before", ]
sE <- ggplot(mapping = aes(x, p, group = grp)) +
  geom_hline(yintercept = 0.05, linetype = "dashed", color = "red", linewidth = 0.4) +
  geom_line(data = ccl_cmp, aes(color = cohort), linewidth = 0.4, alpha = 0.85) +
  geom_point(data = ccl_cmp, aes(color = cohort), size = 1.5, alpha = 0.85) +
  geom_line(data = ccl_dp, color = NOM, linewidth = 0.8) +
  geom_point(data = ccl_dp, color = NOM, size = 2.3) +
  geom_point(data = blip, shape = 1, size = 5, stroke = 0.8, color = NOM) +
  scale_color_manual(values = c("Leipzig" = "#6E6E6E", "DRIFT2" = "#9A9A9A"), name = NULL,
                     breaks = c("Leipzig", "DRIFT2")) +
  scale_y_continuous(limits = c(0, 1.02), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  annotate("text", x = 1.5, y = 0.10, label = "P = 0.05", color = "red", size = 2.3, hjust = 0.5) +
  coord_cartesian(clip = "off", xlim = c(1, 2)) +
  labs(x = NULL, y = "leave-eGFR-out\nvariance-matched perm P",
       title = "Cell-composition adjustment removes the single-cohort signal",
       subtitle = "DIRECT-PLUS (orange): blip (P = 2×10⁻⁴) rises above 0.05 after adjustment.\nLeipzig & DRIFT2 (grey): null throughout.") +
  th(legend_position = "top") +
  theme(legend.key.size = unit(7, "pt"),
        plot.title = element_text(size = 8.6),
        plot.subtitle = element_text(size = 7.4),
        plot.margin = margin(5.5, 16, 5.5, 5.5))

# ---- HUMAN GENOMICS PORTRAIT LAYOUT (170 mm double-column) ----
# The canonical layout is 3 panels wide (274 x 137 mm) and is meant to be deposited as a
# rotated full-page figure. Human Genomics takes figures at 85 or 170 mm, and simply
# DECLARING the 274 mm render as 170 mm shrinks every label by 0.62x -- axis type lands
# near 5.6 pt, below what the guidelines' legibility clause allows.
# ggplot sizes text in absolute points, so re-rendering on a 170 mm canvas keeps the
# locked theme's 9 pt body type at 9 pt; only the panel boxes get smaller. To keep the
# panels from being squeezed, a-d go 2x2 and e spans the full width underneath.
sE_wide <- sE +
  labs(title = NULL,
       subtitle = "DIRECT-PLUS (orange); Leipzig & DRIFT2 (grey)") +
  theme(legend.position = "none",
        plot.title = element_text(size = 9),
        plot.subtitle = element_text(size = 8, color = "grey30"),
        plot.margin = margin(5.5, 12, 5.5, 9))
left4 <- plot_grid(sA, sB, sC, sD, labels = c("a", "b", "c", "d"),
                   label_size = 11, label_fontface = "bold", nrow = 2)
fig4 <- plot_grid(left4, sE_wide, labels = c("", "e"),
                  label_size = 11, label_fontface = "bold",
                  ncol = 1, rel_heights = c(2, 1.15))
OUTHG <- file.path(OUT, "..", "submission package human genomics", "figures_hg_src")
dir.create(OUTHG, showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(OUTHG, "Figure_4.pdf"), fig4, width = 170, height = 205, units = "mm", device = cairo_pdf)
ggsave(file.path(OUTHG, "Figure_4.png"), fig4, width = 170, height = 205, units = "mm", dpi = 300, bg = "white")
cat("wrote HG Figure_4.{png,pdf} at 170 x 205 mm, 300 dpi (portrait: a-d 2x2 + full-width e)
")
