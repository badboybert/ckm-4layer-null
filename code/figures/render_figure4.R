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
NOM <- "#D55E00"; CMP <- "#999999"   # nominated (orange), comparison (grey) -- Okabe-Ito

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
  labs(x = expression("baseline inter-individual SD ("*beta*")"), y = "density", title = "Lower-variance regions") +
  th(legend_position = "top") + theme(legend.key.size = unit(7, "pt"))

## (b) signal vanishes on adjustment
van <- data.frame(
  stage = factor(rep(c("raw |Δβ|", "matched\n(SD×ext)", "matched\n(+mean)", "M-value"), 2),
                 levels = c("raw |Δβ|", "matched\n(SD×ext)", "matched\n(+mean)", "M-value")),
  p = c(0.020, 0.436, 0.883, 0.126, 0.247, 0.216, 0.509, 0.067),
  set = rep(c("Benton (adipose, RYGB)", "DIRECT-PLUS (blood, diet)"), each = 4))
sB <- ggplot(van, aes(stage, p, color = set, group = set, shape = set)) +
  geom_hline(yintercept = 0.05, linetype = "dashed", color = "red", linewidth = 0.4) +
  geom_line(linewidth = 0.6) + geom_point(size = 2.2) +
  scale_color_manual(values = c("Benton (adipose, RYGB)" = NOM, "DIRECT-PLUS (blood, diet)" = "#0072B2"), name = NULL) +
  scale_shape_manual(values = c(16, 15), name = NULL) + scale_y_continuous(limits = c(0, 1)) +
  annotate("text", x = 3.4, y = 0.085, label = "P=0.05", color = "red", size = 2.4, hjust = 0) +
  labs(x = NULL, y = "nominated-vs-comparison perm P", title = "Vanishes on adjustment") +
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
  labs(x = "enrichment OR\n(nominated vs comparison)", y = NULL, title = "Island/promoter enrichment") +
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
  scale_color_manual(values = c(mr_sig = "#6BAED6", smr_primary = "#2171B5", smr_heidi = "#08306B"), name = "tier") +
  scale_shape_manual(values = c(16, 17, 15), name = "tier") + scale_x_continuous(limits = c(0, 1)) +
  labs(x = "variance-matched perm P", y = NULL, title = "Matched null (all cells)") +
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
  scale_color_manual(values = c("Leipzig" = "#9A9A9A", "DRIFT2" = "#C4C4C4"), name = NULL,
                     breaks = c("Leipzig", "DRIFT2")) +
  scale_y_continuous(limits = c(0, 1.02), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  annotate("text", x = 2, y = 0.05, label = "P = 0.05", color = "red", size = 2.3, hjust = 1, vjust = -0.6) +
  coord_cartesian(clip = "off", xlim = c(1, 2)) +
  labs(x = NULL, y = "leave-eGFR-out\nvariance-matched perm P",
       title = "Cell-composition adjustment removes the single-cohort signal",
       subtitle = "DIRECT-PLUS (orange): blip (P = 2×10⁻⁴) rises above 0.05 after adjustment.\nLeipzig & DRIFT2 (grey): null throughout.") +
  th(legend_position = "top") +
  theme(legend.key.size = unit(7, "pt"),
        plot.title = element_text(size = 8.6),
        plot.subtitle = element_text(size = 7.4),
        plot.margin = margin(5.5, 16, 5.5, 5.5))

# ---- CANONICAL LANDSCAPE LAYOUT ----
# a-d as a 2x2 block at ORIGINAL size (left block ~183 x 137 mm, panels ~91 x 68 mm
# each, UNCHANGED); panel e as a full-height TALL right column (~91 mm wide x 137 mm
# tall = 1 wide x 2 tall) so the before->after cell-composition lines are not flattened.
# 3-panel-wide landscape (~274 x 137 mm), best deposited as a rotated full-page figure.
# CONSISTENCY: e uses the SAME locked-theme body sizes as a-d -- title 9 pt, subtitle
# 8 pt, axis text/title & legend 9 pt; panel labels 11 pt bold (theme_publication_ckm).
sE_tall <- sE +
  labs(title = "Cell composition removes\nthe single-cohort signal",
       subtitle = "DIRECT-PLUS (orange); Leipzig & DRIFT2 (grey)") +
  theme(legend.position = "none",
        plot.title = element_text(size = 9),
        plot.subtitle = element_text(size = 8, color = "grey30"),
        plot.margin = margin(5.5, 12, 5.5, 9))
left4 <- plot_grid(sA, sB, sC, sD, labels = c("a", "b", "c", "d"),
                   label_size = 11, label_fontface = "bold", nrow = 2)
fig4 <- plot_grid(left4, sE_tall, labels = c("", "e"),
                  label_size = 11, label_fontface = "bold",
                  ncol = 2, rel_widths = c(2, 1.0))
ggsave(file.path(OUT, "Figure_4.pdf"), fig4, width = 274, height = 137, units = "mm", device = cairo_pdf)
ggsave(file.path(OUT, "Figure_4.png"), fig4, width = 274, height = 137, units = "mm", dpi = 300)
cat("wrote Figure_4.{png,pdf} (landscape: a-d 2x2 original size + tall e; harmonised 9/8/11 sizes)\n")
