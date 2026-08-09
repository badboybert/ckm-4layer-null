#!/usr/bin/env Rscript
# =============================================================================
# render_figure2_2x2.R  --  ALTERNATIVE Figure 2 layout for side-by-side review.
# Same four panels as render_figure2.R, but arranged as a 2x2 grid:
#     [ a magnitude forest ][ b intervention subgroup ]
#     [ c dual-null scatter ][ d permutation null (facets horizontal) ]
#   + one shared layer legend at the bottom.
# Goal: shorter overall figure; panel a no longer a full-height left column.
# Writes Figure_2_2x2.{pdf,png}.  Does NOT touch the submission package.
# Run: "/c/Program Files/R/R-4.4.1/bin/Rscript.exe" render_figure2_2x2.R   (cwd = repo root)
# =============================================================================
suppressMessages({ library(ggplot2); library(cowplot); library(scales); library(dplyr) })

THEME <- "C:/Users/Bert/Downloads/CKM papers/paper 3.eas/analysis/tools/theme_publication_ckm.R"
source(THEME)

H   <- "C:/Users/Bert/Downloads/CKM papers/weight-loss.omics/4-layers null"
FD  <- file.path(H, "figdata")
SD  <- file.path(H, "source_data")
OUT <- file.path(H, "figures")

LAY <- c(Proteome="#0072B2", Transcriptome="#009E73", Metabolome="#CC79A7", Methylome="#D55E00")
BAND_FILL <- "grey93"

BUMP <- theme(plot.title=element_text(size=9.5, lineheight=0.97, margin=margin(l=16, b=2)),
              plot.title.position="plot",
              axis.title=element_text(size=9), axis.text=element_text(size=8.5),
              legend.text=element_text(size=8.5), legend.title=element_text(size=8.5),
              strip.text=element_text(size=9),
              plot.subtitle=element_text(size=7.4, color="grey30", lineheight=0.97, margin=margin(l=16)))

LM <- c(methylation="Methylome", proteome="Proteome",
        transcriptome="Transcriptome", metabolite="Metabolome", metabolome="Metabolome")

# --- PANEL a -- magnitude forest -------------------------------------------------
mag <- read.csv(file.path(SD, "magnitude_effects.csv"))
mag$Layer <- factor(LM[mag$layer], levels=names(LAY))
mag <- mag[order(mag$Layer, mag$cliffs_delta),]
mag$row <- paste0(mag$label, "  (n=", mag$n_causal, ")")
# READ, never typed. These were hardcoded at the pre-fix values and survived a re-render of
# this very script -- regenerating a figure cannot move a literal, so panel a went on printing
# the retired pooled estimate while every other surface carried the new one.
.pool <- read.delim(file.path(SD, "pooled_delta.tsv"))
stopifnot(nrow(.pool) == 1L, .pool$k == nrow(mag))
.mn <- function(x) sub("-", "−", sprintf("%+.3f", x))
pooled <- data.frame(row=sprintf("POOLED (random-effects, %d)", .pool$k), Layer=NA,
                     cliffs_delta=.pool$pooled_delta, ci_lo=.pool$ci_lo,
                     ci_hi=.pool$ci_hi, n_causal=NA)
mag2 <- rbind(mag[,c("row","Layer","cliffs_delta","ci_lo","ci_hi","n_causal")], pooled)
mag2$row <- factor(mag2$row, levels=rev(mag2$row))

pa <- ggplot(mag2, aes(cliffs_delta, row, colour=Layer)) +
  annotate("rect", xmin=-0.1, xmax=0.1, ymin=-Inf, ymax=Inf, fill=BAND_FILL) +
  geom_vline(xintercept=0, linetype="dashed", colour="grey50", linewidth=0.3) +
  geom_errorbarh(aes(xmin=ci_lo, xmax=ci_hi), height=0.25, linewidth=0.45) +
  geom_point(aes(shape=is.na(Layer)), size=2.0) +
  geom_point(data=subset(mag2, is.na(Layer)), shape=18, size=4.0, colour="black") +
  # The callout sits BELOW the pooled diamond, in space made for it, not over the forest.
  # At y=4.6 it covered the Leipzig (bariatric) row completely -- point estimate and CI
  # both invisible -- and clipped DRIFT2, so a panel captioned "all 13 analyses" showed 12.
  scale_y_discrete(expand=expansion(add=c(1.35, 0.6))) +
  annotate("label", x=-0.30, y=0.35,
           label=sprintf("Pooled δ = %s\n[%s, %s]; I² = %.0f%%",
                         .mn(.pool$pooled_delta), .mn(.pool$ci_lo), .mn(.pool$ci_hi),
                         .pool$I2_pct),
           hjust=0, vjust=0.5, size=2.5, fill="white", colour="grey20",
           label.size=0.3, label.r=unit(1.5,"pt"), lineheight=0.9) +
  scale_colour_manual(values=LAY, name="Layer", na.value="black", breaks=names(LAY), limits=names(LAY)) +
  scale_shape_manual(values=c(`FALSE`=16, `TRUE`=18), guide="none") +
  scale_x_continuous(limits=c(-0.32, 0.32)) +
  labs(x="Cliff's δ (nominated vs comparison)", y=NULL) +
  theme_publication_ckm(legend_position="bottom") + BUMP +
  theme(axis.text.y=element_text(size=7.4))

# --- PANEL b -- intervention-class subgroup -------------------------------------
ms  <- read.delim(file.path(FD, "meta_subgroup.tsv"))
sub <- ms[ms$moderator == "intervention", ]
sub$class <- sub("\\s*\\(n=\\d+\\)\\s*$", "", sub$group)
sub$lab   <- sprintf("%s (k=%d)", sub$class, sub$k)
sub$pooled_class <- sub$k >= 2
sub <- sub[order(-sub$pooled_class, -sub$k, sub$pooled), ]
sub$lab <- factor(sub$lab, levels=rev(sub$lab))

pb <- ggplot(sub, aes(pooled, lab)) +
  annotate("rect", xmin=-0.1, xmax=0.1, ymin=-Inf, ymax=Inf, fill=BAND_FILL) +
  geom_vline(xintercept=0, linetype="dashed", colour="grey50", linewidth=0.3) +
  geom_errorbarh(aes(xmin=lo, xmax=hi), height=0.0, linewidth=0.45, colour="#333333") +
  geom_point(data=subset(sub, !pooled_class), shape=16, size=2.0, colour="#333333") +
  geom_point(data=subset(sub,  pooled_class), shape=18, size=3.4, colour="#333333") +
  scale_x_continuous(limits=c(-0.30, 0.18)) +
  labs(x="Cliff's δ", y=NULL) +
  theme_publication_ckm(legend_position="none") + BUMP

# --- PANEL c -- dual-null scatter ------------------------------------------------
dn <- read.delim(file.path(FD, "dualnull.tsv"))
dn$Layer <- factor(LM[dn$layer], levels=names(LAY))
meth_pt <- subset(dn, grepl("DIRECT-PLUS", analysis))

pc <- ggplot(dn, aes(cliffs_delta, logOR, colour=Layer)) +
  annotate("rect", xmin=-0.1, xmax=0.1, ymin=-Inf, ymax=Inf, fill=BAND_FILL) +
  geom_vline(xintercept=0, linetype="dashed", colour="grey50", linewidth=0.3) +
  geom_hline(yintercept=0, linetype="dashed", colour="grey50", linewidth=0.3) +
  geom_point(size=2.4) +
  # The leader used to end at (0.0, 0.44), which is 20 px from the SomaScan/DiRECT proteome
  # marker at (-0.004, +0.412) -- inside its own radius, so the line read as a connector
  # between a proteome and a methylome analysis. Routed to the empty upper-right instead.
  annotate("segment", x=meth_pt$cliffs_delta, y=meth_pt$logOR, xend=0.09, yend=0.29,
           colour="grey55", linewidth=0.3) +
  annotate("text", x=0.09, y=0.36, label="DIRECT-PLUS\n(variance; Fig 4)",
           hjust=0.5, vjust=0.5, size=2.2, colour="grey30", lineheight=0.9) +
  scale_colour_manual(values=LAY, name="Layer", breaks=names(LAY), limits=names(LAY), na.value="black", guide="none") +
  scale_x_continuous(limits=c(-0.14, 0.15)) +
  scale_y_continuous(limits=c(-0.30, 0.55)) +
  labs(x="Cliff's δ (magnitude)", y="log OR (restorative)") +
  theme_publication_ckm(legend_position="none") + BUMP

# --- PANEL d -- label-permutation null (HORIZONTAL facets for the 2x2 cell) ------
pf <- read.delim(file.path(FD, "perfeature_magnitude.tsv"), check.names=FALSE, stringsAsFactors=FALSE)
PNF <- file.path(SD, "permutation_null.tsv")
stopifnot(file.exists(PNF))
null_df <- read.delim(PNF)
summ_df <- unique(null_df[, c("layer","dataset","observed_delta","perm_p")])

null_df$Layer <- factor(null_df$layer, levels=names(LAY))
summ_df$Layer <- factor(summ_df$layer, levels=names(LAY))
summ_df$ann <- sprintf("δ = %+.3f", summ_df$observed_delta)
null_plot <- droplevels(subset(null_df, layer != "Methylome"))
summ_plot <- droplevels(subset(summ_df, layer != "Methylome"))

pd <- ggplot(null_plot, aes(null_delta)) +
  geom_histogram(aes(fill=Layer), bins=40, colour=NA, alpha=0.85) +
  geom_vline(data=summ_plot, aes(xintercept=observed_delta), colour="black", linewidth=0.5) +
  geom_text(data=summ_plot, aes(x=Inf, y=Inf, label=ann),
            hjust=1.04, vjust=1.15, size=2.0, colour="grey20", lineheight=0.9) +
  facet_wrap(~Layer, nrow=1, scales="free_y") +
  scale_fill_manual(values=LAY, guide="none") +
  labs(x="Cliff's δ under permuted nominated / comparison labels", y="Permutation draws") +
  theme_publication_ckm(legend_position="none") + BUMP +
  theme(axis.text=element_text(size=8), panel.spacing=unit(7,"pt"),
        plot.subtitle=element_text(size=7.0, color="grey30", lineheight=0.95))

# --- 2x2 ASSEMBLY: independent rows (cowplot) so panel a's wide forest labels do NOT
#     push panel c's plot to the right (the dead-space the aligned patchwork design caused).
#     Each row fills its own width; shared bottom legend via the ggplot-4-safe extractor.
# manual horizontal legend strip (robust: ggplot-4 guide extraction drops the text labels)
leg_df <- data.frame(x=c(1, 2.35, 3.8, 5.2), Layer=factor(names(LAY), levels=names(LAY)))
legend <- ggplot(leg_df, aes(x, 0, colour=Layer)) +
  geom_point(size=2.8) +
  geom_text(aes(label=Layer), hjust=0, nudge_x=0.07, size=2.9, colour="grey15") +
  scale_colour_manual(values=LAY, guide="none") +
  scale_x_continuous(limits=c(0.6, 6.4)) +
  coord_cartesian(clip="off") + theme_void()
# top margins (t=14/12) keep the bold panel letters clear of the first row label,
# which now reaches the panel top after the in-image titles were removed.
pa_nl <- pa + theme(legend.position="none", plot.margin=margin(t=14, r=3, b=2, l=12))
pb_nl <- pb + theme(plot.margin=margin(t=14, r=9, b=2, l=3))
pc_nl <- pc + theme(plot.margin=margin(t=12, r=3, b=2, l=3))
pd_nl <- pd + theme(plot.margin=margin(t=12, r=9, b=2, l=3))
top <- plot_grid(pa_nl, pb_nl, ncol=2, rel_widths=c(1.06, 1),
                 labels=c("a","b"), label_fontface="bold", label_size=13)
bot <- plot_grid(pc_nl, pd_nl, ncol=2, rel_widths=c(0.9, 1.4),
                 labels=c("c","d"), label_fontface="bold", label_size=13)
body <- plot_grid(top, bot, ncol=1, rel_heights=c(1.42, 1))
fig2 <- plot_grid(body, legend, ncol=1, rel_heights=c(1, 0.05))

# This 2x2 layout is now the canonical Figure 2 (supersedes the full-height-left render_figure2.R).
PKG <- file.path(H, "submission package", "03_main_figures")
ggsave(file.path(OUT, "Figure_2.pdf"), fig2, width=190, height=168, units="mm", device=cairo_pdf)
ggsave(file.path(OUT, "Figure_2.png"), fig2, width=190, height=168, units="mm", dpi=300, bg="white")
file.copy(file.path(OUT, "Figure_2.pdf"), file.path(PKG, "Figure_2.pdf"), overwrite=TRUE)
file.copy(file.path(OUT, "Figure_2.png"), file.path(PKG, "Figure_2.png"), overwrite=TRUE)
cat("wrote Figure_2.{pdf,png} (190x168mm, 2x2) + copied to submission package\n")
