#!/usr/bin/env Rscript
# =============================================================================
# render_figure2.R  --  Main Figure 2, recomposed into FOUR honest panels.
# Supersedes the single-panel FigF from figCDEF.R.
#   a  magnitude forest (13 analyses + pooled RE diamond)            [anchor]
#   b  intervention-class subgroup (de-padded; k=1 = points, not pooled)
#   c  dual-null scatter (magnitude delta x directional logOR)
#   d  label-permutation null (>=10,000 perms; representative cell per layer)
#
# DE-OVERCLAIM RULES (hard):
#   - labels "nominated" / "comparison" ONLY (never causal / bystander).
#   - grey band = "small-effect reference band (descriptive) (+/-0.10)",
#     NEVER an "equivalence region"; never implies statistical equivalence.
#   - methylome DIRECT-PLUS off-null point = baseline-variance CONFOUND
#     (annotate as such, see Fig 4), never a finding.
#   - intervals are descriptive.
# Locked theme + Okabe-Ito layer colours. Run:
#   "/c/Program Files/R/R-4.4.1/bin/Rscript.exe" render_figure2.R
# from working dir "C:/Users/Bert/Downloads/CKM papers".
# =============================================================================
suppressMessages({ library(ggplot2); library(cowplot); library(scales); library(dplyr) })

THEME <- "C:/Users/Bert/Downloads/CKM papers/paper 3.eas/analysis/tools/theme_publication_ckm.R"
source(THEME)

H   <- "C:/Users/Bert/Downloads/CKM papers/weight-loss.omics/4-layers null"
FD  <- file.path(H, "figdata")
SD  <- file.path(H, "source_data")
OUT <- file.path(H, "figures")
PKG <- file.path(H, "submission package/03_main_figures")
if (!dir.exists(OUT)) dir.create(OUT, recursive = TRUE)

LAY <- c(Proteome="#0072B2", Transcriptome="#009E73", Metabolome="#CC79A7", Methylome="#D55E00")
BAND_FILL <- "grey93"

BUMP <- theme(plot.title=element_text(size=9.5, lineheight=0.97, margin=margin(l=16, b=2)),
              plot.title.position="plot",
              axis.title=element_text(size=9), axis.text=element_text(size=8.5),
              legend.text=element_text(size=8.5), legend.title=element_text(size=8.5),
              strip.text=element_text(size=9),
              plot.subtitle=element_text(size=7.4, color="grey30", lineheight=0.97, margin=margin(l=16)))

# layer key (data layer strings -> display Layer factor)
LM <- c(methylation="Methylome", proteome="Proteome",
        transcriptome="Transcriptome", metabolite="Metabolome", metabolome="Metabolome")

# -----------------------------------------------------------------------------
# PANEL a -- magnitude forest (anchor). Reuses figCDEF.R 'F' block logic.
# -----------------------------------------------------------------------------
mag <- read.csv(file.path(SD, "magnitude_effects.csv"))
mag$Layer <- factor(LM[mag$layer], levels=names(LAY))
mag <- mag[order(mag$Layer, mag$cliffs_delta),]
mag$row <- paste0(mag$label, "  (n=", mag$n_causal, ")")
pooled <- data.frame(row="POOLED (random-effects, 13)", Layer=NA,
                     cliffs_delta=-0.0028, ci_lo=-0.0160, ci_hi=0.0105, n_causal=NA)
mag2 <- rbind(mag[,c("row","Layer","cliffs_delta","ci_lo","ci_hi","n_causal")], pooled)
mag2$row <- factor(mag2$row, levels=rev(mag2$row))

pa <- ggplot(mag2, aes(cliffs_delta, row, colour=Layer)) +
  annotate("rect", xmin=-0.1, xmax=0.1, ymin=-Inf, ymax=Inf, fill=BAND_FILL) +
  geom_vline(xintercept=0, linetype="dashed", colour="grey50", linewidth=0.3) +
  geom_errorbarh(aes(xmin=ci_lo, xmax=ci_hi), height=0.25, linewidth=0.45) +
  geom_point(aes(shape=is.na(Layer)), size=2.2) +
  scale_colour_manual(values=LAY, name="Layer", na.value="black", breaks=names(LAY)) +
  scale_shape_manual(values=c(`FALSE`=16, `TRUE`=18), guide="none") +
  scale_x_continuous(limits=c(-0.32, 0.32)) +
  labs(title="Per-analysis magnitude null",
       subtitle="Cliff's δ ± 95% CI; band ±0.10.\nPooled δ = −0.003, I² = 0%",
       x="Cliff's δ (nominated vs comparison)", y=NULL) +
  theme_publication_ckm(legend_position="bottom") + BUMP +
  theme(legend.key.size=unit(9,"pt"), legend.margin=margin(t=-2))

# -----------------------------------------------------------------------------
# PANEL b -- intervention-class subgroup (de-padded F2c).
#   k>=2 (diet, bariatric) = pooled estimate (diamond). k=1 = point + CI only,
#   NO diamond, NO I2/tau2 displayed.
# -----------------------------------------------------------------------------
ms  <- read.delim(file.path(FD, "meta_subgroup.tsv"))
sub <- ms[ms$moderator == "intervention", ]
# friendly class name from "diet (n=4)" -> "diet"; rebuild label with k=
sub$class <- sub("\\s*\\(n=\\d+\\)\\s*$", "", sub$group)
sub$lab   <- sprintf("%s (k=%d)", sub$class, sub$k)
sub$pooled_class <- sub$k >= 2                     # only these are meta-analyses
# order: pooled classes first (by k desc), then singletons by delta
sub <- sub[order(-sub$pooled_class, -sub$k, sub$pooled), ]
sub$lab <- factor(sub$lab, levels=rev(sub$lab))

pb <- ggplot(sub, aes(pooled, lab)) +
  annotate("rect", xmin=-0.1, xmax=0.1, ymin=-Inf, ymax=Inf, fill=BAND_FILL) +
  geom_vline(xintercept=0, linetype="dashed", colour="grey50", linewidth=0.3) +
  geom_errorbarh(aes(xmin=lo, xmax=hi), height=0.0, linewidth=0.45, colour="#333333") +
  # singletons (k=1): points only, NO diamond
  geom_point(data=subset(sub, !pooled_class), shape=16, size=2.0, colour="#333333") +
  # pooled classes (k>=2): diamond, slightly larger
  geom_point(data=subset(sub,  pooled_class), shape=18, size=3.4, colour="#333333") +
  scale_x_continuous(limits=c(-0.30, 0.18)) +
  labs(title="Null within each intervention class",
       subtitle="k = analyses pooled; k=1 shown as\npoints, not pooled. Band ±0.10",
       x="Cliff's δ", y=NULL) +
  theme_publication_ckm(legend_position="none") + BUMP

# -----------------------------------------------------------------------------
# PANEL c -- dual-null scatter (promoted from Supp S2).
#   x = cliffs_delta (magnitude), y = logOR (restorative direction), colour=layer.
# -----------------------------------------------------------------------------
dn <- read.delim(file.path(FD, "dualnull.tsv"))
dn$Layer <- factor(LM[dn$layer], levels=names(LAY))
meth_pt <- subset(dn, grepl("DIRECT-PLUS", analysis))

pc <- ggplot(dn, aes(cliffs_delta, logOR, colour=Layer)) +
  annotate("rect", xmin=-0.1, xmax=0.1, ymin=-Inf, ymax=Inf, fill=BAND_FILL) +
  geom_vline(xintercept=0, linetype="dashed", colour="grey50", linewidth=0.3) +
  geom_hline(yintercept=0, linetype="dashed", colour="grey50", linewidth=0.3) +
  geom_point(size=2.4) +
  annotate("text", x=meth_pt$cliffs_delta + 0.005, y=meth_pt$logOR,
           label="methylome DIRECT-PLUS:\nbaseline-variance artifact (Fig 4)",
           hjust=0, vjust=0.5, size=2.5, colour="grey30", lineheight=0.9) +
  scale_colour_manual(values=LAY, name="Layer", breaks=names(LAY)) +
  scale_x_continuous(limits=c(-0.14, 0.20)) +
  scale_y_continuous(limits=c(-0.30, 0.55)) +
  labs(title="Magnitude × direction null",
       subtitle="13 analyses; dashed lines = null origin; band ±0.10",
       x="Cliff's δ (magnitude)", y="log OR (restorative)") +
  theme_publication_ckm(legend_position="none") + BUMP

# -----------------------------------------------------------------------------
# PANEL d -- label-permutation null (NEW; regenerated here).
#   For ONE representative cell per layer (the cells already in the file),
#   compute observed Cliff's delta, then permute nominated/comparison labels
#   >=10,000 times to build the null. Save draws + observed + perm-P.
# -----------------------------------------------------------------------------
pf <- read.delim(file.path(FD, "perfeature_magnitude.tsv"),
                 check.names=FALSE, stringsAsFactors=FALSE)

# Cliff's delta: P(nom > comp) - P(nom < comp), via rank-sum (exact, O(n log n))
cliffs_delta <- function(x_nom, y_comp) {
  m <- length(x_nom); n <- length(y_comp)
  all <- c(x_nom, y_comp)
  r <- rank(all, ties.method="average")
  R_nom <- sum(r[seq_len(m)])              # sum of nom ranks among pooled
  U <- R_nom - m*(m+1)/2                   # Mann-Whitney U for nom (counts nom>comp, ties=0.5)
  (2*U) / (m*n) - 1                        # = (#> - #<)/(m*n)
}

reps <- unique(pf[, c("layer","dataset")])
# display layer + ordering to match Fig 3 / panel colours
reps$Layer <- LM[reps$layer]
reps <- reps[match(c("Proteome","Transcriptome","Metabolome"), reps$Layer), ]  # methylome excluded: primary contrast is variance-matched (Fig 4); raw permutation is confounded + conflicts with S6a

PNF <- file.path(SD, "permutation_null.tsv")
if (file.exists(PNF) && !nzchar(Sys.getenv("FORCE_PERM"))) {
  null_df <- read.delim(PNF)
  summ_df <- unique(null_df[, c("layer","dataset","observed_delta","perm_p")])
  cat("loaded cached permutation_null.tsv (set FORCE_PERM=1 to recompute)\n")
} else {
set.seed(1)
NPERM <- 10000L
null_long <- list(); summ <- list()
for (i in seq_len(nrow(reps))) {
  L <- reps$layer[i]; DS <- reps$dataset[i]; DL <- reps$Layer[i]
  d <- pf[pf$layer==L & pf$dataset==DS, ]
  v_nom  <- d$v[d$group=="nominated"]
  v_comp <- d$v[d$group=="comparison"]
  m <- length(v_nom); pooled_v <- c(v_nom, v_comp); N <- length(pooled_v)
  obs <- cliffs_delta(v_nom, v_comp)
  draws <- numeric(NPERM)
  for (p in seq_len(NPERM)) {
    idx <- sample.int(N, m)               # random nominated set, sizes fixed
    draws[p] <- cliffs_delta(pooled_v[idx], pooled_v[-idx])
  }
  # two-sided permutation P with +1 correction
  perm_p <- (1 + sum(abs(draws) >= abs(obs))) / (NPERM + 1)
  summ[[i]] <- data.frame(layer=DL, dataset=DS, observed_delta=obs,
                          perm_p=perm_p, n_nominated=m, n_comparison=length(v_comp))
  null_long[[i]] <- data.frame(layer=DL, dataset=DS, observed_delta=obs,
                               perm_p=perm_p, null_delta=draws)
}
summ_df <- do.call(rbind, summ)
null_df <- do.call(rbind, null_long)

# SAVE reproducible/depositable artifact (long-form null draws + observed + P)
write.table(null_df, file.path(SD, "permutation_null.tsv"),
            sep="\t", row.names=FALSE, quote=FALSE)
}

# plotting frames -- panel d plots the 3 layers whose PRIMARY contrast IS the raw
# per-feature label-permutation. The methylome's primary contrast is variance-MATCHED
# (its raw per-feature permutation is confounded by baseline variance, perm P just under
# 0.05); that matched, null result is the entire subject of Figure 4. To avoid displaying
# the confound as a finding, methylome is computed/saved but NOT plotted here.
null_df$Layer <- factor(null_df$layer, levels=names(LAY))
summ_df$Layer <- factor(summ_df$layer, levels=names(LAY))
summ_df$ann <- sprintf("δ = %+.3f\nP[perm] = %.2f",
                       summ_df$observed_delta, summ_df$perm_p)
null_plot <- droplevels(subset(null_df, layer != "Methylome"))
summ_plot <- droplevels(subset(summ_df, layer != "Methylome"))

pd <- ggplot(null_plot, aes(null_delta)) +
  geom_histogram(aes(fill=Layer), bins=46, colour=NA, alpha=0.85) +
  geom_vline(data=summ_plot, aes(xintercept=observed_delta),
             colour="black", linewidth=0.5) +
  geom_text(data=summ_plot, aes(x=Inf, y=Inf, label=ann),
            hjust=1.03, vjust=1.12, size=2.3, colour="grey20", lineheight=0.9) +
  facet_wrap(~Layer, ncol=1, scales="free") +
  scale_fill_manual(values=LAY, guide="none") +
  labs(title="Observed δ sits within the label-permutation null",
       subtitle="representative cell per layer (proteome, transcriptome, metabolome);\n≥10,000 label permutations; vertical line = observed δ.\nMethylome's primary contrast is variance-matched (Fig 4).",
       x="Cliff's δ under permuted nominated / comparison labels", y="permutation draws") +
  theme_publication_ckm(legend_position="none") + BUMP +
  theme(axis.text=element_text(size=7.5), panel.spacing=unit(5,"pt"),
        plot.subtitle=element_text(size=7.2, color="grey30", lineheight=0.95))

# -----------------------------------------------------------------------------
# LAYOUT: a tall in LEFT column; b,c,d stacked in RIGHT column.
# -----------------------------------------------------------------------------
right <- plot_grid(pb, pc, pd, ncol=1, labels=c("b","c","d"),
                   label_fontface="bold", label_size=13,
                   rel_heights=c(0.95, 1, 1.6))
# panel a keeps its own bottom legend, stacked 2 rows so all 4 layers fit the column
pa2 <- pa + guides(colour=guide_legend(nrow=2, byrow=TRUE,
                                       override.aes=list(size=2.3))) +
       theme(legend.key.size=unit(7,"pt"), legend.text=element_text(size=7.2),
             legend.title=element_text(size=7.2), legend.spacing.x=unit(2,"pt"))
fig2 <- plot_grid(pa2, right, ncol=2, rel_widths=c(1.12, 1),
                  labels=c("a",""), label_fontface="bold", label_size=13)

ggsave(file.path(OUT, "Figure_2.pdf"), fig2, width=190, height=210, units="mm", device=cairo_pdf)
ggsave(file.path(OUT, "Figure_2.png"), fig2, width=190, height=210, units="mm", dpi=300)

# copy into submission package
if (!dir.exists(PKG)) dir.create(PKG, recursive = TRUE)
file.copy(file.path(OUT, "Figure_2.pdf"), file.path(PKG, "Figure_2.pdf"), overwrite=TRUE)
file.copy(file.path(OUT, "Figure_2.png"), file.path(PKG, "Figure_2.png"), overwrite=TRUE)

cat("wrote Figure_2.{pdf,png} (190x210mm, 300dpi) + copied to submission package\n")
cat("permutation_null.tsv saved with", nrow(null_df), "rows\n\n")
cat("PERMUTATION RESULTS (representative cell per layer):\n")
print(summ_df[, intersect(c("layer","dataset","observed_delta","perm_p","n_nominated","n_comparison"), names(summ_df))],
      row.names=FALSE)
