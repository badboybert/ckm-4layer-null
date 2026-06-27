#!/usr/bin/env Rscript
# Figures C (feature-flow), D (calibration), E (RE-meta moderators), F (equivalence forest). 10pt fonts.
suppressMessages({ library(ggplot2); library(cowplot); library(scales); library(dplyr) })
ROOT <- "C:/Users/Bert/Downloads/CKM papers"
source(file.path(ROOT, "paper 3.eas/analysis/tools/theme_publication_ckm.R"))
H <- file.path(ROOT, "weight-loss.omics/4-layers null"); FD <- file.path(H, "figdata"); OUT <- file.path(H, "figures")
LAY <- c(Proteome="#0072B2", Transcriptome="#009E73", Metabolome="#CC79A7", Methylome="#D55E00")
BUMP <- theme(plot.title=element_text(size=11), axis.title=element_text(size=10), axis.text=element_text(size=9),
              legend.text=element_text(size=9), legend.title=element_text(size=9), strip.text=element_text(size=10),
              plot.subtitle=element_text(size=8.5, color="grey30"))

## ---- C: feature-flow funnel ----
fl <- read.delim(file.path(FD,"flow.tsv"))
fl$layer <- factor(fl$layer, levels=names(LAY))
fl$stage <- factor(fl$stage, levels=c("comparison","nominated","instrumented","measured"))
C <- ggplot(fl, aes(n, stage, colour=layer)) +
  geom_segment(aes(x=1, xend=n, yend=stage), linewidth=0.5) +
  geom_point(size=2.6) +
  geom_text(aes(label=comma(n)), hjust=-0.25, size=3.0, colour="grey20") +
  facet_wrap(~layer, ncol=2, scales="free_x") +
  scale_colour_manual(values=LAY, guide="none") +
  scale_x_log10(expand=expansion(mult=c(0.04,0.55))) +
  labs(title="Feature flow per layer: measured → instrumented → nominated / comparison",
       x="features (log scale)", y=NULL) +
  theme_publication_ckm(legend_position="none") + BUMP
ggsave(file.path(OUT,"FigC_featureflow.pdf"), C, width=180, height=110, units="mm", device=cairo_pdf)
ggsave(file.path(OUT,"FigC_featureflow.png"), C, width=180, height=110, units="mm", dpi=300)

## ---- D: calibration (positive controls recovered) ----
cal <- read.delim(file.path(FD,"calibration.tsv"))
cal$lab <- paste0(cal$gene, " · ", cal$outcome); cal <- cal[order(cal$neglog10q),]; cal$lab <- factor(cal$lab, levels=cal$lab)
D <- ggplot(cal, aes(neglog10q, lab)) +
  annotate("rect", xmin=0, xmax=1, ymin=-Inf, ymax=Inf, fill="grey93") +
  geom_vline(xintercept=1, linetype="dashed", colour="grey50", linewidth=0.3) +
  geom_segment(aes(x=1, xend=neglog10q, yend=lab), colour="#0072B2", linewidth=0.5) +
  geom_point(colour="#0072B2", size=2.8) +
  annotate("text", x=1.05, y=0.6, label="q = 0.10", hjust=0, size=2.8, colour="grey45") +
  labs(title="Calibration: canonical causal proteins are recovered",
       subtitle="All shown were nominated; vertical line = nomination threshold (q = 0.10)",
       x=expression(-log[10]~italic(q)~"(cis-MR vs disease outcome)"), y=NULL) +
  theme_publication_ckm(legend_position="none") + BUMP
ggsave(file.path(OUT,"FigD_calibration.pdf"), D, width=140, height=85, units="mm", device=cairo_pdf)
ggsave(file.path(OUT,"FigD_calibration.png"), D, width=140, height=85, units="mm", dpi=300)

## ---- E: random-effects moderators ----
ms <- read.delim(file.path(FD,"meta_subgroup.tsv"))
ms <- ms[ms$moderator %in% c("—","layer") | ms$moderator=="-" | ms$group=="Overall (13 analyses)" | grepl("layer",ms$moderator),]
ms <- ms[ms$moderator=="layer" | grepl("Overall",ms$group),]
ms$group <- factor(ms$group, levels=rev(ms$group))
ms$col <- ifelse(grepl("Overall",ms$group),"Overall","sub")
E <- ggplot(ms, aes(pooled, group)) +
  annotate("rect", xmin=-0.1, xmax=0.1, ymin=-Inf, ymax=Inf, fill="grey93") +
  geom_vline(xintercept=0, linetype="dashed", colour="grey50", linewidth=0.3) +
  geom_errorbarh(aes(xmin=lo, xmax=hi), height=0.18, linewidth=0.5, colour="#333333") +
  geom_point(aes(size=col), colour="#333333") +
  geom_text(aes(label=sprintf("%+.3f", pooled)), hjust=0.5, vjust=-1.1, size=2.7, colour="grey25") +
  scale_size_manual(values=c(Overall=3.6, sub=2.4), guide="none") +
  scale_x_continuous(limits=c(-0.2,0.2)) +
  labs(title="No layer subgroup departs from the null (random-effects pooled δ)",
       subtitle="Grey band = small-effect reference band (±0.10, descriptive)",
       x="pooled Cliff's δ (nominated vs comparison)", y=NULL) +
  theme_publication_ckm(legend_position="none") + BUMP
ggsave(file.path(OUT,"FigE_moderators.pdf"), E, width=150, height=80, units="mm", device=cairo_pdf)
ggsave(file.path(OUT,"FigE_moderators.png"), E, width=150, height=80, units="mm", dpi=300)

## ---- F: equivalence forest (13 cells + pooled diamond) ----
mag <- read.csv(file.path(H,"source_data/magnitude_effects.csv"))
LM <- c(methylation="Methylome", proteome="Proteome", transcriptome="Transcriptome", metabolite="Metabolome")
mag$Layer <- factor(LM[mag$layer], levels=names(LAY))
mag <- mag[order(mag$Layer, mag$cliffs_delta),]
mag$row <- paste0(mag$label, "  (n=", mag$n_causal, ")")
pooled <- data.frame(row="POOLED (random-effects, 13)", Layer=NA, cliffs_delta=-0.0028, ci_lo=-0.0160, ci_hi=0.0105, n_causal=NA)
mag2 <- rbind(mag[,c("row","Layer","cliffs_delta","ci_lo","ci_hi","n_causal")], pooled)
mag2$row <- factor(mag2$row, levels=rev(mag2$row))
F <- ggplot(mag2, aes(cliffs_delta, row, colour=Layer)) +
  annotate("rect", xmin=-0.1, xmax=0.1, ymin=-Inf, ymax=Inf, fill="grey93") +
  geom_vline(xintercept=0, linetype="dashed", colour="grey50", linewidth=0.3) +
  geom_errorbarh(aes(xmin=ci_lo, xmax=ci_hi), height=0.25, linewidth=0.45) +
  geom_point(aes(shape=is.na(Layer)), size=2.2) +
  scale_colour_manual(values=LAY, name="Layer", na.value="black", breaks=names(LAY)) +
  scale_shape_manual(values=c(`FALSE`=16,`TRUE`=18), guide="none") +
  scale_x_continuous(limits=c(-0.32,0.32)) +
  labs(title="Genetic nomination is not consistently associated\nwith greater molecular-response magnitude",
       subtitle="Cliff's δ with 95% CI; grey band = small-effect reference band (descriptive) (±0.10);\npooled δ = −0.003, I²=0%",
       x="Cliff's δ (nominated vs comparison response magnitude)", y=NULL) +
  theme_publication_ckm(legend_position="bottom") + BUMP +
  theme(legend.key.size=unit(9,"pt"), plot.title=element_text(size=10.5, lineheight=0.95))
ggsave(file.path(OUT,"FigF_equivalence_forest.pdf"), F, width=170, height=135, units="mm", device=cairo_pdf)
ggsave(file.path(OUT,"FigF_equivalence_forest.png"), F, width=170, height=135, units="mm", dpi=300)
cat("wrote FigC, FigD, FigE, FigF (pdf+png)\n")
