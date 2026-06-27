#!/usr/bin/env Rscript
# Figure G: Tier-2 robustness synthesis. (a) nomination-stringency (b) instrument strength + multi-signal
# (c) baseline-property balance (d) dependence/clustering. 10pt fonts.
suppressMessages({ library(ggplot2); library(cowplot); library(scales); library(dplyr) })
ROOT <- "C:/Users/Bert/Downloads/CKM papers"
source(file.path(ROOT, "paper 3.eas/analysis/tools/theme_publication_ckm.R"))
H <- file.path(ROOT,"weight-loss.omics/4-layers null"); FD<-file.path(H,"figdata"); OUT<-file.path(H,"figures")
LAY <- c(Proteome="#0072B2", Transcriptome="#009E73", Metabolome="#CC79A7", Methylome="#D55E00")
BUMP <- theme(plot.title=element_text(size=10.5), axis.title=element_text(size=10), axis.text=element_text(size=9),
              legend.text=element_text(size=9), legend.title=element_text(size=9), plot.subtitle=element_text(size=8.5,color="grey30"))

## a: nomination-stringency robustness (perm P across tiers x layer)
st <- read.csv(file.path(H,"source_data/stringency_robustness.csv"))
st$Layer <- factor(recode(st$layer, methylation="Methylome", metabolite="Metabolome", proteome="Proteome", transcriptome="Transcriptome"), levels=names(LAY))
st <- st[order(st$Layer, st$perm_p),]; st$tier <- factor(st$tier, levels=st$tier)
a <- ggplot(st, aes(perm_p, tier, colour=Layer)) +
  annotate("rect", xmin=0, xmax=0.05, ymin=-Inf, ymax=Inf, fill="#fde0dd") +
  geom_vline(xintercept=0.05, linetype="dashed", colour="grey45", linewidth=0.3) +
  geom_point(size=2.4) +
  scale_colour_manual(values=LAY, name="Layer", breaks=names(LAY)) +
  scale_x_continuous(limits=c(0,1), breaks=c(0.05,0.5,1)) +
  labs(title="a  Robust across stringency tiers", x="nominated-vs-comparison permutation P", y=NULL) +
  theme_publication_ckm(legend_position="right") + BUMP + theme(legend.key.size=unit(8,"pt"))

## b: instrument strength + multi-signal
iF <- read.delim(file.path(FD,"rob_instrF.tsv")); iF$layer<-factor(iF$layer, levels=c("Proteome","Metabolome"))
su <- read.delim(file.path(FD,"rob_instr_summary.tsv"))
b <- ggplot(iF, aes(layer, F, fill=layer)) +
  geom_violin(scale="width", linewidth=0.3, alpha=0.85, colour="grey40") +
  geom_boxplot(width=0.12, outlier.shape=NA, fill="white", linewidth=0.3) +
  geom_hline(yintercept=10, linetype="dotted", colour="grey45", linewidth=0.3) +
  scale_fill_manual(values=LAY, guide="none") + scale_y_log10() +
  annotate("text", x=1, y=14, label="100% F>10", size=2.6, colour="grey25", vjust=1) +
  annotate("text", x=2, y=14, label="100% F>10", size=2.6, colour="grey25", vjust=1) +
  labs(title="b  Instruments are strong (F-stat, log)",
       subtitle="72% of proteome loci are multi-signal\n(coloc.abf caveat — MR-tier also null)",
       x=NULL, y="cis-instrument F-statistic") +
  theme_publication_ckm(legend_position="none") + BUMP

## c: baseline-property balance (proteome instrument strength, leave-eGFR-out set)
ba <- read.delim(file.path(FD,"rob_balance.tsv")); ba$group<-factor(ba$group, levels=c("nominated","comparison"))
c <- ggplot(ba, aes(group, value, fill=group)) +
  geom_violin(scale="width", linewidth=0.3, alpha=0.85, colour="grey40") +
  geom_boxplot(width=0.13, outlier.shape=NA, fill="white", linewidth=0.3) +
  scale_fill_manual(values=c(nominated="#E69F00", comparison="#BBBBBB"), guide="none") + scale_y_log10() +
  labs(title="c  Baseline-property balance (proteome)",
       subtitle="Nominated proteins are better-instrumented\n(median F 800 vs 373; MWU P<0.001) — disclosed",
       x=NULL, y="cis-instrument F-statistic (log)") +
  theme_publication_ckm(legend_position="none") + BUMP

## d: dependence / clustering (features vs effective independent units)
un <- read.delim(file.path(FD,"rob_units.tsv"))
ud <- bind_rows(
  transform(un[c("layer","features")], kind="features", n=un$features),
  transform(un[c("layer","eff_units")], kind="independent loci/genes", n=un$eff_units))
ud$layer <- factor(ud$layer, levels=c("Proteome","Metabolome")); ud$kind<-factor(ud$kind, levels=c("features","independent loci/genes"))
d <- ggplot(ud, aes(layer, n, fill=kind)) +
  geom_col(position=position_dodge(0.7), width=0.62) +
  geom_text(aes(label=comma(n)), position=position_dodge(0.7), vjust=-0.4, size=2.7) +
  scale_fill_manual(values=c("features"="#999999","independent loci/genes"="#0072B2"), name=NULL) +
  scale_y_continuous(expand=expansion(mult=c(0,0.18))) +
  labs(title="d  Dependence-aware resampling unit", subtitle="690 metabolites → 454 metaboQTL genes (0.66×)",
       x=NULL, y="number of units") +
  theme_publication_ckm(legend_position="bottom") + BUMP + theme(legend.key.size=unit(9,"pt"))

g <- plot_grid(a,b,c,d, ncol=2, rel_heights=c(1,1))
title <- ggdraw()+draw_label("The null is robust to nomination stringency, instrument strength, baseline balance, and feature dependence",
                             fontface="bold", size=11, x=0.5, hjust=0.5)
G <- plot_grid(title, g, ncol=1, rel_heights=c(0.05,1))
ggsave(file.path(OUT,"FigG_robustness_synthesis.pdf"), G, width=200, height=165, units="mm", device=cairo_pdf)
ggsave(file.path(OUT,"FigG_robustness_synthesis.png"), G, width=200, height=165, units="mm", dpi=300)
cat("wrote FigG_robustness_synthesis\n")
