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

# The two METHYLATION rows are DERIVED, not read from the CSV above. That file is
# hand-maintained with no generating engine (source_data/PROVENANCE.md says so), was last
# touched 2026-06-21, and its methylome values 0.22 / 0.07 are the v1.0 numbers
# (git 958f1dc: DIRECT-PLUS smr_primary 0.216, mr_sig 0.0675). The 2026-08-03 recompute moved
# them to 0.0652 and 0.0455 -- and 0.0455 is INSIDE the 0-0.05 band this panel shades, so the
# stale file was drawing both tiers clear of a threshold one of them does not clear.
.ms <- read.delim(file.path(H, "source_data/methylation_contrast_summary.tsv"))
.dp <- .ms[.ms$dataset == "DIRECT-PLUS", ]
stopifnot(nrow(.dp) >= 2, all(c("smr_primary", "mr_sig") %in% .dp$tier))
.npairs <- unique(.dp$n_pairs); stopifnot(length(.npairs) == 1L)
st <- st[st$layer != "methylation", ]
st <- rbind(st, data.frame(
  layer = "methylation",
  tier  = c(sprintf("variance-matched smr (n=%d)", .npairs), "variance-matched mr_sig"),
  perm_p = c(.dp$matched_perm_p[.dp$tier == "smr_primary"],
             .dp$matched_perm_p[.dp$tier == "mr_sig"])))
# Every value this panel plots must exist in a generated source file, not just be plausible.
stopifnot(all(st$perm_p[st$layer == "methylation"] %in% .ms$matched_perm_p))

st$tier <- sub("wmed-robust", "weighted-median-robust", st$tier)
st$tier <- sub("variance-matched smr", "variance-matched SMR", st$tier)
st$tier <- sub("variance-matched mr_sig", "variance-matched MR", st$tier)
st$Layer <- factor(recode(st$layer, methylation="Methylome", metabolite="Metabolome", proteome="Proteome", transcriptome="Transcriptome"), levels=names(LAY))
st <- st[order(st$Layer, st$perm_p),]; st$tier <- factor(st$tier, levels=st$tier)
a <- ggplot(st, aes(perm_p, tier, colour=Layer)) +
  annotate("rect", xmin=0, xmax=0.05, ymin=-Inf, ymax=Inf, fill="#fde0dd") +
  geom_vline(xintercept=0.05, linetype="dashed", colour="grey45", linewidth=0.3) +
  geom_point(size=2.4) +
  scale_colour_manual(values=LAY, name="Layer", breaks=names(LAY)) +
  # 0.05 and 0.50 sat close enough on this panel width to print as "0.050.50". 0.05 is the
  # threshold the shaded band marks, so it stays; the midpoint carries no meaning here.
  scale_x_continuous(limits=c(0,1), breaks=c(0.05,1), labels=c("0.05","1.00")) +
  labs(x="nominated-vs-comparison permutation P", y=NULL) +
  theme_publication_ckm(legend_position="bottom") + BUMP +
  # The 11 y-axis labels plus a RIGHT-hand legend left the 0-to-1 x-axis 11.5 mm wide on the
  # printed page, so 0.045 vs the 0.05 threshold this panel exists to show was 0.8 px.
  # Moving the legend under the panel returns roughly a third of the width to the axis.
  theme(legend.key.size=unit(8,"pt"), plot.margin=margin(14, 5.5, 5.5, 5.5))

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
  labs(x=NULL, y="cis-instrument F-statistic (log)") +
  theme_publication_ckm(legend_position="none") + BUMP

## c: baseline-property balance (proteome instrument strength, leave-eGFR-out set)
ba <- read.delim(file.path(FD,"rob_balance.tsv")); ba$group<-factor(ba$group, levels=c("nominated","comparison"))
c <- ggplot(ba, aes(group, value, fill=group)) +
  geom_violin(scale="width", linewidth=0.3, alpha=0.85, colour="grey40") +
  geom_boxplot(width=0.13, outlier.shape=NA, fill="white", linewidth=0.3) +
  scale_fill_manual(values=c(nominated="#E69F00", comparison="#BBBBBB"), guide="none") + scale_y_log10() +
  labs(x=NULL, y="cis-instrument F-statistic (log)") +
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
  labs(x=NULL, y="number of units") +
  theme_publication_ckm(legend_position="bottom") + BUMP + theme(legend.key.size=unit(9,"pt"))

G <- plot_grid(a,b,c,d, ncol=2, rel_heights=c(1,1),
               labels=c("a","b","c","d"), label_fontface="bold", label_size=12)
ggsave(file.path(OUT,"FigG_robustness_synthesis.pdf"), G, width=200, height=165, units="mm", device=cairo_pdf)
ggsave(file.path(OUT,"FigG_robustness_synthesis.png"), G, width=200, height=165, units="mm", dpi=300, bg="white")
cat("wrote FigG_robustness_synthesis\n")
