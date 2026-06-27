#!/usr/bin/env Rscript
# Final Figure 1 composite = (a) study-design schematic + (b) feature flow + (c) calibration. (Vector SVG alt: figures/Figure_1a_schematic.svg, for optional BioRender import.)
suppressMessages({ library(ggplot2); library(cowplot); library(scales) })
ROOT <- "C:/Users/Bert/Downloads/CKM papers"
source(file.path(ROOT, "paper 3.eas/analysis/tools/theme_publication_ckm.R"))
H <- file.path(ROOT,"weight-loss.omics/4-layers null"); FD<-file.path(H,"figdata"); OUT<-file.path(H,"figures")
LAY <- c(Proteome="#0072B2", Transcriptome="#009E73", Metabolome="#CC79A7", Methylome="#D55E00")
BUMP <- theme(plot.title=element_text(size=10.5), axis.title=element_text(size=10), axis.text=element_text(size=9),
              legend.text=element_text(size=9), legend.title=element_text(size=9), strip.text=element_text(size=10),
              plot.subtitle=element_text(size=8.5,color="grey30"))

## (a) study-design schematic — 4-stage pipeline (boxes + arrows).
boxes <- data.frame(
  x=c(1,2.85,4.7,6.55), w=1.55, y=2, h=1.5,
  fill=c("#EAF2FB","#EAF2FB","#FFF4E8","#FFF4E8"),
  lab=c("Four molecular layers\n\nproteome · transcriptome\nmethylome · metabolome\n(every measured feature)",
        "Genetic nomination\n\ncis-MR + colocalization\nvs 8 CKM GWAS\n(q<0.10, leave-eGFR-out)",
        "Two comparison groups\n\nnominated  vs\nnon-nominated\ncomparison features",
        "Molecular response\n\n5 weight-loss & cardio-\nmetabolic interventions\nmagnitude + direction"))
sch <- ggplot(boxes) +
  geom_rect(aes(xmin=x-w/2, xmax=x+w/2, ymin=y-h/2, ymax=y+h/2, fill=I(fill)), colour="grey45", linewidth=0.4) +
  geom_text(aes(x=x, y=y, label=lab), size=2.7, lineheight=0.92) +
  annotate("segment", x=c(1.78,3.63,5.48), xend=c(2.07,3.92,5.77), y=2, yend=2,
           arrow=arrow(length=unit(2.2,"mm"), type="closed"), linewidth=0.5, colour="grey35") +
  coord_cartesian(xlim=c(0.1,7.45), ylim=c(1.0,3.0)) +
  labs(title="a  Study design: genetics-anchored nomination, then molecular-response contrast") +
  theme_void() + theme(plot.title=element_text(size=10.5, face="plain", hjust=0, margin=margin(b=3)))

## (b) feature flow
fl <- read.delim(file.path(FD,"flow.tsv")); fl$layer<-factor(fl$layer, levels=names(LAY))
fl$stage <- factor(fl$stage, levels=c("comparison","nominated","instrumented","measured"))
b <- ggplot(fl, aes(n, stage, colour=layer)) +
  geom_segment(aes(x=1, xend=n, yend=stage), linewidth=0.5) + geom_point(size=2.4) +
  geom_text(aes(label=comma(n)), hjust=-0.22, size=2.7, colour="grey20") +
  facet_wrap(~layer, ncol=4, scales="free_x") +
  scale_colour_manual(values=LAY, guide="none") + scale_x_log10(expand=expansion(mult=c(0.04,0.6))) +
  labs(title="b  Feature flow per layer (measured → instrumented → nominated / comparison)", x="features (log)", y=NULL) +
  theme_publication_ckm(legend_position="none") + BUMP + theme(axis.text.x=element_text(size=7.5))

## (c) calibration
cal <- read.delim(file.path(FD,"calibration.tsv")); cal$lab<-paste0(cal$gene," · ",cal$outcome)
cal <- cal[order(cal$neglog10q),]; cal$lab<-factor(cal$lab, levels=cal$lab)
cc <- ggplot(cal, aes(neglog10q, lab)) +
  annotate("rect", xmin=0, xmax=1, ymin=-Inf, ymax=Inf, fill="grey93") +
  geom_vline(xintercept=1, linetype="dashed", colour="grey50", linewidth=0.3) +
  geom_segment(aes(x=1, xend=neglog10q, yend=lab), colour="#0072B2", linewidth=0.5) +
  geom_point(colour="#0072B2", size=2.6) +
  labs(title="c  Calibration: canonical causal proteins recovered (all nominated, q<0.10)",
       x=expression(-log[10]~italic(q)), y=NULL) +
  coord_cartesian(clip="off") +
  theme_publication_ckm(legend_position="none") + BUMP +
  theme(plot.margin=margin(5.5, 5.5, 5.5, 12))

fig1 <- plot_grid(sch, b, cc, ncol=1, rel_heights=c(0.95, 1.15, 0.95))
ggsave(file.path(OUT,"Figure_1.pdf"), fig1, width=190, height=205, units="mm", device=cairo_pdf)
ggsave(file.path(OUT,"Figure_1.png"), fig1, width=190, height=205, units="mm", dpi=300)
cat("wrote Figure_1 (schematic + flow + calibration)\n")
