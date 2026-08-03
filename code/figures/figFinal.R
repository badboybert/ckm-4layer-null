#!/usr/bin/env Rscript
# Final Figure 1 composite = (a) study-design schematic + (b) feature flow + (c) calibration.
# Panel (a) is the adopted enhanced schematic raster (figures/Figure_1a_source.png, 2172x724, 3:1);
# the same image is deposited standalone as Figure_1a_schematic.png so embedded == standalone.
suppressMessages({ library(ggplot2); library(cowplot); library(scales); library(grid) })
ROOT <- "C:/Users/Bert/Downloads/CKM papers"
source(file.path(ROOT, "paper 3.eas/analysis/tools/theme_publication_ckm.R"))
H <- file.path(ROOT,"weight-loss.omics/4-layers null"); FD<-file.path(H,"figdata"); OUT<-file.path(H,"figures")
LAY <- c(Proteome="#0072B2", Transcriptome="#009E73", Metabolome="#CC79A7", Methylome="#D55E00")
BUMP <- theme(plot.title=element_text(size=10.5), axis.title=element_text(size=10), axis.text=element_text(size=9),
              legend.text=element_text(size=9), legend.title=element_text(size=9), strip.text=element_text(size=10),
              plot.subtitle=element_text(size=8.5,color="grey30"))

## (a) study-design schematic — adopted enhanced raster (self-contained, carries its own bold "a").
imgpath <- file.path(OUT, "Figure_1a_source.png")
stopifnot(file.exists(imgpath))
img <- png::readPNG(imgpath)
sch <- ggdraw() + draw_grob(rasterGrob(img, interpolate=TRUE, width=unit(1,"npc"), height=unit(1,"npc")))

## (b) feature flow
fl <- read.delim(file.path(FD,"flow.tsv")); fl$layer<-factor(fl$layer, levels=names(LAY))
fl$stage <- factor(fl$stage, levels=c("comparison","nominated","analysis universe","measured"))
b <- ggplot(fl, aes(n, stage, colour=layer)) +
  geom_segment(aes(x=1, xend=n, yend=stage), linewidth=0.5) + geom_point(size=2.4) +
  geom_text(aes(label=comma(n)), hjust=-0.22, size=2.7, colour="grey20") +
  facet_wrap(~layer, ncol=4, scales="free_x") +
  scale_colour_manual(values=LAY, guide="none") + scale_x_log10(expand=expansion(mult=c(0.04,0.6)), labels=scales::label_log()) +
  labs(x="features (log)", y=NULL) +
  # free_x with four log panels put the LAST tick of one panel against the FIRST of the
  # next: "10^7" and "10^0" overprinted at the transcriptome/metabolome boundary. Fewer
  # breaks plus real gutters between panels; the labels are read per panel, not compared
  # across them, so nothing is lost by thinning them.
  theme_publication_ckm(legend_position="none") + BUMP +
  scale_x_log10(expand=expansion(mult=c(0.04,0.62)), labels=scales::label_log(), n.breaks=3) +
  theme(axis.text.x=element_text(size=7.5), panel.spacing.x=unit(7,"pt"))

## (c) calibration
cal <- read.delim(file.path(FD,"calibration.tsv")); cal$lab<-paste0(cal$gene," · ",cal$outcome)
cal <- cal[order(cal$neglog10q),]; cal$lab<-factor(cal$lab, levels=cal$lab)
cc <- ggplot(cal, aes(neglog10q, lab)) +
  annotate("rect", xmin=0, xmax=1, ymin=-Inf, ymax=Inf, fill="grey93") +
  geom_vline(xintercept=1, linetype="dashed", colour="grey50", linewidth=0.3) +
  geom_segment(aes(x=1, xend=neglog10q, yend=lab), colour="#0072B2", linewidth=0.5) +
  geom_point(colour="#0072B2", size=2.6) +
  annotate("text", x=1.05, y=0.7, label="q = 0.10", hjust=0, size=2.5, colour="grey45") +
  labs(x=expression(-log[10]~italic(q)), y=NULL) +
  coord_cartesian(clip="off") +
  theme_publication_ckm(legend_position="none") + BUMP +
  theme(plot.margin=margin(5.5, 5.5, 5.5, 12))

# 183 mm wide; panel-a cell = 61 mm (= 183/3) so the 3:1 raster fills without distortion.
# labels = c("","b","c"): panel a carries its own baked-in "a" in the raster.
W_MM <- 183; RH <- c(61, 77, 64)
fig1 <- plot_grid(sch, b, cc, ncol=1, rel_heights=RH,
                  labels=c("","b","c"), label_fontface="bold", label_size=13)
ggsave(file.path(OUT,"Figure_1.pdf"), fig1, width=W_MM, height=sum(RH), units="mm", device=cairo_pdf)
ggsave(file.path(OUT,"Figure_1.png"), fig1, width=W_MM, height=sum(RH), units="mm", dpi=300, bg="white")
cat("wrote Figure_1 (enhanced raster a + vector b/c) at", W_MM, "x", sum(RH), "mm\n")
