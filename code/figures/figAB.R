#!/usr/bin/env Rscript
# Figure A: absolute responsiveness (nominated features DO respond, not preferentially).
# Figure B: dual-null per-analysis scatter (magnitude δ x directional log-OR), all at the null origin.
suppressMessages({ library(ggplot2); library(cowplot); library(scales); library(dplyr) })
ROOT <- "C:/Users/Bert/Downloads/CKM papers"
source(file.path(ROOT, "paper 3.eas/analysis/tools/theme_publication_ckm.R"))
HERE <- file.path(ROOT, "weight-loss.omics/4-layers null")
FD <- file.path(HERE, "figdata"); OUT <- file.path(HERE, "figures")
OK <- c(nominated = "#E69F00", comparison = "#BBBBBB")  # amber vs grey; avoids Fig B layer-blue collision
LAYCOL <- c(proteome = "#0072B2", transcriptome = "#009E73", metabolome = "#CC79A7", methylation = "#D55E00")

## ================= FIGURE A: absolute responsiveness =================
pf <- read.delim(file.path(FD, "perfeature_magnitude.tsv"))
pf$group <- factor(pf$group, levels = c("nominated", "comparison"))
lay_order <- c("proteome", "transcriptome", "metabolome", "methylation")
panel_title <- c(proteome = "Proteome — SomaScan / DiRECT (diet)",
                 transcriptome = "Transcriptome — liver (diet+bariatric)",
                 metabolome = "Metabolome — By-Band-Sleeve (bariatric)",
                 methylation = "Methylome — DIRECT-PLUS (diet)")
yl <- c(proteome = "|response|  (SD units)", transcriptome = "|response|  (log2 FC)",
        metabolome = "|response|  (SD units)", methylation = "|response|  (|Δβ|)")

# per-panel responsive % (rev_p<0.05) + medians for annotation
ann <- pf %>% group_by(layer, group) %>%
  summarise(med = median(v, na.rm = TRUE),
            resp = ifelse(all(is.na(rev_p)), NA_real_, mean(rev_p < 0.05, na.rm = TRUE)),
            n = sum(!is.na(v)), .groups = "drop")

mk_panel <- function(L) {
  d <- pf[pf$layer == L, ]
  a <- ann[ann$layer == L, ]
  lab <- sapply(c("nominated", "comparison"), function(g) {
    r <- a[a$group == g, ]
    rp <- if (is.na(r$resp)) "" else sprintf(", %d%% resp.", round(100 * r$resp))
    sprintf("%s\n(n=%d%s)", g, r$n, rp)
  })
  ggplot(d, aes(group, v, fill = group)) +
    geom_violin(scale = "width", width = 0.85, linewidth = 0.3, alpha = 0.85, colour = "grey40") +
    geom_boxplot(width = 0.14, outlier.shape = NA, linewidth = 0.3, fill = "white", alpha = 0.9) +
    scale_fill_manual(values = OK, guide = "none") +
    scale_x_discrete(labels = lab) +
    labs(title = panel_title[[L]], x = NULL, y = yl[[L]]) +
    theme_publication_ckm(legend_position = "none") +
    theme(plot.title = element_text(size = 10), axis.title = element_text(size = 10),
          axis.text.x = element_text(size = 9), axis.text.y = element_text(size = 9))
}
panels <- lapply(lay_order, mk_panel)
figA_grid <- plot_grid(plotlist = panels, ncol = 2, labels = letters[1:4], label_size = 12, label_fontface = "bold")
figA_title <- ggdraw() + draw_label(
  "Nominated features respond similarly to comparison features",
  fontface = "bold", size = 12, x = 0.5, hjust = 0.5)
figA <- plot_grid(figA_title, figA_grid, ncol = 1, rel_heights = c(0.07, 1))
ggsave(file.path(OUT, "FigA_responsiveness.pdf"), figA, width = 180, height = 150, units = "mm", device = cairo_pdf)
ggsave(file.path(OUT, "FigA_responsiveness.png"), figA, width = 180, height = 150, units = "mm", dpi = 300)

## ================= FIGURE B: dual-null scatter =================
dn <- read.delim(file.path(FD, "dualnull.tsv"))
dn$layer <- factor(dn$layer, levels = c("proteome", "transcriptome", "metabolome", "methylation"))
figB <- ggplot(dn, aes(cliffs_delta, logOR, colour = layer)) +
  annotate("rect", xmin = -0.1, xmax = 0.1, ymin = log(0.8), ymax = log(1.25),
           fill = "grey92", alpha = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = d_lo, xmax = d_hi), height = 0, linewidth = 0.4, alpha = 0.7) +
  geom_errorbar(aes(ymin = logOR_lo, ymax = logOR_hi), width = 0, linewidth = 0.4, alpha = 0.7) +
  geom_point(size = 2.4, stroke = 0.6) +
  # the two explained outliers, annotated manually
  annotate("segment", x = 0.033, y = log(1.078), xend = 0.055, yend = log(1.42),
           colour = "grey55", linewidth = 0.3) +
  annotate("text", x = 0.055, y = log(1.5), hjust = 0, vjust = 0, size = 2.2, colour = "grey25",
           lineheight = 0.85, label = "DIRECT-PLUS: raw\nvariance-confound\n(null after matching)") +
  annotate("segment", x = 0.0019, y = log(0.905), xend = -0.06, yend = log(0.72),
           colour = "grey55", linewidth = 0.3) +
  annotate("text", x = -0.065, y = log(0.70), hjust = 0, vjust = 1, size = 2.2, colour = "grey25",
           lineheight = 0.85, label = "PREDIMED: methylome\ndirection-noise (away)") +
  scale_colour_manual(values = LAYCOL, name = "Layer") +
  scale_y_continuous("Directional effect — restorative odds ratio (log scale)",
                     breaks = log(c(0.5, 0.8, 1, 1.25, 2)), labels = c("0.5", "0.8", "1", "1.25", "2")) +
  scale_x_continuous("Magnitude effect — Cliff's δ (nominated vs comparison response)",
                     limits = c(-0.22, 0.22)) +
  labs(title = "No analysis shows a robust magnitude or directional effect",
       subtitle = "Each point = one of 13 layer×intervention analyses; 11/13 cross both nulls (grey origin: δ=0, OR=1).\nThe 2 exceedances are explained artifacts (labels).") +
  theme_publication_ckm(legend_position = "bottom") +
  theme(plot.title = element_text(size = 11), axis.title = element_text(size = 10),
        plot.subtitle = element_text(size = 8.5, colour = "grey30"),
        legend.key.size = unit(9, "pt"))
ggsave(file.path(OUT, "FigB_dualnull.pdf"), figB, width = 150, height = 120, units = "mm", device = cairo_pdf)
ggsave(file.path(OUT, "FigB_dualnull.png"), figB, width = 150, height = 120, units = "mm", dpi = 300)

cat("wrote FigA_responsiveness + FigB_dualnull (pdf+png)\n")
cat("Fig A responsive %:\n"); print(as.data.frame(ann))
cat("Fig B analyses:", nrow(dn), "\n")
