#!/usr/bin/env Rscript
# Supplementary Figure S1 -- per-layer and overall random-effects pool of Cliff's delta.
#
# WHY THIS FILE EXISTS. The shipped SupplFig_S1.{pdf,png} had NO GENERATOR ANYWHERE. `grep -rn
# SupplFig_S1 --include=*.R` over the tree returned only assemble_hg.py copying it. It was last
# written 2026-07-09 and it printed "Overall (13 analyses) -0.003" -- the pooled estimate that
# was retired on 2026-08-04 when the methylome effect sizes became the median over 40
# variance-matched draws. A figure with no generator cannot be regenerated, so it silently
# outlived the data it describes and contradicted the manuscript's own Abstract (+0.001).
#
# Same defect class as main Figure 1a, which also had no generator and had to be rebuilt.
#
# VALIDATION OF THE POOLING. Before replacing the figure, the DerSimonian-Laird routine below
# was checked against the ARTIFACT IT REPLACES: run on the pre-fix effect sizes it reproduces
# four of the five values the old PDF prints -- Metabolome +0.017, Proteome -0.021,
# Transcriptome -0.072, Overall -0.003 -- and differs only where the data legitimately moved
# (Methylome -0.001 -> +0.003). A pooling routine that could not reproduce the numbers it is
# replacing would not be trustworthy for the numbers that replace them.
#
#   Rscript build_suppfig_s1.R      -> figures/SupplFig_S1.{pdf,png}

suppressPackageStartupMessages({library(ggplot2)})

# Paths and theme source follow figG.R exactly, so this renderer cannot drift from the others.
ROOT <- "C:/Users/Bert/Downloads/CKM papers"
source(file.path(ROOT, "paper 3.eas/analysis/tools/theme_publication_ckm.R"))
H   <- file.path(ROOT, "weight-loss.omics/4-layers null")
SD  <- file.path(H, "source_data")
OUT <- file.path(H, "figures")

mag <- read.csv(file.path(SD, "magnitude_effects.csv"))
stopifnot(nrow(mag) == 13L)

# DerSimonian-Laird, with each analysis's SE recovered from its bootstrap interval. This is the
# same estimator as pooled_delta.py; the Overall row is asserted against that file below so the
# figure and the Abstract cannot drift apart.
dl <- function(y, lo, hi) {
  se <- (hi - lo) / (2 * 1.959963985)
  w  <- 1 / se^2
  fe <- sum(w * y) / sum(w)
  Q  <- sum(w * (y - fe)^2)
  k  <- length(y)
  t2 <- if (k > 1) max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w))) else 0
  ws <- 1 / (se^2 + t2)
  mu <- sum(ws * y) / sum(ws)
  s  <- sqrt(1 / sum(ws))
  c(mu, mu - 1.959963985 * s, mu + 1.959963985 * s)
}

LAY <- c(transcriptome = "Transcriptome", proteome = "Proteome",
         methylation = "Methylome", metabolite = "Metabolome")
rows <- do.call(rbind, lapply(names(LAY), function(l) {
  d <- mag[mag$layer == l, ]
  p <- dl(d$cliffs_delta, d$ci_lo, d$ci_hi)
  data.frame(label = sprintf("%s (n=%d)", LAY[[l]], nrow(d)),
             est = p[1], lo = p[2], hi = p[3], overall = FALSE)
}))
p <- dl(mag$cliffs_delta, mag$ci_lo, mag$ci_hi)
rows <- rbind(rows, data.frame(label = sprintf("Overall (%d analyses)", nrow(mag)),
                               est = p[1], lo = p[2], hi = p[3], overall = TRUE))

# The Overall row IS the Abstract's number. Assert, do not hope.
pool <- read.delim(file.path(SD, "pooled_delta.tsv"))
stopifnot(nrow(pool) == 1L, pool$k == nrow(mag),
          abs(pool$pooled_delta - p[1]) < 1e-9,
          abs(pool$ci_lo - p[2]) < 1e-9, abs(pool$ci_hi - p[3]) < 1e-9)

# x limits DERIVED from the data, never typed -- a fixed limits= silently DROPS rows whose
# interval ends fall outside it (geom_point survives, geom_errorbarh becomes NA, console warning
# only). That is exactly how the graphical abstract came to omit 2 of its 13 intervals.
pad <- 0.02
xl  <- c(min(rows$lo) - pad, max(rows$hi) + pad)
stopifnot(all(rows$lo >= xl[1]), all(rows$hi <= xl[2]))

rows$label <- factor(rows$label, levels = rev(rows$label))
g <- ggplot(rows, aes(est, label)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.18, linewidth = 0.4, colour = "grey25") +
  geom_point(aes(shape = overall, size = overall), colour = "grey15") +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 18), guide = "none") +
  scale_size_manual(values = c(`FALSE` = 2.2, `TRUE` = 3.4), guide = "none") +
  geom_text(aes(label = sprintf("%+.3f", est)), vjust = -1.1, size = 2.9, colour = "grey20") +
  scale_x_continuous(limits = xl) +
  labs(x = "pooled Cliff's δ (nominated vs comparison)", y = NULL) +
  theme_publication_ckm()

ggsave(file.path(OUT, "SupplFig_S1.pdf"), g, width = 140, height = 78, units = "mm",
       device = cairo_pdf)
ggsave(file.path(OUT, "SupplFig_S1.png"), g, width = 140, height = 78, units = "mm",
       dpi = 300, bg = "white")
cat(sprintf("wrote SupplFig_S1.{pdf,png}; overall %+.3f [%+.3f, %+.3f]; %d row(s)\n",
            p[1], p[2], p[3], nrow(rows)))
