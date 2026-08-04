# Graphical abstract for Human Genomics -- 920 x 300 px landscape.
#
# BMC/HG asks for a landscape image of about 920 x 300 px (JPEG/PNG/SVG) at submission.
# It is displayed small, in a results list, so it has to carry ONE idea at a glance.
#
# The idea: the paper's whole result is that a genetically nominated feature responds no
# more than a comparison feature, in every layer and every intervention. So the abstract
# is the 13 per-analysis effects laid on the null line inside the small-effect band, with
# the pooled diamond on zero -- a picture of nothing happening, which is the finding.
#
# Built from the SAME frozen source file as Figure 2a (source_data/magnitude_effects.csv),
# so the graphical abstract cannot drift from the figure it summarises.

suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
SRC  <- file.path(HERE, "source_data", "magnitude_effects.csv")
OUT  <- file.path(HERE, "submission package human genomics", "graphical_abstract")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

d <- read.csv(SRC, stringsAsFactors = FALSE)
stopifnot(nrow(d) == 13, all(c("cliffs_delta", "ci_lo", "ci_hi", "layer") %in% names(d)))

# Okabe-Ito, colour-blind safe; same layer mapping as the main figures.
# The source file's layer values are methylation / proteome / metabolite / transcriptome;
# the manuscript's reader-facing names are methylome / metabolome. Map explicitly and
# assert, so a new layer value fails the build instead of drawing an uncoloured point.
LAYER_LAB <- c(methylation = "methylome", proteome = "proteome",
               metabolite = "metabolome", transcriptome = "transcriptome")
PAL <- c(proteome = "#0072B2", transcriptome = "#009E73",
         methylome = "#D55E00", metabolome = "#CC79A7")
stopifnot(all(d$layer %in% names(LAYER_LAB)))
d$layer_lab <- factor(LAYER_LAB[d$layer], levels = names(PAL))
stopifnot(!any(is.na(d$layer_lab)))

# Pooled estimate, quoted in the Abstract and Figure 2a. READ, never typed: these were three
# hardcoded literals with no generator, so when five of the thirteen Cliff's delta moved (the
# methylome's 40-draw re-derivation) this copy silently kept describing the old data.
# source_data/pooled_delta.tsv is written by pooled_delta.py, whose DerSimonian-Laird routine
# was validated by reproducing the previously published -0.003 [-0.016, +0.010] from the
# pre-fix effect sizes still on disk at results/magnitude_effects.csv.
.pool <- read.delim(file.path(HERE, "source_data", "pooled_delta.tsv"))
stopifnot(nrow(.pool) == 1L, .pool$k == nrow(d))
POOLED <- .pool$pooled_delta; POOLED_LO <- .pool$ci_lo; POOLED_HI <- .pool$ci_hi

# x limits DERIVED from the data, never typed. A fixed limits= drops rows whose CI ends fall
# outside it -- geom_point survives, geom_errorbarh becomes NA -- with only a console warning,
# and that is exactly what happened: 2 of the 13 intervals were missing from the shipped
# abstract while its own design note promised "13 points with horizontal 95% CI bars".
# U+2212, not ASCII hyphen: every other surface prints the same interval with a true minus
# sign, and this is the artifact an editor sees first.
MINUS <- function(x) gsub("-", "−", x, fixed = TRUE)

XPAD <- 0.02
XLIM <- c(min(d$ci_lo) - XPAD, max(d$ci_hi) + XPAD)
stopifnot(all(d$ci_lo >= XLIM[1]), all(d$ci_hi <= XLIM[2]))
cat(sprintf("x limits %.3f to %.3f cover all %d intervals (widest %.3f to %.3f)
",
            XLIM[1], XLIM[2], nrow(d), min(d$ci_lo), max(d$ci_hi)))

set.seed(42)
d$y <- jitter(rep(0, nrow(d)), amount = 0.28)

p <- ggplot(d, aes(x = cliffs_delta, y = y)) +
  annotate("rect", xmin = -0.10, xmax = 0.10, ymin = -0.6, ymax = 0.6,
           fill = "grey85", alpha = 0.55) +
  annotate("segment", x = 0, xend = 0, y = -0.6, yend = 0.6,
           linetype = "dashed", colour = "grey35", linewidth = 0.35) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi, colour = layer_lab),
                 height = 0, linewidth = 0.5, alpha = 0.75) +
  geom_point(aes(colour = layer_lab), size = 2.4) +
  annotate("point", x = POOLED, y = 0, shape = 23, size = 4.2,
           fill = "black", colour = "black") +
  annotate("text", x = 0, y = 0.52, label = "no difference",
           size = 2.9, colour = "grey30", vjust = 0) +
  scale_colour_manual(values = PAL, drop = FALSE, name = NULL) +
  scale_x_continuous(limits = XLIM, breaks = c(-0.2, -0.1, 0, 0.1, 0.2)) +
  scale_y_continuous(limits = c(-0.75, 0.75)) +
  labs(x = "Cliff's δ  (nominated vs comparison response magnitude)",
       title = "Genetic nomination was not consistently associated with larger response",
       subtitle = paste0("13 omics-by-intervention analyses · 4 layers · descriptive "
                         , "pooled δ = ", MINUS(sprintf("%+.3f", POOLED)),
                         " (95% CI ", MINUS(sprintf("%+.3f", POOLED_LO)), " to ",
                         MINUS(sprintf("%+.3f", POOLED_HI)), ")")) +
  theme_minimal(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 11, margin = margin(b = 2)),
        plot.subtitle = element_text(size = 8, colour = "grey30", margin = margin(b = 4)),
        axis.title.x = element_text(size = 8, margin = margin(t = 3)),
        axis.text.x = element_text(size = 8),
        axis.title.y = element_blank(), axis.text.y = element_blank(),
        panel.grid = element_blank(),
        panel.grid.major.x = element_line(colour = "grey93", linewidth = 0.3),
        legend.position = "right", legend.key.height = unit(9, "pt"),
        legend.text = element_text(size = 8),
        plot.margin = margin(6, 8, 4, 6))

# SIZE THE CANVAS, NOT THE PIXELS. ggplot sets type in absolute points, so asking for
# 920 x 300 px at 300 dpi gives a 3.1 x 1.0 inch canvas on which 9 pt text is enormous.
# Render on a 7.67 x 2.5 inch canvas at 120 dpi instead: identical 920 x 300 px output,
# with the type at a sane fraction of the frame.
DPI <- 120
ggsave(file.path(OUT, "graphical_abstract.png"), p,
       width = 920 / DPI, height = 300 / DPI, units = "in", dpi = DPI, bg = "white")
# PDF as the vector companion; svglite is not installed and HG accepts JPEG/PNG/SVG for the
# graphical abstract, so the PNG is the submission file and the PDF is for editing.
ggsave(file.path(OUT, "graphical_abstract.pdf"), p,
       width = 920 / DPI, height = 300 / DPI, units = "in", device = cairo_pdf)

png_dim <- dim(png::readPNG(file.path(OUT, "graphical_abstract.png")))
cat(sprintf("wrote graphical_abstract.png  %d x %d px (target 920 x 300)\n",
            png_dim[2], png_dim[1]))
stopifnot(png_dim[2] == 920, png_dim[1] == 300)
cat("wrote graphical_abstract.pdf (vector, for editing)\n")
