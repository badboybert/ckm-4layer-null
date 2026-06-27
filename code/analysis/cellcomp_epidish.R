#!/usr/bin/env Rscript
# Reference-based blood cell-composition estimation (EpiDISH RPC, centDHSbloodDMC reference:
# B, NK, CD4T, CD8T, Mono, Neutro, Eosino). Backs the Methods "cell-composition estimation"
# claim for the blood methylome cohorts. Usage: Rscript cellcomp_epidish.R <beta.tsv[.gz]> <out.tsv>
suppressMessages(library(EpiDISH))
data(centDHSbloodDMC.m)
a <- commandArgs(trailingOnly = TRUE)
bf <- a[1]; out <- a[2]
con <- if (grepl("\\.gz$", bf)) gzfile(bf) else bf
b <- as.matrix(read.delim(con, row.names = 1, check.names = FALSE))
ov <- length(intersect(rownames(b), rownames(centDHSbloodDMC.m)))
cat(sprintf("%s: %d probes x %d samples; %d/%d reference CpGs present\n",
            basename(bf), nrow(b), ncol(b), ov, nrow(centDHSbloodDMC.m)))
res <- epidish(beta.m = b, ref.m = centDHSbloodDMC.m, method = "RPC")$estF
write.table(data.frame(sample = rownames(res), round(res, 5), check.names = FALSE),
            out, sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", out, "-", nrow(res), "samples x", ncol(res), "cell types\n")
