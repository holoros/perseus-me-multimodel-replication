#!/usr/bin/env Rscript
# PERSEUS-ME score T4 (docs/PERSEUS_ME_SCORE_PLAN.md, C1): per plot CEM gate rates from the gate archive, with the
# arithmetic of engines/cem/convert_cem.R (tool(), expand(), gate row = mean of cycles 1 and 2). Writes one row per
# FIA plot of the EXPVOL evaluation: y = sum over conditions, sims and cycles 1:2 of rate x adj / (nS x 2), in lb ac-1
# yr-1 of plot footprint, so sum(EXPNS x y) x LB_TG is the gate total. Output goes to a restricted folder only.
# Usage: Rscript cem_plot_gate.R --archive <rds> --state ME --fia_dir <dir> --work <dir> --donors ME,NH,... --eval_year 2024 --out <csv.gz>
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); o <- list()
for (i in seq(1, length(a), 2)) o[[sub("^--", "", a[i])]] <- a[i + 1]
out <- o$out
if (!grepl("restricted", o$out)) stop("refused: output must be in a restricted folder")
conv <- readLines(file.path(o$repo, "engines/cem/convert_cem.R"))
# reuse the converter's code up to the expansion (lines through 'tot <- expand(cs)') so the arithmetic is identical
stop_at <- grep("^tot <- expand\\(cs\\)", conv)
if (length(stop_at) != 1) stop("convert_cem.R layout changed")
eval(parse(text = conv[seq_len(stop_at - 1)]))   # its own argument parser reads the same --archive ... --donors arguments
nS <- uniqueN(cs$sim)
tv <- merge(ec[, .(PLT_CN, EXPNS, loc_key, CONDID, adj)], cs[cycle %in% 1:2], by = c("loc_key", "CONDID"), allow.cartesian = TRUE)
Q <- c("stock", "net", "gross", "mort", "rem")
y <- tv[, lapply(.SD, function(x) sum(x * adj) / (nS * 2)), by = .(PLT_CN, EXPNS), .SDcols = Q]
# stock: start of cycle 1 only (the converter's start row), not the mean of cycles
s1 <- tv[cycle == 1, .(stock = sum(stock * adj) / nS), by = PLT_CN]
y[, stock := NULL]; y <- merge(y, s1, by = "PLT_CN", all.x = TRUE); y[is.na(stock), stock := 0]
tot <- y[, lapply(.SD, function(x) sum(x * EXPNS) * LB_TG), .SDcols = c(Q)]
fwrite(y, o$out); Sys.chmod(o$out, "0600")
cat("plots", nrow(y), "totals (Tg, Tg/yr):", paste(names(tot), signif(unlist(tot), 10), collapse = " "), "\n")
