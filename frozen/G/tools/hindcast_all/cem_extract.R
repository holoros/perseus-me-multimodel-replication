#!/usr/bin/env Rscript
# CEM per plot archive -> per subject plot and cycle values for the H1 hindcast (docs/PERSEUS_ME_HINDCAST_ALL_ADDENDUM.md).
# LAT and LON are dropped right after the archive is loaded and never used or written. For each subject plot and cycle:
# the sum over its conditions of pre_drybio_ag, proj_drybio and proj_carbon (lb/ac, plot basis), averaged over the sims,
# the number of conditions and sims, and the share of unmatched condition rows. Output CSV in the restricted folder.
# Usage: Rscript cem_extract.R <per_plot_projections.rds> <out.csv>
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
stopifnot(grepl("restricted", a[2]))
d <- as.data.table(readRDS(a[1])); d[, intersect(c("LAT", "LON"), names(d)) := NULL]
cat("scenarios:", paste(unique(d$scenario), collapse = " "), " rows:", nrow(d), "\n")
stopifnot(uniqueN(d$scenario) == 1)
cs <- function(x) if (inherits(x, "integer64")) as.character(x) else if (is.numeric(x)) sprintf("%.0f", x) else trimws(as.character(x))
d[, PLT_CN := cs(PLT_CN)]
for (v in c("pre_drybio_ag", "proj_drybio", "proj_carbon")) set(d, which(is.na(d[[v]])), v, 0)
d[, um := fcoalesce(as.logical(was_unmatched), FALSE)]
p <- d[, .(pre = sum(pre_drybio_ag), agb = sum(proj_drybio), agc = sum(proj_carbon), nc = .N, um = sum(um)), by = .(PLT_CN, sim, cycle)]
o <- p[, .(pre = mean(pre), agb = mean(agb), agc = mean(agc), n_cond = max(nc), n_sims = .N, unmatched_rows = sum(um)), by = .(PLT_CN, cycle)]
setorder(o, PLT_CN, cycle)
fwrite(o, a[2]); Sys.chmod(a[2], "600")
cat("plots:", uniqueN(o$PLT_CN), " cycles:", paste(sort(unique(o$cycle)), collapse = " "), " sims:", paste(range(o$n_sims), collapse = "-"), "\n")
