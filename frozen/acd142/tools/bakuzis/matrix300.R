#!/usr/bin/env Rscript
# Headless 300 dpi wrapper of the bakuzis-assessment skill's bakuzis_matrix.R (vendored unchanged in vendor/).
# Usage: Rscript matrix300.R trajectories.csv out.png
# Only the png device changes: 3000 x 2750 px at 300 dpi (10.0 x 9.17 in), cairo, no X11. The vendored script reads
# commandArgs(trailingOnly = TRUE), which are this wrapper's arguments.
png <- function(filename, ...) grDevices::png(filename, width = 3000, height = 2750, res = 300, type = "cairo")
f <- file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))),
               "vendor", "bakuzis_matrix.R")
stopifnot(tools::md5sum(f)[[1]] == "cdeb1786496a51d6602cacac0e2db2bd")
source(f, local = FALSE)
