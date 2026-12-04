#!/usr/bin/env Rscript
# A2/A3 independent second code path for the headline numbers: MPI from the five pillar points (weights 30, 20, 20, 15, 15, over the
# evaluated pillars) and the C5 net view (P4 replaced by the C5 points, weight 15), in R, from a one row CSV written by a2_assemble.py
# (columns row,P1,P2,P3,P4,P5,C5pts). Reads nothing else. usage: a2_second.R pillars.csv
a <- commandArgs(TRUE); d <- read.csv(a[1], stringsAsFactors = FALSE)
w <- c(P1 = 30, P2 = 20, P3 = 20, P4 = 15, P5 = 15)
for (i in seq_len(nrow(d))) {
  p <- unlist(d[i, names(w)]); ok <- is.finite(p)
  mpi <- sum(w[ok] * p[ok]) / sum(w[ok])
  p2 <- p; p2["P4"] <- d$C5pts[i]; ok2 <- is.finite(p2); net <- sum(w[ok2] * p2[ok2]) / sum(w[ok2])
  cat(sprintf("%s MPI_registered %.4f MPI_c5_net %.4f pillars_evaluated %d\n", d$row[i], mpi, net, sum(ok)))
}
