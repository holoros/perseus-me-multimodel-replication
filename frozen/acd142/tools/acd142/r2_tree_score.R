#!/usr/bin/env Rscript
# acd142 R2a tree-level score (A2 R2 restated) on QC field tags: runner tree ids traced back to pass28qc field tags.
# Frames and pass28qc share stands and row order (checked 2026-11-08: STAND, SP, DBH identical row for row); runner tree id
# = row index within stand for softwoods; hardwoods are split by hw_formrisk_split.R deterministically (replayed here with a
# parent column). Predicted death prob per t1 tree = 1 - sum(t2 survivor expf)/t1 expf. Observed death = tag absent at t2.
# Usage: Rscript r2_tree_score.R <arm> [<arm> ...]. Writes release/r2a_tree_qc.csv (pooled metrics only, no ids).
suppressMessages(library(data.table)); args <- commandArgs(TRUE)
RG <- "~/perseus_me/me_state/acd142/restricted/regional"; P <- "~/jobs/v142p14/in/pass28qc"
.SPLIT_QUIET <- TRUE; source("~/jobs/v142p50/home/hw_formrisk_split.R")
a <- fread(file.path(P, "bench_gyr_qc_c_tree_init.csv")); b <- fread(file.path(P, "bench_gyr_qc_c_tree_t2.csv"))
fr <- fread(file.path(RG, "frames/bench_gyr_qc_c_tree_init.csv"))
stopifnot(nrow(a) == nrow(fr), all(a$STAND == fr$STAND), all(a$SP == fr$SP), isTRUE(all.equal(a$DBH, fr$DBH)))
a[, row := seq_len(.N), by = STAND]; a[, alive := paste(STAND, PLOT, TREE) %chin% paste(b$STAND, b$PLOT, b$TREE)]
auc <- function(p, y) { r <- rank(p); n1 <- sum(y); n0 <- sum(!y); (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
out <- list()
for (arm in args) {
  fs <- Sys.glob(path.expand(file.path(RG, "out", arm, "qc_c", "*_SERVERONLY_pred_t2_tree.csv")))
  q <- rbindlist(lapply(fs, function(f) if (file.size(f) > 10) fread(f)[ing == 0] else NULL))
  t1 <- rbindlist(lapply(sub("pred_t2_tree", "t1_split_tree", fs), function(f) if (file.exists(f) && file.size(f) > 10) fread(f) else NULL))
  res <- rbindlist(lapply(unique(q$STAND), function(s) {
    ai <- a[STAND == s]; mp <- mapsp_ok <- toupper(ai$SP)
    td <- data.frame(plot = 1L, tree = ai$row, sp = mp, dbh = ai$DBH, ht = NA, expf = ai$EXPF, parent = ai$row, stringsAsFactors = FALSE)
    sp <- split_formrisk(td); sp <- data.table(tree = sp$tree, parent = sp$parent, expf1 = sp$expf)
    t1s <- t1[STAND == s]; if (nrow(t1s) != nrow(sp) || !all(sort(t1s$tree) == sort(sp$tree))) return(NULL)
    qs <- q[STAND == s, .(e2 = sum(expf)), by = tree]; sp <- merge(sp, qs, by = "tree", all.x = TRUE); sp[is.na(e2), e2 := 0]
    g <- sp[, .(S = sum(e2) / sum(expf1)), by = parent]
    data.table(STAND = s, iv = q[STAND == s]$iv[1], p = 1 - pmin(1, g$S), alive = ai$alive[match(g$parent, ai$row)], expf = ai$EXPF[match(g$parent, ai$row)])
  }))
  y <- !res$alive
  out[[arm]] <- data.table(arm = arm, stands = uniqueN(res$STAND), trees = nrow(res), deaths_obs = sum(y),
    deaths_exp = round(sum(res$p), 1), lnEO = round(log(sum(res$p) / sum(y)), 4), auc = round(auc(res$p, y), 4),
    stands_unmapped = uniqueN(q$STAND) - uniqueN(res$STAND))
}
o <- rbindlist(out); print(o); dir.create(path.expand("~/perseus_me/me_state/acd142/release"), showWarnings = FALSE)
fwrite(o, path.expand(sprintf("~/perseus_me/me_state/acd142/release/r2a_tree_qc_%s.csv", paste(args, collapse = "_"))))
