# R1 second code path (base R + data.table read): point RMSE, bias, statewide ratio, OLS intercept and slope per set and arm,
# compared with release/r1_metrics.csv and r1_equivalence.csv. Prints max relative differences only.
suppressPackageStartupMessages(library(data.table))
P <- path.expand("~/perseus_me"); R <- file.path(P, "me_state/acd142"); RR <- file.path(R, "restricted"); K <- 0.00112085
pb <- fread(file.path(P, "pairs/me_state_std/pairs_built.csv"), colClasses = list(character = c("pair_id", "t1_id")))
hold <- fread(file.path(P, "me_state/v23_G/restricted/c2_acd/pair_rows.csv"), colClasses = list(character = "pair_id"))$pair_id
obs <- list(c2hold = pb[trimws(pair_id) %in% trimws(hold)],
            treated = fread(file.path(P, "me_state/v23_D/restricted/build/treated_pairs.csv"), colClasses = list(character = c("pair_id", "t1_id"))))
runs <- list(c2hold = c(csi14 = file.path(P, "me_state/v23_G/restricted/c2_acd"), sicond = file.path(RR, "runs/c2_sicond"), esi = file.path(RR, "runs/c2_esi")),
             treated = c(csi14 = file.path(P, "me_state/v23_T/restricted/full_tr_k1"), sicond = file.path(RR, "runs/tr_sicond"), esi = file.path(RR, "runs/tr_esi")))
M <- fread(file.path(R, "release/r1_metrics.csv")); E <- fread(file.path(R, "release/r1_equivalence.csv")); worst <- 0
for (s in names(obs)) for (arm in names(runs[[s]])) {
  f <- file.path(runs[[s]][[arm]], "pair_rows.csv"); if (!file.exists(f)) next
  x <- fread(f, colClasses = list(character = "pair_id"))[, pid := trimws(pair_id)]
  o <- obs[[s]][, .(pid = trimws(pair_id), y = obs_surv)]; z <- merge(o, x, by = "pid"); stopifnot(nrow(z) == nrow(o))
  p <- z$fvs_surv / z$cycle * K; y <- z$y
  v <- c(rmse = sqrt(mean((p - y)^2)), bias = mean(p - y), ratio = sum(p) / sum(y)); cf <- coef(lm(y ~ p))
  A <- arm; m <- M[set == s & M$arm == A]; e <- E[set == s & E$arm == A]; stopifnot(nrow(m) == 1, nrow(e) == 1)
  d <- abs(c(v / c(m$rmse, m$bias, m$ratio), cf / c(e$b0, e$b1)) - 1); worst <- max(worst, d)
  cat(s, arm, "max rel diff", signif(max(d), 3), "\n")
}
cat("SECOND_PATH_MAX_REL", signif(worst, 3), if (worst <= 1e-9) "PASS" else "FAIL", "\n")
