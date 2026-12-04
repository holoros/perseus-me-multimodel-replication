# lineage: file as published in PR 2 or 3, original md5 41145643c10d8328848bfb8a6d206826
# path roots replaced by PME_* environment variables or expanduser forms: 1 literal path(s) now resolve through the home directory (~/perseus_me); logic otherwise unchanged; see reproduce/lineage/withheld_rewrite.tsv
# acd143 second code path (base R): C2 and C5 statewide ratios of every scored arm from the restricted pair rows and
# observed tables, compared with a143_score.py (relative error per cell). Adapted from v26_V v_second.R (full frames).
# usage: Rscript a143_second.R SCORE_DIR OUT_CSV
a <- commandArgs(TRUE); SD <- a[1]; K <- 0.00112085
P <- path.expand("~/perseus_me"); RS <- file.path(P, "me_state/acd143/restricted"); U <- file.path(P, "me_state/v26_U/restricted")
cyc_of <- function(r) { c <- pmax(1, round(r)); ifelse(abs(r - floor(r) - 0.5) < 1e-9, pmax(1, 2 * round(r / 2)), c) }
rd <- function(f, arm) { x <- read.csv(f, colClasses = c(pair_id = "character")); x$pid <- trimws(x$pair_id); if ("arm" %in% names(x)) x <- x[x$arm == arm, ]; x }
out <- list()
one <- function(view, ob, gcol, ncol, src, ratios) {
  cy <- cyc_of(ob$REMPER)
  for (e in names(src)) {
    f <- src[[e]][1]; if (!file.exists(f)) next
    x <- rd(f, src[[e]][2]); x <- x[match(ob$pid, x$pid), ]; if (any(is.na(x$pid)) || !all(tolower(as.character(x$ok)) == "true")) next
    gg <- x$fvs_surv / cy * K; mr <- x$fvs_mort / cy * K
    r <- c(gross_growth = sum(gg) / sum(ob[[gcol]]), mortality = sum(mr) / sum(ob$obs_mort), net_growth = sum(gg - mr) / sum(ob[[ncol]]))
    for (q in names(r)) {
      py <- ratios$ratio[ratios$view == view & ratios$engine == e & ratios$quantity == q]
      out[[length(out) + 1]] <<- data.frame(view = view, engine = e, quantity = q, ratio_R = r[[q]], ratio_py = py, relerr = abs(r[[q]] / py - 1))
    }
  }
}
r2 <- read.csv(file.path(SD, "a143_c2_ratios.csv"), stringsAsFactors = FALSE); r5 <- read.csv(file.path(SD, "a143_c5_ratios.csv"), stringsAsFactors = FALSE)
ob2a <- read.csv(file.path(U, "c2_obs_pstar.csv"), colClasses = c(pid = "character"))
tpa <- read.csv(file.path(P, "me_state/v23_D/restricted/build/treated_pairs.csv"), colClasses = c(pair_id = "character", t1_id = "character")); tpa$pid <- trimws(tpa$pair_id)
A <- c(acd143_A0_all = "A0", acd143_S1_mort_only = "S1", acd143_S2_dg_dht_only = "S2", acd143_S3_lref_ln5 = "S3")
N <- c(A0 = "acd_v143", S1 = "acd_v143_S1", S2 = "acd_v143_S2", S3 = "acd_v143_S3")
vs <- function(st) { l <- lapply(names(A), function(e) c(file.path(RS, "runs", paste0(A[[e]], "_", st), "pair_rows.csv"), N[[A[[e]]]])); names(l) <- names(A); l }
ref2 <- list(`fvs_acd_default_FS2026.1` = c(file.path(P, "pairs/me_state_acd/pair_rows.csv"), "acd_default"),
             acd141_v141_standalone = c(file.path(P, "me_state/gate_t2/pairs_acd141/pair_rows.csv"), "acd_v141"))
ref5 <- list(`fvs_acd_default_FS2026.1` = c(file.path(P, "me_state/v23_D/restricted/runs/fvsacd/pair_rows.csv"), "acd_default"),
             acd141_v141_standalone = c(file.path(P, "me_state/v23_D/restricted/runs/acd141_managed/pair_rows.csv"), "acd_v141_managed"))
one("C2_hold_Pstar_full", ob2a, "obs_gg_a1", "net_a1b", c(vs("c2hold"), ref2), r2)
one("C5_cut_statewide_full", tpa, "obs_gg_a1", "obs_net_a1b", c(vs("treated"), ref5), r5)
o <- do.call(rbind, out); write.csv(o, a[2], row.names = FALSE); print(o); cat("max relerr", max(o$relerr), "\n")
