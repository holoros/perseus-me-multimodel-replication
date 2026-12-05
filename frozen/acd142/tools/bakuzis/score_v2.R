# Bakuzis scorer v2, track C (docs/PERSEUS_ME_FIXES_PLAN.md C4, C6, C7), built from the T6 scorer score.R by
# tools/perseus_me_fixes/mk_score_v2.py. Changes: the v2 checker (silent-pass fix) and its report parser; the R5c
# spacing sensitivity (realism with R5 and with R5c in its place); LANDIS biomass site ordering (R7b) with
# ecoregions ranked by mean ANPPmax (landis_site_rank.csv); driver note of acd141 acd_v141site. Base R.
# Rscript score.R <work dir> <release dir>
# Per engine and arm: interpolate group lines to the 5 yr age grid, run the step-aware checker (vendor/, unchanged) where
# heights exist, test the 14 relations with evaluated / not evaluated / flagged counts, compare with the checker report,
# draw the matrix per forest type (matrix300.R), write bakuzis_scores.csv, engine_summary.csv, bakuzis_groups.csv.
a <- commandArgs(TRUE); W <- a[1]; OUT <- a[2]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
me <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
HERE <- dirname(me); CHK <- file.path(HERE, "vendor", "bakuzis_check_step_aware_v2.R"); MAT <- file.path(HERE, "matrix300.R")
cat("checker", CHK, tools::md5sum(CHK)[[1]], "\n")
FF <- 0.40; QR <- 0.10; MINP <- 5; TYPES <- c("pine", "spruce_fir", "maple_beech_birch", "aspen_birch", "other")
ORIG <- c("young", "middle", "mature"); NL <- 45; NU <- 15
PCT <- read.csv(file.path(W, "fia_percentiles.csv"))
REL <- data.frame(id = c("R1a", "R1b", "R2", "R3a", "R3b", "R4", "R5", "R6", "R7a", "R7b", "R8", "R9", "M1", "M2", "R5c"),
  relation = c("site_curve_HT_monotone", "site_ordering_HT", "height_diameter_site_ordering", "sukachev_TPH_monotone",
               "sukachev_site_effect", "reineke_slope", "spacing_stems_height", "stocking_BA_stems", "volume_age_monotone",
               "site_ordering_VOL", "eichhorn_volume_height", "yield_density", "magnitude_BAPH_p999", "magnitude_SDI_p999",
               "spacing_R5c_sensitivity"),
  unit = c("line", "unit", "unit", "line", "unit", "line", "line", "line", "line", "unit", "unit", "line", "line", "line", "line"),
  needs = c("HT", "HT", "HT", "TPH", "TPH", "TPH", "HT", "BAPH", "VOL", "VOL", "HT", "TPH", "BAPH", "TPH", "HT"), stringsAsFactors = FALSE)
mono <- function(x, inc = TRUE, tol = 1e-6) if (inc) all(diff(x) >= -tol) else all(diff(x) <= tol)
res <- function(st, metric = NA_real_, why = "") list(st = st, metric = metric, why = why)

interp <- function(g, vol_given) {           # one group line onto ages that are multiples of 5 inside its range
  g <- g[order(g$age), ]; lo <- ceiling(min(g$age) / 5) * 5; hi <- floor(max(g$age) / 5) * 5
  if (hi < lo) return(NULL)
  A <- seq(lo, hi, 5); f <- function(v) if (all(is.na(g[[v]]))) rep(NA_real_, length(A)) else approx(g$age, g[[v]], A)$y
  d <- data.frame(age = A, HT = f("HT"), TPH = f("TPH"), BAPH = f("BAPH"))
  d$QMD <- sqrt(d$BAPH / d$TPH / (pi / 40000))
  d$VOL <- if (vol_given) f("VOL") else d$BAPH * d$HT * FF
  d
}

line_tests <- function(d, type) {
  hasH <- all(is.finite(d$HT)); hasT <- all(is.finite(d$TPH)); hasB <- all(is.finite(d$BAPH)); hasV <- all(is.finite(d$VOL))
  o <- list(); noH <- res("NE", why = "no height output")
  o$R1a <- if (hasH) res(if (mono(d$HT)) "PASS" else "FLAG", max(-diff(d$HT))) else noH
  o$R3a <- if (hasT) res(if (mono(d$TPH, FALSE)) "PASS" else "FLAG", max(diff(d$TPH))) else res("NE", why = "no stems output")
  if (hasT && hasB) {
    stp <- median(diff(d$age)); keep <- c(TRUE, diff(d$QMD) > QR * stp); gk <- d[keep, ]
    loses <- (max(d$TPH) - min(d$TPH)) / max(d$TPH) > 0.01
    if (nrow(gk) >= 3 && sd(log(gk$QMD)) > 1e-3) {
      sl <- unname(coef(lm(log(TPH) ~ log(QMD), gk))[2]); o$R4 <- res(if (is.finite(sl) && sl > -2.2 && sl < -1.2) "PASS" else "FLAG", sl)
    } else o$R4 <- res("NE", why = if (loses) sprintf("screen left %d of %d points on a line losing stems", nrow(gk), nrow(d)) else "holds its stems")
  } else o$R4 <- res("NE", why = "no stems or basal area output")
  if (hasH && hasT) { rs <- sqrt(10000 / d$TPH) / d$HT; r <- max(rs / cummin(rs)); o$R5 <- res(if (r <= 1.10) "PASS" else "FLAG", r) } else o$R5 <- noH
  if (hasH && hasT) {   # R5c (amendment, C7): Leary 1997 2.2.2.2, spacing limit and log-log linearity in the self-thinning phase
    rs <- sqrt(10000 / d$TPH) / d$HT; lim <- min(rs) >= 0.09
    s <- which(diff(d$TPH) / head(d$TPH, -1) < -0.01); p <- sort(unique(c(s, s + 1)))
    r2 <- if (length(p) >= 3 && sd(log(d$HT[p])) > 1e-6) summary(lm(log(TPH) ~ log(HT), d[p, ]))$r.squared else NA_real_
    o$R5c <- res(if (lim && (is.na(r2) || r2 >= 0.90)) "PASS" else "FLAG", min(rs),
                 if (is.na(r2)) "linearity NE" else sprintf("linearity R2 %.3f%s", r2, if (r2 < 0.90) " FAIL" else ""))
  } else o$R5c <- noH
  if (hasB) { r <- min(d$BAPH / cummax(d$BAPH)); o$R6 <- res(if (r >= 0.90) "PASS" else "FLAG", r) } else o$R6 <- res("NE", why = "no basal area output")
  o$R7a <- if (hasV) res(if (mono(d$VOL)) "PASS" else "FLAG", max(-diff(d$VOL))) else res("NE", why = "no volume")
  if (hasT && hasV) {
    i <- which(diff(d$TPH) < 0); p <- sort(unique(c(i, i + 1)))
    if (length(p) >= 3 && sd(log(d$TPH[p])) > 1e-6) { sl <- unname(coef(lm(log(VOL) ~ log(TPH), d[p, ]))[2]); o$R9 <- res(if (sl < 0) "PASS" else "FLAG", sl) }
    else o$R9 <- res("NE", why = "fewer than 3 points with stem loss")
  } else o$R9 <- res("NE", why = "no stems or volume")
  pc <- PCT[PCT$type == type, ]
  if (hasB) { m <- max(d$BAPH); o$M1 <- res(if (m <= pc$BAPH_p999) "PASS" else "FLAG", m, if (m > pc$BAPH_p99) "above p99" else "") } else o$M1 <- res("NE", why = "no basal area")
  if (hasT && hasB) { s <- d$TPH * (d$QMD / 25.4)^1.605; m <- max(s); o$M2 <- res(if (m <= pc$SDI_p999) "PASS" else "FLAG", m, if (m > pc$SDI_p99) "above p99" else "") } else o$M2 <- res("NE", why = "no stems or basal area")
  o
}

unit_tests <- function(L) {                 # L: named list (by site) of evaluable lines of one type x origin unit
  o <- list(); s <- sort(as.numeric(names(L))); L <- L[as.character(s)]
  if (length(L) < 2) { for (k in c("R1b", "R7b", "R2", "R3b", "R8")) o[[k]] <- res("NE", why = "fewer than 2 evaluable site lines"); return(o) }
  hasH <- all(sapply(L, function(d) all(is.finite(d$HT))))
  ordr <- function(v) {                     # strict site ordering at common grid ages (the checker's rule)
    A <- Reduce(intersect, lapply(L, function(d) d$age))
    if (!length(A)) return(res("NE", why = "no common age"))
    inv <- sum(sapply(A, function(x) is.unsorted(sapply(L, function(d) d[[v]][d$age == x]))))
    res(if (inv == 0) "PASS" else "FLAG", inv, sprintf("%d of %d ages inverted", inv, length(A)))
  }
  o$R1b <- if (hasH) ordr("HT") else res("NE", why = "no height output")
  o$R7b <- if (all(sapply(L, function(d) all(is.finite(d$VOL))))) ordr("VOL") else res("NE", why = "no volume")
  if (hasH) {
    lo <- max(sapply(L, function(d) min(d$QMD))); hi <- min(sapply(L, function(d) max(d$QMD)))
    if (is.finite(lo) && hi > lo) {
      q <- seq(lo, hi, length.out = 8); h <- sapply(L, function(d) approx(d$QMD, d$HT, q, ties = mean)$y)
      inv <- sum(apply(h, 1, is.unsorted)); o$R2 <- res(if (inv == 0) "PASS" else "FLAG", inv, sprintf("%d of 8 QMD values inverted", inv))
    } else o$R2 <- res("NE", why = "no common QMD range")
    hi <- max(sapply(L, function(d) min(d$HT))); hx <- min(sapply(L, function(d) max(d$HT)))
    if (hx > hi) {
      g <- seq(hi, hx, length.out = 8)
      cv <- sapply(g, function(hg) { vv <- sapply(L, function(d) approx(d$HT, d$VOL, hg, rule = 2, ties = mean)$y); sd(vv) / mean(vv) })
      m <- mean(cv); o$R8 <- res(if (m < 0.15) "PASS" else "FLAG", m)
    } else o$R8 <- res("NE", why = "no common height range")
  } else { o$R2 <- res("NE", why = "no height output"); o$R8 <- res("NE", why = "no height output") }
  M <- L[sapply(L, function(d) all(is.finite(d$TPH)) && mono(d$TPH, FALSE) && diff(range(d$TPH)) > 0)]
  if (length(M) >= 2) {
    lo <- max(sapply(M, function(d) min(d$TPH))); hi <- min(sapply(M, function(d) max(d$TPH)))
    if (hi > lo) {
      q <- seq(lo, hi, length.out = 8); ag <- sapply(M, function(d) approx(d$TPH, d$age, q, ties = mean)$y)
      inv <- sum(apply(ag, 1, function(r) any(diff(r) > 1)))   # a better site reaching the density more than 1 yr later
      o$R3b <- res(if (inv == 0) "PASS" else "FLAG", inv, sprintf("%d of 8 densities inverted over %d lines", inv, length(M)))
    } else o$R3b <- res("NE", why = "no common stem density range")
  } else o$R3b <- res("NE", why = "fewer than 2 lines with monotone stem loss")
  o
}

## inputs ----------------------------------------------------------------------------------------------------------------
TR <- do.call(rbind, lapply(list.files(W, "^traj__.*\\.csv$", full.names = TRUE), function(f) {
  x <- read.csv(f, stringsAsFactors = FALSE); if (!"VOL" %in% names(x)) x$VOL <- NA_real_
  x[, c("engine", "arm", "type", "site", "origin", "offset", "age", "HT", "TPH", "BAPH", "VOL", "n_plots")] }))
TR$site <- as.integer(round(TR$site))
G <- list(); S <- list(); CMP <- list()
for (ea in unique(paste(TR$engine, TR$arm, sep = "__"))) {
  x <- TR[paste(TR$engine, TR$arm, sep = "__") == ea, ]; eng <- x$engine[1]; arm <- x$arm[1]; volg <- all(is.finite(x$VOL))
  lines <- list(); rows <- list()
  for (t in TYPES) for (o in ORIG) for (s in 1:3) {
    g <- x[x$type == t & x$origin == o & x$site == s, ]; id <- paste(t, o, s, sep = "|")
    d <- if (nrow(g)) interp(g, volg) else NULL
    np <- if (nrow(g)) min(g$n_plots) else 0
    if (is.null(d) || np < MINP || nrow(d) < 3) {
      why <- if (!nrow(g)) "no plots in group" else if (np < MINP) sprintf("%d plots (< %d)", np, MINP) else "fewer than 3 grid ages"
      for (k in REL$id[REL$unit == "line"]) rows[[length(rows) + 1]] <- data.frame(id = k, group = id, st = "NE", metric = NA, why = why)
      next }
    lines[[id]] <- d; lt <- line_tests(d, t)
    for (k in names(lt)) rows[[length(rows) + 1]] <- data.frame(id = k, group = id, st = lt[[k]]$st, metric = lt[[k]]$metric, why = lt[[k]]$why)
  }
  for (t in TYPES) for (o in ORIG) {
    L <- lines[grep(paste0("^", t, "\\|", o, "\\|"), names(lines))]; names(L) <- sub(".*\\|", "", names(L))
    ut <- unit_tests(L)
    for (k in names(ut)) rows[[length(rows) + 1]] <- data.frame(id = k, group = paste(t, o, sep = "|"), st = ut[[k]]$st, metric = ut[[k]]$metric, why = ut[[k]]$why)
  }
  R <- do.call(rbind, rows); R$engine <- eng; R$arm <- arm; G[[ea]] <- R
  ## checker and matrix (needs heights) ----------------------------------------------------------------------------------
  if (length(lines) && all(sapply(lines, function(d) all(is.finite(d$HT))))) {
    D <- do.call(rbind, lapply(names(lines), function(id) { p <- strsplit(id, "\\|")[[1]]
      data.frame(origin = paste(p[1], p[2], sep = ":"), site = as.integer(p[3]), type = p[1], age_class = p[2], lines[[id]]) }))
    f <- file.path(OUT, sprintf("checker_input__%s.csv", ea)); write.csv(D[, c("origin", "site", "age", "HT", "TPH", "BAPH", "QMD", "VOL")], f, row.names = FALSE)
    rep <- system2("Rscript", c(CHK, f, FF, QR), stdout = TRUE, stderr = TRUE); writeLines(rep, file.path(OUT, sprintf("checker_report__%s.txt", ea)))
    ## compare: per line HT_up / TPH_down / Reineke, per unit HT inversions and Eichhorn
    m <- regmatches(rep, regexec("^  (\\S+):(\\S+) site (\\d): (HT_up|TPH_down)=(TRUE|FALSE|NOT_EVALUATED)", rep))
    for (z in m[lengths(m) > 0]) CMP[[length(CMP) + 1]] <- data.frame(engine = eng, arm = arm, id = if (z[5] == "HT_up") "R1a" else "R3a",
      group = paste(z[2], z[3], z[4], sep = "|"), checker = c("TRUE" = "PASS", "FALSE" = "FLAG", "NOT_EVALUATED" = "NE")[[z[6]]])
    m <- regmatches(rep, regexec("^  (\\S+):(\\S+) site (\\d): NOT EVALUATED \\(no line\\)", rep))
    for (z in m[lengths(m) > 0]) CMP[[length(CMP) + 1]] <- data.frame(engine = eng, arm = arm, id = c("R1a", "R3a"),
      group = paste(z[2], z[3], z[4], sep = "|"), checker = "NE")
    m <- regmatches(rep, regexec("^  (\\S+):(\\S+) site (\\d): (slope=\\S+ on \\d+ of \\d+ points (OK|FLAG)|NOT EVALUATED|not in a self-thinning)", rep))
    for (z in m[lengths(m) > 0]) CMP[[length(CMP) + 1]] <- data.frame(engine = eng, arm = arm, id = "R4", group = paste(z[2], z[3], z[4], sep = "|"),
      checker = if (z[6] == "OK") "PASS" else if (z[6] == "FLAG") "FLAG" else "NE")
    m <- regmatches(rep, regexec("^  (\\S+):(\\S+): (HT|VOL) (inversions=(\\d+)/\\d+ compared|NOT EVALUATED)", rep))
    for (z in m[lengths(m) > 0]) CMP[[length(CMP) + 1]] <- data.frame(engine = eng, arm = arm, id = if (z[4] == "HT") "R1b" else "R7b",
      group = paste(z[2], z[3], sep = "|"), checker = if (z[5] == "NOT EVALUATED") "NE" else if (as.integer(z[6]) > 0) "FLAG" else "PASS")
    m <- regmatches(rep, regexec("^  (\\S+):(\\S+): (mean CV=\\S+ over \\d+ site classes (OK|FLAG)|NOT EVALUATED)", rep))
    for (z in m[lengths(m) > 0]) CMP[[length(CMP) + 1]] <- data.frame(engine = eng, arm = arm, id = "R8", group = paste(z[2], z[3], sep = "|"),
      checker = if (z[4] == "NOT EVALUATED") "NE" else if (z[5] == "OK") "PASS" else "FLAG")
    for (t in unique(D$type)) {
      f2 <- file.path(OUT, sprintf("matrix_input__%s__%s.csv", ea, t)); Dt <- D[D$type == t, ]
      write.csv(data.frame(site = Dt$site, origin = Dt$age_class, Dt[, c("age", "HT", "TPH", "BAPH", "QMD", "VOL")]), f2, row.names = FALSE)
      system2("Rscript", c(MAT, f2, file.path(OUT, sprintf("%s__%s_bakuzis_matrix.png", ea, t))), stdout = TRUE, stderr = TRUE)
      unlink(f2)
    }
  }
}
## aggregate curve engines: R7a on their own curves (ages <= 150) ----------------------------------------------------------
agg <- list()
if (file.exists(file.path(W, "curves.csv"))) {
  C <- read.csv(file.path(W, "curves.csv"), stringsAsFactors = FALSE); C <- C[C$age <= 150, ]
  for (ea in unique(paste(C$engine, C$arm, sep = "__"))) {
    x <- C[paste(C$engine, C$arm, sep = "__") == ea, ]; rr <- list()
    for (cv in unique(x$curve)) { g <- x[x$curve == cv, ]; g <- g[order(g$age), ]
      rr[[length(rr) + 1]] <- data.frame(id = "R7a", group = paste(g$type[1], cv, sep = "|"), st = if (mono(g$VOL)) "PASS" else "FLAG",
                                         metric = max(-diff(g$VOL)), why = "own curve, ages 0 to 150 yr") }
    agg[[ea]] <- do.call(rbind, rr); agg[[ea]]$engine <- x$engine[1]; agg[[ea]]$arm <- x$arm[1] }
}
if (file.exists(file.path(W, "landis_lines.csv"))) {
  x <- read.csv(file.path(W, "landis_lines.csv"), stringsAsFactors = FALSE); rr <- list()
  for (k in unique(paste(x$site, x$origin))) { g <- x[paste(x$site, x$origin) == k, ]; g <- g[order(g$age), ]
    rr[[length(rr) + 1]] <- data.frame(id = "R7a", group = paste("ecoregion", g$site[1], g$origin[1], sep = "|"),
      st = if (mono(g$VOL)) "PASS" else "FLAG", metric = max(-diff(g$VOL)), why = sprintf("own line, %d cells, 50 yr", g$n_cells[1])) }
  agg[["landis__no_harvest"]] <- do.call(rbind, rr); agg[["landis__no_harvest"]]$engine <- "landis"; agg[["landis__no_harvest"]]$arm <- "no_harvest"
  if (file.exists(file.path(W, "landis_site_rank.csv"))) {   # C4: site = ecoregion ranked by mean ANPPmax (1 lowest)
    rk <- read.csv(file.path(W, "landis_site_rank.csv")); x$rank <- rk$rank[match(x$site, rk$eco)]; ru <- list()
    for (o in unique(x$origin)) {
      L <- list()
      for (s in sort(unique(x$rank))) { g <- x[x$origin == o & x$rank == s, ]
        if (nrow(g)) { g$HT <- NA_real_; g$TPH <- NA_real_; g$BAPH <- NA_real_; d <- interp(g, TRUE); if (!is.null(d)) L[[as.character(s)]] <- d } }
      ut <- unit_tests(L)
      for (k in names(ut)) ru[[length(ru) + 1]] <- data.frame(id = k, group = paste("ecoregion_rank", o, sep = "|"), st = ut[[k]]$st,
        metric = ut[[k]]$metric, why = ut[[k]]$why, engine = "landis", arm = "no_harvest")
    }
    agg[["landis__no_harvest"]] <- rbind(agg[["landis__no_harvest"]], do.call(rbind, ru))
  }
}
## scores ----------------------------------------------------------------------------------------------------------------
DRV <- c(fvs__default = "FVS-NE default equations; FIA SICOND_FVS and STDAGE (medians where missing); no ingrowth",
  fvs__fvsmodern_bayes = "FVS-NE with fvs-modern posterior multipliers; FIA SICOND_FVS; no ingrowth",
  fvs__study_recal = "FVS-NE posterior plus NCASI study mortality recalibration (MORTMULT, SDIMAX PL/PU, FIXMORT); no ingrowth",
  fvs__acd_default = "FVSacd FS2026.1 binary (not AcadianGY 14.1) on NE keyfiles; FIA SICOND_FVS; no ingrowth",
  acd141__acd_v141_csi14 = "AcadianGY 14.1 with csi fixed at 14 m (no ESI); 14.0.4 BAI target ignores site index; ingrowth 5 cm x 2.5",
  acd141__acd_v141_sicond = "AcadianGY 14.1 with csi = FIA SICOND (ft, base 50) x 0.3048, species specific index as a unit conversion; ingrowth 5 cm x 2.5",
  acd141__acd_v141site = "AcadianGY 14.1, csi = FIA SICOND (ft, base 50) x 0.3048 and stand.tst from FIA TRTCD 10 (track C fix C1); ingrowth 5 cm x 2.5",
  acd141__acd_v141_csi14_mortcal = "AcadianGY 14.1 csi 14 m with mortality x 0.6368 (ACD_MORT_MULT, track B mortcal; MPI v2.1 F2); ingrowth 5 cm x 2.5",
  fvs__default_growcal = "FVS-NE default with one all species BAIMULT 0.8985 (track B growcal; MPI v2.1 F2); no ingrowth",
  osm__continuous_mortcal = "OSM 2.26.1 Acadian with mortality scalar 0.8807 (OSM_MORT_SCALAR, track B mortcal; MPI v2.1 F2); own recruitment",
  osm__continuous = "OSM 2.26.1 Acadian, BGI from the study lookup (PLT_CN, location key, median); own recruitment; not deterministic run to run",
  cem__no_harvest_baseline = "CEM imputation, no harvest baseline, mean of simulations; VOL is VOLCFNET; no height output",
  landis__no_harvest = "LANDIS-II Biomass Succession no harvest, 50 yr; total biomass by initial oldest cohort class and ecoregion; site = ecoregion ranked by mean ANPPmax",
  landis__plotframe_no_harvest = "LANDIS-II Biomass Succession v7 (registered tables) on the T6 sampled plots, one isolated 270 m cell per plot, 100 yr; VOL is total biomass (Mg ha-1); no stems, basal area or height output (track I)",
  cbm_gated__yield_curves = "libcbm gated yield curves by forest type (volume on age)",
  cbm_af__yield_curves = "American Forests Gompertz merchantable volume by FTG x stocking (THIN T0)",
  fia_curves__hybrid_fits = "FIA hybrid carbon on age curves of the Maine cells")
SC <- list(); SUM <- list(); ALL <- c(G, agg)
for (ea in names(ALL)) {
  R <- ALL[[ea]]; eng <- R$engine[1]; arm <- R$arm[1]; tot_e <- tot_n <- tot_p <- 0; c_e <- c_n <- c_p <- 0
  for (i in seq_len(nrow(REL))) {
    k <- REL$id[i]; r <- R[R$id == k, ]
    ev <- sum(r$st %in% c("PASS", "FLAG")); fl <- sum(r$st == "FLAG")
    ne <- if (nrow(r)) sum(r$st == "NE") else if (REL$unit[i] == "line") NL else NU
    em <- r$metric[r$st %in% c("PASS", "FLAG")]
    km <- if (!ev) paste("not evaluated:", paste(unique(r$why[r$st == "NE"]), collapse = "; "), if (!nrow(r)) "no output for this relation" else "")
      else switch(k, R4 = sprintf("median slope %.2f vs -1.605 (range %.2f to %.2f)", median(em), min(em), max(em)),
        R8 = sprintf("median CV %.1f%%", 100 * median(em)), R5 = sprintf("median spacing rise %.2f, max %.2f x running minimum", median(em), max(em)),
        R5c = sprintf("min relative spacing %.3f (median %.3f); linearity evaluated on %d lines, failed on %d", min(em), median(em),
          sum(grepl("R2", r$why)), sum(grepl("FAIL", r$why))),
        R6 = sprintf("min BA %.2f x running maximum", min(em)), R9 = sprintf("median slope ln VOL on ln TPH %.2f", median(em)),
        M1 = sprintf("max line BAPH %.1f m2 ha-1; lines above p99 %d", max(em), sum(r$why == "above p99")),
        M2 = sprintf("max line SDI %.0f; lines above p99 %d", max(em), sum(r$why == "above p99")),
        R1b = , R7b = , R2 = , R3b = sprintf("units with inversions %d of %d", sum(em > 0), ev),
        R1a = sprintf("flagged %d of %d; largest 5 yr HT decrease %.2f m", fl, ev, max(c(0, em))),
        R3a = sprintf("flagged %d of %d; largest 5 yr TPH increase %.0f ha-1", fl, ev, max(c(0, em))),
        R7a = sprintf("flagged %d of %d; largest 5 yr decrease %.3g (engine volume or biomass units)", fl, ev, max(c(0, em))),
        sprintf("flagged %d of %d", fl, ev))
    SC[[length(SC) + 1]] <- data.frame(engine = eng, arm = arm, relation = paste(k, REL$relation[i], sep = "_"), groups_evaluated = ev,
      groups_not_evaluated = ne, groups_flagged = fl, pass_share_of_evaluated = if (ev) round((ev - fl) / ev, 4) else NA,
      coverage_share = round(ev / (ev + ne), 4), key_metric = trimws(km), driver_note = if (ea %in% names(DRV)) DRV[[ea]] else "track G: averaged or regridded member lines (tools/ensemble/p3build.py)")
    if (k != "R5c") { tot_e <- tot_e + ev; tot_n <- tot_n + ne; tot_p <- tot_p + ev - fl }
    if (k != "R5") { c_e <- c_e + ev; c_n <- c_n + ne; c_p <- c_p + ev - fl }
  }
  SUM[[length(SUM) + 1]] <- data.frame(engine = eng, arm = arm, group_relations_evaluated = tot_e, group_relations_not_evaluated = tot_n,
    group_relations_passed = tot_p, realism_score = if (tot_e) round(tot_p / tot_e, 4) else NA, coverage = round(tot_e / (tot_e + tot_n), 4),
    realism_score_R5c = if (c_e) round(c_p / c_e, 4) else NA, coverage_R5c = round(c_e / (c_e + c_n), 4),
    driver_note = if (ea %in% names(DRV)) DRV[[ea]] else "track G: averaged or regridded member lines (tools/ensemble/p3build.py)")
}
write.csv(do.call(rbind, SC), file.path(OUT, "bakuzis_scores.csv"), row.names = FALSE)
write.csv(do.call(rbind, SUM), file.path(OUT, "engine_summary.csv"), row.names = FALSE)
GG <- do.call(rbind, ALL); GG$relation <- REL$relation[match(GG$id, REL$id)]
write.csv(GG[, c("engine", "arm", "id", "relation", "group", "st", "metric", "why")], file.path(OUT, "bakuzis_groups.csv"), row.names = FALSE)
if (length(CMP)) {
  K <- do.call(rbind, CMP); K <- merge(K, GG[, c("engine", "arm", "id", "group", "st")], all.x = TRUE)
  K$st[is.na(K$st)] <- "NE"; K$agree <- K$checker == K$st   # v2: the checker's NOT EVALUATED is compared too
  write.csv(K, file.path(OUT, "checker_vs_scorer.csv"), row.names = FALSE)
  print(aggregate(agree ~ engine + arm + id, K, function(z) sprintf("%d/%d", sum(z), length(z))))
}
print(do.call(rbind, SUM)[, 1:9])
