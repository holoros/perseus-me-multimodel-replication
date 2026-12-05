#!/usr/bin/env Rscript
# bakuzis_check_step_aware_v2.R  --  Bakuzis-matrix consistency check, silent-pass fix (3 November 2026)
# Usage: Rscript bakuzis_check_step_aware_v2.R trajectories.csv [form_factor=0.40] [qmd_rate=0.10]
# Input as the step-aware checker (bakuzis_check_step_aware.R, md5 297e2ef3261024d0bc7ad11871afc539),
# which stays unchanged beside this file. Base R only.
#
# Defect fixed (PERSEUS-ME track C, fix C6). The step-aware checker passed axes it never evaluated:
#   A  Monotonicity: a site slot with no line gives mono(numeric(0)) = all(logical(0)) = TRUE, so it printed
#      HT_up=TRUE TPH_down=TRUE for an empty slot. A line with fewer than 2 ages cannot be tested either.
#   B  Site ordering: an age where any site class is missing was skipped, yet the line printed
#      "inversions=0/n" with n the count of all ages in the file, so a unit with no age carrying all
#      site classes read as 0 of n inversions, a clean pass.
#   C  Eichhorn: with a site slot missing, min/max over an empty vector gave Inf/-Inf and the unit was
#      dropped without a line, so the axis vanished from the report instead of reading NOT EVALUATED.
# This version prints NOT EVALUATED for each such case, counts compared ages (inversions=k/compared,
# with the file's age count beside it), and the summary gives evaluated, not evaluated and flagged
# counts for every block, so FLAGS: 0 cannot be read without the number of axes behind it.
# Site ordering compares only the site classes present in each origin and requires at least 2 of them
# at an age; an age is compared only when every present site class has a value there.

args <- commandArgs(trailingOnly = TRUE)
csv  <- if (length(args) >= 1) args[1] else stop("supply a trajectories CSV")
ff   <- if (length(args) >= 2) as.numeric(args[2]) else 0.40
qrate<- if (length(args) >= 3) as.numeric(args[3]) else 0.10
d <- read.csv(csv, stringsAsFactors = FALSE)
if (!"origin" %in% names(d)) d$origin <- "all"
if (!"VOL"    %in% names(d)) d$VOL <- d$BAPH * d$HT * ff
d <- d[order(d$origin, d$site, d$age), ]
sites   <- sort(unique(d$site))
origins <- unique(d$origin)
flags <- character(0)
cnt <- list()                                  # per block: evaluated, not evaluated, flagged
bump <- function(b, k) { if (is.null(cnt[[b]])) cnt[[b]] <<- c(ev = 0L, ne = 0L, fl = 0L); cnt[[b]][k] <<- cnt[[b]][k] + 1L }
mono  <- function(x, inc = TRUE, tol = 1e-6) if (inc) all(diff(x) >= -tol) else all(diff(x) <= tol)
okv   <- function(x) sum(is.finite(x))
cat(strrep("=", 64), "\nBAKUZIS ASSESSMENT (v2, silent-pass fix):", csv, "\n", strrep("=", 64), "\n", sep = "")

## 1 + 3 monotonicity -----------------------------------------------------------------------------
cat("\n[1/3 Monotonicity] HT increasing, TPH decreasing with age:\n")
for (o in origins) for (s in sites) {
  g <- d[d$origin == o & d$site == s, ]
  if (nrow(g) == 0) { cat(sprintf("  %s site %s: NOT EVALUATED (no line)\n", o, s)); bump("HT_up", "ne"); bump("TPH_down", "ne"); next }
  for (ax in c("HT", "TPH")) {
    b <- if (ax == "HT") "HT_up" else "TPH_down"
    x <- g[[ax]][is.finite(g[[ax]])]
    if (length(x) < 2) { cat(sprintf("  %s site %s: %s=NOT_EVALUATED (%d finite ages)\n", o, s, b, length(x))); bump(b, "ne"); next }
    ok <- mono(x, ax == "HT"); bump(b, "ev"); if (!ok) bump(b, "fl")
    cat(sprintf("  %s site %s: %s=%s\n", o, s, b, ok))
    if (!ok) flags <- c(flags, sprintf("%s not monotone %s (%s site %s)", ax, if (ax == "HT") "up" else "down", o, s))
  }
}

## 1 + 7 site ordering ----------------------------------------------------------------------------
cat("\n[1/7 Site ordering] HT and VOL ordered by site at each age (ages where every present site class has a value):\n")
ageset <- sort(unique(d$age))
for (o in origins) {
  ps <- sites[sapply(sites, function(s) any(d$origin == o & d$site == s))]
  for (ax in c("HT", "VOL")) {
    b <- paste0(ax, "_site_order")
    if (length(ps) < 2) { cat(sprintf("  %s: %s NOT EVALUATED (%d site class present)\n", o, ax, length(ps))); bump(b, "ne"); next }
    inv <- 0L; cmp <- 0L
    for (a in ageset) {
      v <- sapply(ps, function(s) { z <- d[[ax]][d$origin == o & d$site == s & d$age == a]; if (length(z)) z[1] else NA })
      if (any(!is.finite(v))) next
      cmp <- cmp + 1L; if (is.unsorted(v)) inv <- inv + 1L
    }
    if (cmp == 0) { cat(sprintf("  %s: %s NOT EVALUATED (no age carries all %d present site classes; %d ages in file)\n", o, ax, length(ps), length(ageset))); bump(b, "ne"); next }
    bump(b, "ev"); if (inv) bump(b, "fl")
    cat(sprintf("  %s: %s inversions=%d/%d compared ages (%d site classes; %d ages in file)\n", o, ax, inv, cmp, length(ps), length(ageset)))
    if (inv) flags <- c(flags, sprintf("%s site-ordering inverted at %d of %d compared ages (%s)%s", ax, inv, cmp, o,
                                       if (ax == "VOL") " [check self-thinning/SDImax]" else ""))
  }
}

## 4 Reineke slope (unchanged from the step-aware checker, plus empty-slot accounting) -------------
steps <- unlist(lapply(origins, function(o) unlist(lapply(sites, function(s) {
  a <- d$age[d$origin == o & d$site == s]; if (length(a) > 1) stats::median(diff(sort(a))) else NA_real_ }))))
step_med <- stats::median(steps, na.rm = TRUE)
cat(sprintf("\n[4 Reineke] log(TPH)~log(QMD) self-thinning slope (target ~ -1.605).\n  Median age step %.3g yr; self-thinning screen QMD advance > %.3g cm yr-1, i.e. > %.3g cm per step.\n",
            step_med, qrate, qrate * step_med))
for (o in origins) for (s in sites) {
  g <- d[d$origin == o & d$site == s, ]; g <- g[order(g$age), ]
  if (nrow(g) < 2) { cat(sprintf("  %s site %s: NOT EVALUATED (%d ages)\n", o, s, nrow(g))); bump("Reineke", "ne"); next }
  stp <- stats::median(diff(g$age)); if (!is.finite(stp) || stp <= 0) stp <- step_med
  keep <- c(TRUE, diff(g$QMD) > qrate * stp); gk <- g[keep, ]
  loses_stems <- (max(g$TPH) - min(g$TPH)) / max(g$TPH) > 0.01
  if (nrow(gk) >= 3 && sd(log(gk$QMD)) > 1e-3) {
    sl <- coef(lm(log(TPH) ~ log(QMD), gk))[2]; ok <- is.finite(sl) && sl > -2.2 && sl < -1.2
    bump("Reineke", "ev"); if (!ok) bump("Reineke", "fl")
    cat(sprintf("  %s site %s: slope=%.2f on %d of %d points %s\n", o, s, sl, nrow(gk), nrow(g), ifelse(ok, "OK", "FLAG")))
    if (!ok) flags <- c(flags, sprintf("Reineke slope %.2f off (%s site %s)", sl, o, s))
  } else if (loses_stems) {
    bump("Reineke", "ne")
    cat(sprintf("  %s site %s: NOT EVALUATED, screen left %d of %d points while the stand loses %.1f%% of its stems - FLAG\n",
                o, s, nrow(gk), nrow(g), 100 * (max(g$TPH) - min(g$TPH)) / max(g$TPH)))
    flags <- c(flags, sprintf("Reineke NOT EVALUATED, screen left %d of %d points on a self-thinning trajectory (%s site %s); check the age step against qmd_rate",
                              nrow(gk), nrow(g), o, s))
  } else {
    bump("Reineke", "ne")
    cat(sprintf("  %s site %s: not in a self-thinning regime (stem count flat, QMD capped) - Reineke n/a\n", o, s))
  }
}

## 8 Eichhorn -------------------------------------------------------------------------------------
cat("\n[8 Eichhorn] volume-height site independence (CV of VOL across present site classes at matched HT):\n")
for (o in origins) {
  ps <- sites[sapply(sites, function(s) okv(d$HT[d$origin == o & d$site == s]) >= 2)]
  if (length(ps) < 2) { cat(sprintf("  %s: NOT EVALUATED (%d site classes with 2 or more heights)\n", o, length(ps))); bump("Eichhorn", "ne"); next }
  hi <- max(sapply(ps, function(s) min(d$HT[d$origin == o & d$site == s], na.rm = TRUE)))
  hx <- min(sapply(ps, function(s) max(d$HT[d$origin == o & d$site == s], na.rm = TRUE)))
  if (!(hx > hi)) { cat(sprintf("  %s: NOT EVALUATED (no common height range across %d site classes)\n", o, length(ps))); bump("Eichhorn", "ne"); next }
  grid <- seq(hi, hx, length.out = 8)
  cv <- sapply(grid, function(hg) {
    vv <- sapply(ps, function(s) { g <- d[d$origin == o & d$site == s, ]; approx(g$HT, g$VOL, hg, rule = 2, ties = mean)$y })
    sd(vv) / mean(vv) })
  m <- mean(cv); ok <- is.finite(m) && m < 0.15
  bump("Eichhorn", "ev"); if (!ok) bump("Eichhorn", "fl")
  cat(sprintf("  %s: mean CV=%.1f%% over %d site classes %s\n", o, 100 * m, length(ps), ifelse(ok, "OK (site-independent)", "FLAG (site-dependent V-H)")))
  if (!ok) flags <- c(flags, sprintf("Eichhorn: V-H site-dependent CV %.0f%% (%s)", 100 * m, o))
}

## summary ----------------------------------------------------------------------------------------
cat("\n", strrep("=", 64), "\nFLAGS: ", length(flags), "\n", sep = "")
cat("COVERAGE (block: evaluated / not evaluated / flagged)\n")
tot <- c(ev = 0L, ne = 0L, fl = 0L)
for (b in names(cnt)) { x <- cnt[[b]]; tot <- tot + x; cat(sprintf("  %-15s %d / %d / %d\n", b, x["ev"], x["ne"], x["fl"])) }
cat(sprintf("  %-15s %d / %d / %d\n", "ALL", tot["ev"], tot["ne"], tot["fl"]))
if (length(flags)) for (f in flags) cat("  - ", f, "\n", sep = "")
if (tot["ev"] == 0) cat("  WARNING: no axis was evaluated. FLAGS: 0 says nothing about this projection.\n") else
  if (!length(flags)) cat(sprintf("  none on the %d evaluated axes (falsification failed; not a confirmation of accuracy); %d axes NOT EVALUATED are not passes\n", tot["ev"], tot["ne"]))
for (b in names(cnt)) if (cnt[[b]]["ev"] == 0) cat(sprintf("  WARNING: block %s was never evaluated.\n", b))
cat(strrep("=", 64), "\nInterpret with references/bakuzis-method.md: map each flag to the responsible submodel and a refinement.\n", sep = "")
