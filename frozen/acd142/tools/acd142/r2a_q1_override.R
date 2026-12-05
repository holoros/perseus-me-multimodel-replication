# acd142 R2a: Q1 survival (track Q M3, fold 0) rebinding calc_mortality in the regional 14.1 runner. Copied verbatim
# from tracks/v25_Q/tools/v25_Q/bk_chunk_q.R lines 8-26. Sourced only when ACD_Q_SURV=1, after the v141 overlay.
# ---- PERSEUS-ME v2.5 track Q (PREREG.md): Q1 survival swap, all-data fit (fold 0), model ACD_Q_MODEL (default M3)
.q_ct <- read.csv(Sys.getenv("ACD_Q_COEF"), stringsAsFactors = FALSE)
.q_P <- .q_ct[.q_ct$model == Sys.getenv("ACD_Q_MODEL", "M3") & .q_ct$fold == 0, ]; stopifnot(nrow(.q_P) == 4)
.q_map <- read.csv(Sys.getenv("ACD_Q_SGMAP"), stringsAsFactors = FALSE)
calc_mortality <- function(tree.data, plot.data, ...) {
  td <- tree.data; d <- as.numeric(td$dbh); e <- as.numeric(td$expf)
  ok <- is.finite(d) & d > 0 & is.finite(e) & e > 0
  .sp <- as.character(td$sp); .al <- c(RP="RN", PC="PR", AS="WA", SW="OS", HW="OH"); .j <- .sp %in% names(.al); .sp[.j] <- .al[.sp[.j]]  # R2-D1 aliases
  sg <- .q_map$sg[match(.sp, .q_map$sp)]; sg[is.na(sg)] <- "NH"
  ba <- ifelse(ok, pi / 40000 * d^2 * e, 0); sdi <- ifelse(ok, e * (d / 25.4)^1.605, 0)
  bal <- numeric(length(d)); sdit <- numeric(length(d))
  for (pl in unique(td$plot)) {
    i <- which(td$plot == pl)
    bal[i] <- vapply(i, function(k) sum(ba[i][d[i] > d[k]], na.rm = TRUE), 0)
    sdit[i] <- sum(sdi[i])
  }
  P <- .q_P; k <- match(sg, P$sg)
  eta <- P$a[k] + P$b[k] * log(pmax(d, 1e-6)) + P$c[k] * d + P$e[k] * sdit / 1000 + P$d[k] * bal
  out <- tree.data; out$dexpf <- ifelse(ok, e * (1 - exp(-exp(eta))), 0); out
}

cat(sprintf("acd142 R2a: Q1 survival active, model %s, coef md5 %s\n", Sys.getenv("ACD_Q_MODEL","M3"), as.character(tools::md5sum(Sys.getenv("ACD_Q_COEF")))))
