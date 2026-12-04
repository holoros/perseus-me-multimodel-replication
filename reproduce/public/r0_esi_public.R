#!/usr/bin/env Rscript
# Public-coordinate ESI per FIA plot visit. Reads ONLY the public FIADB plot table (LAT, LON as published: fuzzed and swapped) and the ESI raster.
# Same extraction as the published R0.1 step (gdallocationinfo, int16 x 10, nodata -32768, 14 m fallback) at the public position.
# Writes PLT_CN, esi, esi_src (public | fallback_14); counts and quantiles go to release/. No coordinate is written anywhere.
# env: PME_HOME, PME_FIA_ROOT (required), PME_ESI_RASTER, PME_ESI_OUT, PME_OVERWRITE
suppressPackageStartupMessages(library(data.table))
Sys.umask("077")
ev <- function(k, d = NULL) { v <- Sys.getenv(k, ""); if (nzchar(v)) path.expand(v) else if (is.null(d)) stop("set ", k) else path.expand(d) }
PME <- ev("PME_HOME", "~/perseus_me"); FIA <- ev("PME_FIA_ROOT")
RAS <- ev("PME_ESI_RASTER", file.path(PME, "me_state/acd142/ext/esi_v9na_30m_int16x10_MEcrop.tif"))
OUT <- ev("PME_ESI_OUT", file.path(PME, "me_state/acd142/restricted/esi_by_pltcn.csv"))
REL <- ev("PME_ESI_REL", file.path(PME, "me_state/acd142/release"))
if (file.exists(OUT) && Sys.getenv("PME_OVERWRITE", "") != "1") stop("refusing to overwrite existing ", OUT, " (set PME_ESI_OUT elsewhere or PME_OVERWRITE=1)")
stopifnot(unname(tools::md5sum(RAS)) == "2775250a0649110003dd746b095b89d7")   # Maine crop of the ESI v9na 30 m product (A1, R0.1)
P <- fread(file.path(FIA, "ME_PLOT.csv"), select = c("CN", "LAT", "LON"), colClasses = list(character = "CN"))
P[, CN := trimws(CN)]
qv <- function(lat, lon) {   # gdallocationinfo, lon lat per line, wgs84; value/10 or NA
  v <- rep(NA_real_, length(lat)); ok <- is.finite(lat) & is.finite(lon)
  if (any(ok)) {
    f <- tempfile(); on.exit(unlink(f)); fwrite(data.table(lon[ok], lat[ok]), f, col.names = FALSE, sep = " ")
    w <- suppressWarnings(as.numeric(system2("gdallocationinfo", c("-valonly", "-wgs84", RAS), stdin = f, stdout = TRUE)))
    stopifnot(length(w) == sum(ok)); w[!is.finite(w) | w == -32768] <- NA; v[ok] <- w / 10
  }
  v
}
P[, esi_public := qv(LAT, LON)]
P[, esi := fifelse(!is.na(esi_public), esi_public, 14)]
P[, esi_src := fifelse(!is.na(esi_public), "public", "fallback_14")]
out <- P[, .(PLT_CN = CN, esi, esi_src)]
dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE); dir.create(REL, recursive = TRUE, showWarnings = FALSE)
fwrite(out, OUT)
cnt <- out[, .N, by = esi_src]
qs <- out[, as.list(round(quantile(esi, c(.05, .25, .5, .75, .95)), 2)), by = esi_src]
fwrite(merge(cnt, qs, by = "esi_src"), file.path(REL, "r0_esi_public_sources_allvisits.csv"))
print(merge(cnt, qs, by = "esi_src"))
cat("rows", nrow(out), "unique ids", uniqueN(out$PLT_CN), "out md5", unname(tools::md5sum(OUT)), "\n")
