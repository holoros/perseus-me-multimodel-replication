# NH/VT PLT_CN maps for acd143 from the Cardinal extract (FUZZED public positions only; compact csv has no coordinates).
# sdib: brms SDImax lookup by L3 x FIA forest type group, base variant (min_n 30), exactly as Maine (build_me_sdib_maps.R); direct per plot brms median kept separately.
# sf does not load on firebreather (GEOS symbol mismatch); sdimax_fns.R is sourced unchanged except its library(sf) call, which these functions do not use
suppressPackageStartupMessages(library(data.table)); .src <- sub("library\\(sf\\)", "TRUE", readLines(path.expand("~/perseus_me/tracks/acd142/tools/sdimax/sdimax_fns.R"))); eval(parse(text = .src))
O <- path.expand("~/perseus_me/me_state/acd143_nhvt/inputs")
X <- fread(file.path(O, "xfer/nhvt_compact.csv"), colClasses = list(character = c("PLT_CN","l3")))
X[, `:=`(esi_m = esi10 / 10, l2 = sub("\\.[^.]*$", "", l3), FORTYPCD = fortyp)]
lk <- fread(path.expand("~/perseus_me/me_state/acd142/sdimax/sdimax_lookup_brms_l3_l2_type.csv"), colClasses = list(character = c("l3","l2")))
D <- X[!is.na(FORTYPCD) & FORTYPCD > 0 & !is.na(l3) & nzchar(l3)]
e <- sdimax_estimate(type_group_of_fortypcd(D$FORTYPCD), D$l3, D$l2, lk, 30L)
S <- data.table(PLT_CN = D$PLT_CN, sdib = round(e$sdimax, 2), level = e$level)
fwrite(S[, .(PLT_CN, sdib)], file.path(O, "nhvt_sdib_base.csv"))
fwrite(X[is.finite(esi_m), .(PLT_CN, csi = esi_m)], file.path(O, "nhvt_esi.csv"))
fwrite(X[!is.na(l3) & nzchar(l3), .(PLT_CN, l3, l2)], file.path(O, "nhvt_pltcn_eco.csv"))
fwrite(X[is.finite(sdimax_med), .(PLT_CN, sdib = sdimax_med)], file.path(O, "nhvt_sdib_plotjoin_median.csv"))
# coverage on the pair frames actually run
RC <- path.expand("~/perseus_me/ncasi_rc/inputs"); out <- list()
for (st in c("NH","VT")) for (set in c("pairs","treated")) {
  f <- if (set == "pairs") file.path(RC, st, "restricted/pairs_std/pairs_built.csv") else file.path(RC, st, "restricted/treated/treated_pairs.csv")
  P <- fread(f, select = "t1_id", colClasses = list(character = "t1_id")); ids <- trimws(P$t1_id)
  out[[length(out)+1]] <- data.table(state = st, frame = set, n = length(ids),
    esi_valid = sum(ids %in% X[is.finite(esi_m), PLT_CN]), eco_valid = sum(ids %in% X[!is.na(l3) & nzchar(l3), PLT_CN]),
    sdib_lookup = sum(ids %in% S$PLT_CN), sdib_plotjoin = sum(ids %in% X[is.finite(sdimax_med), PLT_CN]), in_extract = sum(ids %in% X$PLT_CN),
    l3_codes = paste(names(table(X[PLT_CN %in% ids, l3])), table(X[PLT_CN %in% ids, l3]), sep = "=", collapse = ";"))
}
R <- rbindlist(out); print(R); fwrite(R, file.path(O, "nhvt_coverage_by_frame.csv"))
print(S[, .N, by = level]); cat("sdib lookup quantiles 5/50/95:", round(quantile(S$sdib, c(.05,.5,.95)), 1), "\n")
m <- merge(S, X[is.finite(sdimax_med), .(PLT_CN, p = sdimax_med)], by = "PLT_CN"); cat("lookup vs direct plot brms median, n", nrow(m), "cor", round(cor(m$sdib, m$p), 3), " median(plot/lookup)", round(median(m$p / m$sdib), 3), "\n")
cat("ESI quantiles 5/50/95 (frame visits):", round(quantile(X$esi_m, c(.05,.5,.95), na.rm = TRUE), 2), "\n")
