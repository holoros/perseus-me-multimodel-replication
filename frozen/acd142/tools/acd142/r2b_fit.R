# acd142 R2b (A2.2): Q1 M3 form + jurisdiction intercept, pooled ME FIA + NS/NS_LONG + QC tree intervals, leave one
# jurisdiction out. Writes per-LOJO coefficient tables in q1_coef.csv format (restricted/r2b) and pooled tree-level metrics.
suppressPackageStartupMessages(library(data.table)); Sys.umask("077")
R <- path.expand("~/perseus_me/me_state/acd142"); O <- file.path(R, "restricted/r2b")
sgm <- fread("~/perseus_me/me_state/v25_Q/work/sg_map.csv")
al <- c(RP = "RN", PC = "PR", AS = "WA", SW = "OS", HW = "OH")
pl <- c(ABBA="BF",PIRU="RS",ACRU="RM",ACSA3="SM",PIMA="BS",BEPA="PB",TSCA="EH",PIGL="WS",THOC2="WC",PIST="WP",BEAL2="YB",PIRE="RN",
        LALA="TA",FAGR="AB",POTR5="QA",PIAB="NS",BEPO="GB",QURU="RO",FRAM2="WA",PIBA2="JP",POGR4="BT",ACPE="ST",FRNI="BA",PRPE2="PR",
        OSVI="HH",POBA2="BP",PRSE2="BC",FRPE="GA",PODE3="EC",BELE="YB",T_B="OH",T_C="OS")
me <- fread("~/perseus_me/me_state/v25_Q/restricted/surv_frame.csv")[died >= 0, .(jr = "ME", sg, D, BAL, SDI, REMPER, died)]
fv <- fread("~/jobs/fvsacd_survival/frames_v4/tree_intervals_cap15_DATA_2026-09-07.csv",
            select = c("vid1","vid2","tid","Dataset","PlotID","dt","jurisdiction","dsname","managed","fit_ok","SpeciesCD","DBH","PTF","BAL","surv"))
fv <- fv[jurisdiction %in% c("NS","QC") & fit_ok == TRUE & managed == FALSE & is.finite(DBH) & DBH > 0 & is.finite(PTF) & dt > 0]
fv[, SDI := sum(PTF * (DBH / 25.4)^1.605), by = .(Dataset, PlotID, vid1)]
fv[, acd := pl[SpeciesCD]]; fv[acd %in% names(al), acd := al[acd]]; fv[, sg := sgm$sg[match(acd, sgm$sp)]]; fv[is.na(sg), sg := "NH"]
cat("unmapped species rows:", sum(is.na(fv$acd)), "\n")
fv <- fv[, .(jr = jurisdiction, sg, D = DBH, BAL, SDI, REMPER = dt, died = as.integer(surv == 0))]
F <- rbind(me, fv); F[, sg := factor(sg, levels = c("NH","IH","OS","SF"))]; F[, `:=`(lnD = log(D), SDIk = SDI / 1000, lrem = log(REMPER))]
print(F[, .(n = .N, deaths = sum(died), rem = median(REMPER), SDI = median(SDI)), by = jr])
fm <- died ~ 0 + sg + sg:lnD + sg:D + sg:SDIk + BAL + jrf + offset(lrem)
ptab <- function(cf, shift) { g <- levels(F$sg); one <- function(n) if (n %in% names(cf)) unname(cf[[n]]) else 0
  data.frame(model = "M3", sg = g, a = sapply(g, function(s) one(paste0("sg", s))) + shift, b = sapply(g, function(s) one(paste0("sg", s, ":lnD"))),
    c = sapply(g, function(s) one(paste0("sg", s, ":D"))), e = sapply(g, function(s) one(paste0("sg", s, ":SDIk"))), d = one("BAL"), fold = 0, row.names = NULL) }
eta <- function(P, X) { k <- match(as.character(X$sg), P$sg); P$a[k] + P$b[k] * X$lnD + P$c[k] * X$D + P$e[k] * X$SDIk + P$d[k] * X$BAL }
auc <- function(p, y) { r <- rank(p); n1 <- as.numeric(sum(y)); n0 <- as.numeric(sum(!y)); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
q1 <- fread("~/perseus_me/me_state/v25_Q/restricted/q1_coef.csv")[model == "M3" & fold == 0]
res <- list()
for (lo in c("none", "ME", "NS", "QC")) {
  tr <- if (lo == "none") F else F[jr != lo]; tr[, jrf := factor(jr)]
  g <- glm(fm, family = binomial(link = "cloglog"), data = tr, control = glm.control(maxit = 50)); cf <- coef(g); stopifnot(!anyNA(cf))
  je <- c(0, cf[grepl("^jrf", names(cf))]); P <- ptab(cf, mean(je)); P$converged <- g$converged; P$n <- nrow(tr); P$aic <- AIC(g)
  fwrite(P, file.path(O, sprintf("r2b_coef_no%s.csv", lo))); cat("fit without", lo, "n", nrow(tr), "conv", g$converged, "jur effects", round(je, 3), "\n")
  if (lo != "none") { te <- F[jr == lo]; p <- 1 - exp(-exp(eta(P, te)) * te$REMPER); p0 <- 1 - exp(-exp(eta(as.data.frame(q1), te)) * te$REMPER)
    res[[lo]] <- data.table(left_out = lo, trees = nrow(te), deaths = sum(te$died), auc_r2b = auc(p, te$died), lnEO_r2b = log(sum(p) / sum(te$died)),
                            auc_q1 = auc(p0, te$died), lnEO_q1 = log(sum(p0) / sum(te$died))) } }
S <- rbindlist(res); S[, (names(S)[-1]) := lapply(.SD, function(z) round(z, 4)), .SDcols = names(S)[-1]]; print(S)
fwrite(S, file.path(R, "release/r2b_lojo_tree.csv")); cat("r2b fit done\n")
