# AcadianGY 14.1 one cycle projection of pair tree lists for the pair gate (engines/treelist/run_pairs_treelist.py).
# Same stack and release configuration as acd141_chunk.R; nyears annual steps; output k = 0 (heights filled with the
# engine's start height where FIA gave none) and k = 1. args: repo trees.csv stands.csv out.csv
a <- commandArgs(TRUE)
suppressPackageStartupMessages(library(dplyr))
owd <- setwd(a[1]); source("engine/load_acd141.R"); cf <- load_acd141(); setwd(owd)
TR <- read.csv(a[2], stringsAsFactors = FALSE, colClasses = c(stand_id = "character"))
ST <- read.csv(a[3], stringsAsFactors = FALSE, colClasses = c(stand_id = "character"))
OPS0 <- make_ops(use.ingrowth = TRUE, ingrowth.min.dbh = 5.0, ingrowth.thrshld = 0, use.cap.dbh = TRUE, use.cap.ht = TRUE,
                 use.linked.mortality = TRUE, linked.mortality.mode = "L2", linked.coef.file = cf$linked.coef.file,
                 linked.stage3.species.re = TRUE, use.dba.v1404 = TRUE, use.smalltree.dg = FALSE, use.lsdg.v141 = TRUE,
                 use.thin.v141 = TRUE, v141.coef.file = cf$v141.coef.file, v141.rel.cap = 2.9848)
OPS0$ingrowth.mult <- 2.5; OPS0$use.ddbh.standcon <- TRUE; OPS0$ddbh.standcon.lo <- 0.35; OPS0$ddbh.standcon.hi <- 0.45
OPS0$ddbh.standcon.qmin <- 18; OPS0$use.mortcal <- FALSE
# Track B mortcal (docs/PERSEUS_ME_MORTCAL_PLAN.md): ACD_MORT_MULT scales the annual linked L2 mortality through the
# engine's per tree mort.mult (AcadianGY_14.0.4.r calc_mortality, ops$linked.use.mortmult); 1 = released configuration
MM <- as.numeric(Sys.getenv("ACD_MORT_MULT", "1")); if (MM != 1) OPS0$linked.use.mortmult <- TRUE
refill <- function(x) {
  for (v in c("ddbh.mult", "dht.mult", "mort.mult")) x[[v]][is.na(x[[v]])] <- 1
  x$max.dbh[is.na(x$max.dbh)] <- 200; x$max.height[is.na(x$max.height)] <- 50
  if (MM != 1) x$mort.mult <- MM      # Track B mortcal: every record, recruits included
  x
}
out <- list()
for (sid in ST$stand_id) {
  r <- ST[ST$stand_id == sid, ]; t <- TR[TR$stand_id == sid, ]
  res <- tryCatch({
    st <- make_stand(stand.id = sid, csi = r$csi, elev = r$elev_m, region = "ME", esi = NA)
    tree <- data.frame(year = 0, plot = 1L, tree = t$tree, sp = t$sp, dbh = t$dbh, ht = ifelse(is.finite(t$ht) & t$ht > 0, t$ht, NA_real_),
                       hcb = NA_real_, cr = NA_real_, expf = t$expf, form = NA_character_, risk = NA_character_,
                       ddbh.mult = 1, dht.mult = 1, mort.mult = MM, max.dbh = 200, max.height = 50, stringsAsFactors = FALSE)
    cur <- tree; h0 <- NULL
    for (i in seq_len(r$nyears)) {
      o <- OPS0; o$stand.managed <- as.logical(r$managed0); o$stand.tst <- NA_real_
      assign("ops", o, envir = globalenv()); assign("stand", st, envir = globalenv())
      cur <- refill(AcadianGYOneStand(tree = cur, stand = st, ops = o))
      if (i == 1) h0 <- cur$pht[match(tree$tree, cur$tree)]
    }
    t0 <- tree; t0$ht <- ifelse(is.na(tree$ht), h0, tree$ht)
    rbind(data.frame(stand_id = sid, k = 0, tree = t0$tree, sp = t0$sp, dbh = t0$dbh, ht = t0$ht, expf = t0$expf),
          data.frame(stand_id = sid, k = 1, tree = cur$tree, sp = cur$sp, dbh = cur$dbh, ht = cur$ht, expf = cur$expf))
  }, error = function(e) NULL)
  if (!is.null(res)) out[[length(out) + 1]] <- res
}
write.csv(if (length(out)) do.call(rbind, out) else data.frame(), a[4], row.names = FALSE)
