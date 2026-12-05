# AcadianGY 14.1 no harvest projection for the Bakuzis track T6 (docs/PERSEUS_ME_BAKUZIS_PLAN.md).
# Release configuration copied from engines/acd141/acd141_chunk.R (mk_ops, refill, step, year 0 height rule); only the
# management branches are removed, the number of 5 year steps is an argument and csi is read per stand.
# args: repo trees.csv stands.csv out.csv nsteps
a <- commandArgs(TRUE)
suppressPackageStartupMessages(library(dplyr))
owd <- setwd(a[1]); source("engine/load_acd141.R"); cf <- load_acd141(); setwd(owd)
TR <- read.csv(a[2], stringsAsFactors = FALSE); ST <- read.csv(a[3], stringsAsFactors = FALSE); NS <- as.integer(a[5])
mk_ops <- function() {
  o <- make_ops(use.ingrowth = TRUE, ingrowth.min.dbh = 5.0, ingrowth.thrshld = 0,
                use.cap.dbh = TRUE, use.cap.ht = TRUE,
                use.linked.mortality = TRUE, linked.mortality.mode = "L2",
                linked.coef.file = cf$linked.coef.file, linked.stage3.species.re = TRUE,
                use.dba.v1404 = TRUE, use.smalltree.dg = FALSE,
                use.lsdg.v141 = TRUE, use.thin.v141 = TRUE,
                v141.coef.file = cf$v141.coef.file, v141.rel.cap = 2.9848)
  o$ingrowth.mult <- 2.5; o$use.ddbh.standcon <- TRUE; o$ddbh.standcon.lo <- 0.35; o$ddbh.standcon.hi <- 0.45
  o$ddbh.standcon.qmin <- 18; o$use.mortcal <- FALSE
  o
}
OPS0 <- mk_ops()
# MPI v2.1 F2, track B mortcal: ACD_MORT_MULT through the per tree mort.mult as tools/hindcast_all/acd141_h1_chunk.R; 1 = release
MM <- as.numeric(Sys.getenv("ACD_MORT_MULT", "1")); if (MM != 1) OPS0$linked.use.mortmult <- TRUE
refill <- function(x) {
  for (v in c("ddbh.mult", "dht.mult", "mort.mult")) x[[v]][is.na(x[[v]])] <- 1
  x$max.dbh[is.na(x$max.dbh)] <- 200; x$max.height[is.na(x$max.height)] <- 50
  if (MM != 1) x$mort.mult <- MM      # track B mortcal
  x
}
step <- function(cur, st, managed, n, t0 = NA_real_) {   # t0: stand.tst at the start of the step (fix C1)
  for (i in seq_len(n)) {
    o <- OPS0; o$stand.managed <- managed; o$stand.tst <- if (is.finite(t0)) t0 + i - 1 else NA_real_
    assign("ops", o, envir = globalenv()); assign("stand", st, envir = globalenv())
    cur <- refill(AcadianGYOneStand(tree = cur, stand = st, ops = o))
  }
  cur
}
out <- list(); fails <- list()
for (sid in unique(ST$stand_id)) {
  r <- ST[ST$stand_id == sid, ]; t <- TR[TR$stand_id == sid, ]
  res <- tryCatch({
    st <- make_stand(stand.id = sid, csi = r$csi, elev = r$elev_m, region = "ME", esi = NA)
    tree <- data.frame(year = 0, plot = 1L, tree = t$tree, sp = t$sp, dbh = t$dbh, ht = ifelse(is.finite(t$ht) & t$ht > 0, t$ht, NA_real_),
                       hcb = NA_real_, cr = NA_real_, expf = t$expf, form = NA_character_, risk = NA_character_,
                       ddbh.mult = 1, dht.mult = 1, mort.mult = MM, max.dbh = 200, max.height = 50, stringsAsFactors = FALSE)
    m0 <- as.logical(r$managed0); T0 <- if ("tst0" %in% names(r) && is.finite(r$tst0[1])) as.numeric(r$tst0[1]) else NA_real_; snaps <- vector("list", NS + 1); snaps[[1]] <- tree; cur <- tree
    for (k in 1:NS) {
      cur <- step(cur, st, m0, 5, T0 + 5 * (k - 1)); snaps[[k + 1]] <- cur
      if (k == 1) {
        y1 <- step(tree, st, m0, 1, T0); h0 <- y1$pht[match(tree$tree, y1$tree)]
        snaps[[1]]$ht <- ifelse(is.na(tree$ht), h0, tree$ht)
      }
    }
    do.call(rbind, lapply(0:NS, function(k) { x <- snaps[[k + 1]]
      data.frame(stand_id = sid, k = k, tree = x$tree, sp = x$sp, dbh = x$dbh, ht = x$ht, expf = x$expf, stringsAsFactors = FALSE) }))
  }, error = function(e) { fails[[length(fails) + 1]] <<- data.frame(stand_id = sid, note = substr(conditionMessage(e), 1, 180)); NULL })
  if (!is.null(res)) out[[length(out) + 1]] <- res
}
write.csv(if (length(out)) do.call(rbind, out) else data.frame(), a[4], row.names = FALSE)
write.csv(if (length(fails)) do.call(rbind, fails) else data.frame(stand_id = character(), note = character()),
          paste0(a[4], ".fail.csv"), row.names = FALSE)
