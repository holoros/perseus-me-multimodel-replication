# AcadianGY 14.1 (FVS-ACD 14.1) chunk runner for the multimodel-carbon tree list engine (engines/acd141/acd_engine.py).
# PERSEUS-ME engines addendum (docs/PERSEUS_ME_ENGINES_ADDENDUM.md). Loads the 14.1 release stack of holoros/fvs-acd main
# with its own md5 checked loader (engine/load_acd141.R, benchmark ddbh refit on) and the release configuration of
# docs/user-guide.md section 4 and examples/ten_year_projection.R, copied: linked mortality L2, 14.0.4 BAI target, L and T
# terms with rel cap 2.9848, ingrowth at 5.0 cm times 2.5, stand constraint 0.35 / 0.45 / 18 cm, MORTCAL off. Annual steps.
# stand.tst is NA unless the stand file gives tst0 (track C fix C1, FIA TRTCD 10 and TRTYR; advanced by 1 each year),
# otherwise NA (user guide 3.3: T is never applied by guessing a thinning date; the removals here are
# proportional partial harvests over all diameters, not commercial thinnings). Branching: each harvest management starts
# from the no harvest state at its first entry, which is the same state since the model is deterministic and nothing
# differs before that entry; stand.managed turns TRUE at the first entry.
# args: repo trees.csv stands.csv sched.csv out.csv
a <- commandArgs(TRUE)
suppressPackageStartupMessages(library(dplyr))
owd <- setwd(a[1]); source("engine/load_acd141.R"); cf <- load_acd141(); setwd(owd)
TR <- read.csv(a[2], stringsAsFactors = FALSE); ST <- read.csv(a[3], stringsAsFactors = FALSE)
SC <- read.csv(a[4], stringsAsFactors = FALSE)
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
# Track B mortcal (docs/PERSEUS_ME_MORTCAL_PLAN.md): ACD_MORT_MULT scales the annual linked L2 mortality through the
# engine's per tree mort.mult (AcadianGY_14.0.4.r calc_mortality, ops$linked.use.mortmult); 1 = released configuration
MM <- as.numeric(Sys.getenv("ACD_MORT_MULT", "1")); if (MM != 1) OPS0$linked.use.mortmult <- TRUE
refill <- function(x) {
  for (v in c("ddbh.mult", "dht.mult", "mort.mult")) x[[v]][is.na(x[[v]])] <- 1
  x$max.dbh[is.na(x$max.dbh)] <- 200; x$max.height[is.na(x$max.height)] <- 50
  if (MM != 1) x$mort.mult <- MM      # Track B mortcal: every record, recruits included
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
snap <- function(cur, sid, mid, k, cut) {
  data.frame(stand_id = sid, mgmt = mid, k = k, tree = cur$tree, sp = cur$sp, dbh = cur$dbh, ht = cur$ht,
             expf = cur$expf, cut = cut, stringsAsFactors = FALSE)
}
out <- list(); fails <- list()
for (sid in unique(ST$stand_id)) {
  r <- ST[ST$stand_id == sid, ]; t <- TR[TR$stand_id == sid, ]
  res <- tryCatch({
    st <- make_stand(stand.id = sid, csi = r$csi, elev = r$elev_m, region = "ME", esi = NA)
    tree <- data.frame(year = 0, plot = 1L, tree = t$tree, sp = t$sp, dbh = t$dbh, ht = ifelse(is.finite(t$ht) & t$ht > 0, t$ht, NA_real_),
                       hcb = NA_real_, cr = NA_real_, expf = t$expf, form = NA_character_, risk = NA_character_,
                       ddbh.mult = 1, dht.mult = 1, mort.mult = MM, max.dbh = 200, max.height = 50, stringsAsFactors = FALSE)
    m0 <- as.logical(r$managed0); T0 <- if ("tst0" %in% names(r) && is.finite(r$tst0[1])) as.numeric(r$tst0[1]) else NA_real_
    nh <- vector("list", 11); nh[[1]] <- tree; cur <- tree
    for (k in 1:10) {
      cur <- step(cur, st, m0, 5, T0 + 5 * (k - 1)); nh[[k + 1]] <- cur
      if (k == 1) {    # year 0 heights: the engine's predicted start height where FIA gave none (pht of the first step)
        y1 <- step(tree, st, m0, 1, T0); h0 <- y1$pht[match(tree$tree, y1$tree)]
        nh[[1]]$ht <- ifelse(is.na(tree$ht), h0, tree$ht)
      }
    }
    o <- lapply(0:10, function(k) snap(nh[[k + 1]], sid, "no_harvest", k, 0))
    for (mid in setdiff(unique(SC$mgmt[SC$stand_id == sid]), "no_harvest")) {
      s <- SC[SC$stand_id == sid & SC$mgmt == mid, ]; E <- sort(s$offset[is.finite(s$offset)]); f <- s$fraction[1]
      if (!length(E)) next
      k0 <- E[1] / 5; cur <- nh[[k0 + 1]]
      for (k in k0:10) {
        cutv <- if ((5 * k) %in% E) cur$expf * f else 0 * cur$expf
        o[[length(o) + 1]] <- snap(cur, sid, mid, k, cutv)
        cur$expf <- cur$expf - cutv
        if (k < 10) cur <- step(cur, st, TRUE, 5, T0 + 5 * k)
      }
    }
    do.call(rbind, o)
  }, error = function(e) { fails[[length(fails) + 1]] <<- data.frame(stand_id = sid, note = substr(conditionMessage(e), 1, 180)); NULL })
  if (!is.null(res)) out[[length(out) + 1]] <- res
}
write.csv(if (length(out)) do.call(rbind, out) else data.frame(), a[5], row.names = FALSE)
write.csv(if (length(fails)) do.call(rbind, fails) else data.frame(stand_id = character(), note = character()),
          paste0(a[5], ".fail.csv"), row.names = FALSE)
