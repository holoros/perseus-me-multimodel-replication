# Bakuzis T6, CEM and LANDIS lines (docs/PERSEUS_ME_BAKUZIS_PLAN.md section 6).
# Rscript cem_landis.R cem <per_plot_projections.rds> <plot_groups.csv (restricted)> <out traj csv>
#   CEM no harvest baseline: condition values averaged over simulations, plot values by the plot rule, group means of
#   the sampled plots; offsets 5 to 50 (cycles 1 to 10). Coordinate columns of the rds are never read into the frame.
# Rscript cem_landis.R landis <run dir> <out csv>
#   LANDIS-II no harvest run: per cell total biomass (g m-2) by initial oldest cohort age class and ecoregion.
a <- commandArgs(TRUE)
if (a[1] == "cem") {
  x <- readRDS(a[2])
  x <- as.data.frame(x)[, c("sim", "cycle", "STATECD", "PLT_CN", "CONDID", "CONDPROP_UNADJ", "proj_BA", "proj_tpa", "proj_volcfnet")]
  x <- x[x$STATECD == 23, ]; x$PLT_CN <- sprintf("%.0f", as.numeric(x$PLT_CN))
  g <- read.csv(a[3], colClasses = c(PLT_CN = "character")); g <- g[g$sampled %in% c(TRUE, "True"), ]
  x <- x[x$PLT_CN %in% g$PLT_CN, ]
  m <- aggregate(cbind(proj_BA, proj_tpa, proj_volcfnet) ~ PLT_CN + CONDID + CONDPROP_UNADJ + cycle, x, mean, na.action = na.pass)
  m$ok <- is.finite(m$proj_BA) & is.finite(m$proj_tpa) & is.finite(m$proj_volcfnet)
  bad <- unique(m$PLT_CN[!m$ok]); nc <- tapply(m$cycle, m$PLT_CN, function(z) length(unique(z)))
  bad <- union(bad, names(nc)[nc != 10]); m <- m[!m$PLT_CN %in% bad, ]
  m$BA <- m$CONDPROP_UNADJ * m$proj_BA; m$TPA <- m$CONDPROP_UNADJ * m$proj_tpa; m$V <- m$CONDPROP_UNADJ * m$proj_volcfnet
  p <- aggregate(cbind(BA, TPA, V) ~ PLT_CN + cycle, m, sum)
  p <- merge(p, g[, c("PLT_CN", "forest_prop", "type", "site", "origin", "STDAGE")], by = "PLT_CN")
  p$BAPH <- p$BA / p$forest_prop * 0.2295684; p$TPH <- p$TPA / p$forest_prop * 2.4710538; p$VOL <- p$V / p$forest_prop * 0.0699725
  p$offset <- 5 * p$cycle; p$age <- p$STDAGE + p$offset
  k <- aggregate(cbind(age, TPH, BAPH, VOL) ~ type + site + origin + offset, p, mean)
  n <- aggregate(PLT_CN ~ type + site + origin + offset, p, function(z) length(unique(z))); names(n)[5] <- "n_plots"
  k <- merge(k, n); k$HT <- NA_real_; k$QMD <- sqrt(k$BAPH / k$TPH / (pi / 40000))
  k <- data.frame(engine = "cem", arm = "no_harvest_baseline", k)
  write.csv(k[order(k$type, k$site, k$origin, k$offset), ], a[4], row.names = FALSE)
  cat(sprintf("cem: plots sampled %d, with complete values %d, dropped (missing values or cycles) %d\n",
              nrow(g), length(unique(p$PLT_CN)), length(bad)))
} else {
  suppressPackageStartupMessages(library(terra)); d <- a[2]
  ic <- values(rast(file.path(d, "initial-communities.tif")))[, 1]; eco <- values(rast(file.path(d, "ecoregions.tif")))[, 1]
  cs <- read.csv(file.path(d, "initial-communities.csv")); mx <- tapply(cs$CohortAge, cs$MapCode, max)
  age0 <- as.numeric(mx[as.character(ic)])
  cls <- as.character(cut(age0, c(-1, 30, 70, Inf), labels = c("young", "middle", "mature")))
  out <- list()
  for (t in seq(0, 50, 5)) {
    b <- values(rast(file.path(d, "output", "biomass", sprintf("biomass-TotalBiomass-%d.tif", t))))[, 1]
    k <- is.finite(b) & !is.na(cls) & is.finite(eco)
    z <- aggregate(cbind(VOL = b[k], age0 = age0[k]), list(eco = eco[k], origin = cls[k]), mean)
    n <- aggregate(list(n_cells = b[k]), list(eco = eco[k], origin = cls[k]), length)
    z <- merge(z, n); z$offset <- t; z$age <- z$age0 + t; out[[length(out) + 1]] <- z
  }
  z <- do.call(rbind, out)
  z <- data.frame(engine = "landis", arm = "no_harvest", type = "all", site = z$eco, origin = z$origin, offset = z$offset,
                  age = z$age, VOL = z$VOL, n_cells = z$n_cells, unit = "total biomass g m-2")
  write.csv(z[order(z$site, z$origin, z$offset), ], a[3], row.names = FALSE)
  print(aggregate(n_cells ~ site + origin, z[z$offset == 0, ], sum))
}
