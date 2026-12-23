# =============================================================================
# 08c_corridor_sensitivity.R — the corridor results of the case study under alternative depth surfaces and domains
# =============================================================================
# Compares five runs of 08_case_study.R (Supplement S7, Tables S12 and S13):
#   main           : results/case_study                          depth from AusBathyTopo 250 m, full corridor (reported)
#   etopo_depth    : results/case_study/sensitivity/etopo_depth    CASE_BATHY=../data/bathymetry/etopo2022_2min_swwa.tif,
#                                                                 depth from a coarse global grid (2 arc-minutes)
#   idw_depth      : .../sensitivity/idw_depth                    CASE_DEPTH=idw, depth interpolated from the sites
#   nearshore_land : .../sensitivity/nearshore_land               CASE_DOMAIN=nearshore_land, cells no farther from land
#                                                                 than the farthest site
#   sampled_depth  : .../sensitivity/sampled_depth                CASE_DOMAIN=sampled_depth, cells no deeper than the
#                                                                 deepest site
# For each run it tabulates corridor depth, the static and site-year areas of applicability and predicted density; for
# the main and idw_depth runs it stratifies the static area of applicability by depth class, distance to land, distance
# to the nearest site and latitude zone; it compares the main run cell by cell with the two other depth surfaces; and it
# summarises the agreement of each grid with the depth measured at the sites and the effect of swapping measured for
# gridded depth at the site locations. Cell geometry comes from results/case_study/corridor_geometry.csv
# (08b_corridor_geometry.R). Writes sensitivity_*.csv into results/case_study/sensitivity.
# Usage: Rscript 08c_corridor_sensitivity.R   (seconds; needs the five runs, see `make case` and `make sensitivity`)
# =============================================================================
suppressPackageStartupMessages(library(jsonlite))
MAIN <- Sys.getenv("CASE_OUT", "../results/case_study"); SENS <- Sys.getenv("SENS_DIR", file.path(MAIN, "sensitivity"))
runs <- list(main = MAIN, etopo_depth = file.path(SENS, "etopo_depth"), idw_depth = file.path(SENS, "idw_depth"), nearshore_land = file.path(SENS, "nearshore_land"), sampled_depth = file.path(SENS, "sampled_depth"))
stopifnot(all(file.exists(file.path(unlist(runs), "corridor.csv"))))
geo <- read.csv(file.path(MAIN, "corridor_geometry.csv")); sites <- read.csv(file.path(MAIN, "sites.csv"))
key <- function(d) paste(round(d$longitude, 6), round(d$latitude, 6))
rd <- function(d) { g <- read.csv(file.path(d, "corridor.csv")); j <- match(key(g), key(geo)); stopifnot(!anyNA(j))
  g$inside <- as.logical(g$inside); g$d_land_km <- geo$d_land_km[j]; g$d_site <- geo$d_site_km[j]; g$absdepth <- abs(g$depth); g }
G <- lapply(runs, rd); meta <- lapply(runs, function(d) fromJSON(file.path(d, "meta.json")))
deep <- max(abs(sites$depth)); maxland <- max(read.csv(file.path(MAIN, "site_geometry.csv"))$d_land_km)
span <- do.call(rbind, lapply(split(sites, sites$region), function(s) data.frame(region = s$region[1], lo = min(s$latitude) - 0.05, hi = max(s$latitude) + 0.05)))
zone <- function(lat) ifelse(sapply(lat, function(l) any(l >= span$lo & l <= span$hi)), "park latitudes", "unmonitored gaps")
pct <- function(x) round(100 * mean(x), 1)

# ---- 1. headline per run
head_tab <- do.call(rbind, lapply(names(G), function(k) { g <- G[[k]]; o <- !g$inside
  data.frame(run = k, cells = nrow(g), depth_min_m = round(min(g$absdepth), 1), depth_median_m = round(median(g$absdepth), 1), depth_max_m = round(max(g$absdepth), 1),
    pct_deeper_than_deepest_site = pct(g$absdepth > deep), pct_outside_aoa = pct(o), DI_threshold = round(meta[[k]]$static_DI_thresh, 3),
    pred_min = round(min(g$pred), 1), pred_max = round(max(g$pred), 1), mean_pred_inside = round(mean(g$pred[!o]), 1), mean_pred_outside = round(mean(g$pred[o]), 1),
    band_width_inside = round(mean((g$hi - g$lo)[!o]), 1), band_width_outside = round(mean((g$hi - g$lo)[o]), 1),
    temporal_pct_outside = round(meta[[k]]$temporal_outside_pct, 1), temporal_DI_threshold = round(meta[[k]]$temporal_DI_thresh, 3)) }))
print(t(head_tab)); write.csv(head_tab, file.path(SENS, "sensitivity_headline.csv"), row.names = FALSE)

# ---- 2. static area of applicability by stratum (main and idw_depth runs, which share the full corridor)
strata <- function(g) list(
  depth = cut(g$absdepth, c(-Inf, deep, 30, 50, Inf), labels = c(sprintf("0 to %g m (sampled range)", deep), sprintf("%g to 30 m", deep), "30 to 50 m", "deeper than 50 m")),
  land = cut(g$d_land_km, c(-Inf, maxland, 20, Inf), labels = c(sprintf("within %.1f km of land (range of the sites)", maxland), sprintf("%.1f to 20 km", maxland), "beyond 20 km")),
  site = cut(g$d_site, c(-Inf, 10, 30, Inf), labels = c("within 10 km of a site", "10 to 30 km", "beyond 30 km")),
  zone = factor(zone(g$latitude)))
by_tab <- do.call(rbind, lapply(c("main", "idw_depth"), function(k) { g <- G[[k]]; st <- strata(g)
  do.call(rbind, lapply(names(st), function(v) { f <- st[[v]]; do.call(rbind, lapply(levels(f), function(l) { i <- f == l
    data.frame(run = k, stratified_by = v, stratum = l, cells = sum(i), pct_of_corridor = pct(i), pct_outside_aoa = if (any(i)) pct(!g$inside[i]) else NA,
               mean_pred = if (any(i)) round(mean(g$pred[i]), 1) else NA) })) })) }))
write.csv(by_tab, file.path(SENS, "sensitivity_by_stratum.csv"), row.names = FALSE)
print(reshape(by_tab[c("run", "stratified_by", "stratum", "cells", "pct_outside_aoa")], idvar = c("stratified_by", "stratum"), timevar = "run", direction = "wide"), row.names = FALSE)

# ---- 3. the main run against the two other depth surfaces on the full corridor, cell by cell
g <- G$main
cmp <- do.call(rbind, lapply(c("etopo_depth", "idw_depth"), function(k) { i <- G[[k]]; stopifnot(all(key(g) == key(i)))
  data.frame(against = k, quantity = c("Spearman correlation of predicted density", "mean absolute difference in predicted density (shoots per 0.04 m2)",
      "Spearman correlation of depth", "mean absolute difference in depth (m)",
      "cells inside the area of applicability under both depth surfaces (%)", "cells outside under the main run but inside under the other surface (%)",
      "cells outside under both (%)", "cells inside under the main run but outside under the other surface (%)", "cells classed alike (%)",
      "depth over the corridor under the other surface, shallowest (m)", "depth over the corridor under the other surface, deepest (m)"),
    value = round(c(cor(g$pred, i$pred, method = "spearman"), mean(abs(g$pred - i$pred)), cor(g$absdepth, i$absdepth, method = "spearman"), mean(abs(g$absdepth - i$absdepth)),
      100 * mean(g$inside & i$inside), 100 * mean(!g$inside & i$inside), 100 * mean(!g$inside & !i$inside), 100 * mean(g$inside & !i$inside), 100 * mean(g$inside == i$inside),
      min(i$absdepth), max(i$absdepth)), 2)) }))
print(cmp, row.names = FALSE); write.csv(cmp, file.path(SENS, "sensitivity_depth_surfaces.csv"), row.names = FALSE)

# ---- 4. site-year area of applicability: cell-years outside by latitude zone, depth class and period
tmp <- do.call(rbind, lapply(names(runs), function(k) { s <- read.csv(file.path(runs[[k]], "temporal_support.csv")); tc <- read.csv(file.path(runs[[k]], "temporal_cells.csv")); ny <- length(unique(s$year))
  p <- function(d) if (nrow(d)) round(100 * sum(d$outside) / sum(d$cells), 1) else NA; sh <- s$depth_class == "within sampled depths"; pk <- s$zone == "park latitudes"
  data.frame(run = k, cell_years = sum(s$cells), pct_outside = p(s), pct_outside_park_latitudes = p(s[pk, ]), pct_outside_gaps = p(s[!pk, ]),
    pct_outside_sampled_depths = p(s[sh, ]), pct_outside_sampled_depths_park_latitudes = p(s[sh & pk, ]), pct_outside_sampled_depths_gaps = p(s[sh & !pk, ]),
    pct_outside_deeper = p(s[!sh, ]), pct_outside_2003_2019 = p(s[s$year <= 2019, ]), pct_outside_2020_2022 = p(s[s$year %in% 2020:2022, ]), pct_outside_2023_2024 = p(s[s$year >= 2023, ]),
    cells_inside_every_year = sum(tc$years_inside == ny), cells_inside_some_years = sum(tc$years_inside > 0 & tc$years_inside < ny), cells_outside_every_year = sum(tc$years_inside == 0)) }))
print(t(tmp)); write.csv(tmp, file.path(SENS, "sensitivity_temporal.csv"), row.names = FALSE)

# ---- 5. gridded against in-situ depth at the sites, for the two grids
se <- read.csv(file.path(runs$etopo_depth, "sites.csv")); stopifnot(all(se$site_uid == sites$site_uid))
sa <- data.frame(site_uid = sites$site_uid, region = sites$region, insitu_depth_m = abs(sites$depth), ausbathytopo_depth_m = abs(sites$depth_grid), etopo_depth_m = abs(se$depth_grid))
write.csv(sa, file.path(SENS, "sensitivity_site_depth_agreement.csv"), row.names = FALSE)
pk <- aggregate(cbind(insitu_depth_m, ausbathytopo_depth_m, etopo_depth_m) ~ region, sa, function(v) round(median(v), 1)); pk$sites <- as.vector(table(sa$region)[pk$region])
pk <- rbind(pk, data.frame(region = "all", insitu_depth_m = round(median(sa$insitu_depth_m), 1), ausbathytopo_depth_m = round(median(sa$ausbathytopo_depth_m), 1), etopo_depth_m = round(median(sa$etopo_depth_m), 1), sites = nrow(sa)))
print(pk, row.names = FALSE); write.csv(pk, file.path(SENS, "sensitivity_depth_by_park.csv"), row.names = FALSE)
# sites whose nearest cell of each grid is land (needs terra and the grids; NA otherwise)
on_land <- function(f) if (requireNamespace("terra", quietly = TRUE) && file.exists(f)) { v <- terra::extract(terra::rast(f)[[1]], cbind(sites$longitude, sites$latitude), method = "simple")[, 1]; sum(is.na(v) | v > 0) } else NA
BD <- file.path("..", "data", "bathymetry"); ag <- function(v) c(nrow(sa), cor(sa$insitu_depth_m, v, method = "spearman"), mean(v - sa$insitu_depth_m), sqrt(mean((v - sa$insitu_depth_m)^2)), median(abs(v - sa$insitu_depth_m)))
da <- data.frame(quantity = c("sites", "Spearman, gridded and in-situ depth", "mean difference, gridded minus in-situ depth (m, positive is deeper)", "root mean squared difference (m)", "median absolute difference (m)", "sites whose nearest grid cell is land"),
                 ausbathytopo = round(c(ag(sa$ausbathytopo_depth_m), on_land(file.path(BD, "ausbathytopo_2026_250m_swwa.tif"))), 3), etopo = round(c(ag(sa$etopo_depth_m), on_land(file.path(BD, "etopo2022_2min_swwa.tif"))), 3))
print(da, row.names = FALSE); write.csv(da, file.path(SENS, "sensitivity_depth_agreement.csv"), row.names = FALSE)

# ---- 6. depth swap at the site locations and the park reconstruction (surveyed site-years)
sw <- read.csv(file.path(MAIN, "site_depth_swap.csv")); swe <- read.csv(file.path(runs$etopo_depth, "site_depth_swap.csv")); stopifnot(nrow(sw) == nrow(swe))
tr <- read.csv(file.path(MAIN, "traj.csv")); pr <- merge(read.csv(file.path(MAIN, "park_reconstruction.csv")), tr[c("region", "year", "obs")])
st <- do.call(rbind, lapply(split(sw, sw$region), function(d) { e <- swe[swe$region == d$region[1], ]; p <- pr[pr$region == d$region[1], ]
  data.frame(region = d$region[1], site_years = nrow(d), observed = mean(d$obs), predicted_measured_depth = mean(d$pred_measured_depth), predicted_ausbathytopo_depth = mean(d$pred_gridded_depth),
             predicted_etopo_depth = mean(e$pred_gridded_depth), change_ausbathytopo = mean(d$pred_gridded_depth - d$pred_measured_depth), change_etopo = mean(e$pred_gridded_depth) - mean(d$pred_measured_depth),
             measured_minus_observed = mean(d$pred_measured_depth - d$obs), park_years = nrow(p), observed_park_mean = mean(p$obs), reconstruction_supported_cells = mean(p$pred), supported_cells = p$cells[1]) }))
num <- sapply(st, is.numeric); st[num] <- round(st[num], 1); print(st, row.names = FALSE); write.csv(st, file.path(SENS, "sensitivity_depth_swap.csv"), row.names = FALSE)
imp <- unlist(meta$main$corridor$aoa_importance); cat("importance shares of the static index (main run):\n"); print(round(pmax(imp, 0) / sum(pmax(imp, 0)), 3))
