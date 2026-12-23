# =============================================================================
# 08b_corridor_geometry.R — where the prediction corridor lies relative to the sites and the coast (Supplement S7)
# =============================================================================
# Reads results/case_study/corridor.csv and sites.csv (written by 08_case_study.R) and data/coast_wa.json, and computes
# for every corridor cell and every site the great-circle distance to the nearest land (nearest coastline vertex of
# the 100 m coastline, islands included) and, for cells, to the nearest monitoring site. Reports how far the corridor
# extends beyond the cross-shore range of the sites, the relation between depth and distance to land among the sites,
# and, when the corridor file carries the site-interpolated depth (column depth_idw, or depth in version 2.2.0 results),
# the range that inverse distance weighting returns over the corridor.
# Writes results/case_study/corridor_geometry.csv, site_geometry.csv and corridor_geometry_summary.csv.
# Usage: Rscript 08b_corridor_geometry.R   (about 1 min)
# =============================================================================
suppressPackageStartupMessages(library(jsonlite))
OUT <- Sys.getenv("CASE_OUT", "../results/case_study")
g <- read.csv(file.path(OUT, "corridor.csv")); s <- read.csv(file.path(OUT, "sites.csv"))
hav <- function(lon1, lat1, lon2, lat2) { r <- pi / 180; a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2; 6371 * 2 * asin(pmin(1, sqrt(a))) }
coast <- fromJSON(Sys.getenv("CASE_COAST", "../data/coast_wa.json"), simplifyVector = FALSE)
P <- do.call(rbind, lapply(coast, function(poly) do.call(rbind, lapply(poly, unlist))))
P <- P[P[, 1] > min(g$longitude) - 1 & P[, 1] < max(g$longitude) + 1 & P[, 2] > min(g$latitude) - 1 & P[, 2] < max(g$latitude) + 1, ]
d_land <- function(lon, lat) sapply(seq_along(lon), function(i) min(hav(lon[i], lat[i], P[, 1], P[, 2])))
g$d_land_km <- d_land(g$longitude, g$latitude); s$d_land_km <- d_land(s$longitude, s$latitude)
g$d_site_km <- sapply(seq_len(nrow(g)), function(i) min(hav(g$longitude[i], g$latitude[i], s$longitude, s$latitude)))
idw_col <- if ("depth_idw" %in% names(g)) "depth_idw" else "depth"          # version 2.2.0 results hold the interpolated depth in `depth`
q <- function(v, p) as.numeric(quantile(v, p)); mx <- max(s$d_land_km)
sm <- data.frame(quantity = c("sites", "site depth, minimum (m)", "site depth, median (m)", "site depth, maximum (m)",
    "site distance to land, median (km)", "site distance to land, maximum (km)", "Spearman, site depth and distance to land",
    "corridor cells", "cell distance to land, median (km)", "cell distance to land, maximum (km)", "cells farther from land than any site (%)",
    "cell distance to nearest site, median (km)", "cells more than 30 km from the nearest site (%)",
    "site-interpolated depth over the corridor, shallowest (m)", "site-interpolated depth over the corridor, deepest (m)",
    "site-interpolated depth, cells farther from land than any site, mean (m)", "Spearman, site-interpolated depth and distance to land (cells)"),
  value = c(nrow(s), min(abs(s$depth)), median(abs(s$depth)), max(abs(s$depth)), median(s$d_land_km), mx, cor(abs(s$depth), s$d_land_km, method = "spearman"),
    nrow(g), median(g$d_land_km), max(g$d_land_km), 100 * mean(g$d_land_km > mx), median(g$d_site_km), 100 * mean(g$d_site_km > 30),
    min(abs(g[[idw_col]])), max(abs(g[[idw_col]])), mean(abs(g[[idw_col]][g$d_land_km > mx])), cor(abs(g[[idw_col]]), g$d_land_km, method = "spearman")))
sm$value <- round(sm$value, 2); print(sm, row.names = FALSE)
write.csv(g[c("longitude", "latitude", "region", "d_land_km", "d_site_km")], file.path(OUT, "corridor_geometry.csv"), row.names = FALSE)
write.csv(s[c("region", "site_uid", "longitude", "latitude", "depth", "d_land_km")], file.path(OUT, "site_geometry.csv"), row.names = FALSE)
write.csv(sm, file.path(OUT, "corridor_geometry_summary.csv"), row.names = FALSE)
