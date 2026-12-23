# Case study figures from results/case_study/: Figures 5, 6, 7 and S8, S9, S10 (the corridor map, Figure S7, is make_figure_S7.R)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "figstyle.R"))
suppressPackageStartupMessages(library(jsonlite))
O <- function(f) res("case_study", f)
agg <- read.csv(O("agg.csv")); site <- read.csv(O("sites.csv")); grid <- read.csv(O("corridor.csv"))
cv <- read.csv(O("cv_regimes.csv")); imp <- read.csv(O("importance.csv")); dc <- read.csv(O("dropcol.csv"))
coast <- fromJSON(Sys.getenv("CASE_COAST", res("..", "data", "coast_wa.json")), simplifyVector = FALSE)
MKEY <- c(GLM = "GLM", GAM = "GAM", RF = "Standard RF", SpatialRF = "Spatial RF", stRF = "stRF")
FEAT_COL <- c("spatial feature (b, c)" = OI[["blue"]], "temporal (b, c)" = OI[["vermilion"]], "environmental (b, c)" = OI[["grey"]])

# ------------------------------------------------------------------ Figure 5
regimes <- c("random 10-fold" = "random\n10-fold", "site-grouped" = "site\ngrouped", "LORO" = "leave one\nregion out")
cva <- cv[cv$regime %in% names(regimes) & cv$method %in% names(MKEY), ]
cva$value <- ifelse(cva$regime == "LORO" & !is.na(cva$Spearman_within_park), cva$Spearman_within_park, cva$Spearman_pooled)
cva$regime <- factor(regimes[cva$regime], levels = regimes); cva$method <- factor(MKEY[cva$method], levels = MKEY)
pa <- ggplot(cva, aes(regime, value, fill = method)) + geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
  geom_col(position = position_dodge(width = 0.8), width = 0.8) + scale_fill_manual(values = METHOD_COL) +
  labs(x = NULL, y = "Spearman rank correlation", fill = NULL) + theme(axis.text.x = element_text(size = 7.5))
grp <- list("longitude" = "COORD1", "latitude" = "COORD2", "spatial lags" = paste0("LAG", 1:3), "distance fields" = paste0("EDF", 1:8),
            "temporal" = "TEMP1", "depth" = "depth", "light (kd490)" = "kd490", "habitat rank" = "htyperank",
            "thermal (3)" = c("meansummermIST", "maxsummermIST", "CVsummermIST"))
sh <- data.frame(group = names(grp), share = sapply(grp, function(v) 100 * sum(imp$share[imp$feature %in% v])))
sh$kind <- ifelse(sh$group %in% c("longitude", "latitude", "spatial lags", "distance fields"), "spatial feature (b, c)",
                  ifelse(sh$group == "temporal", "temporal (b, c)", "environmental (b, c)"))
sh <- sh[order(-sh$share), ]; sh$group <- factor(sh$group, levels = rev(sh$group))
pb <- ggplot(sh, aes(share, group, fill = kind)) + geom_col(width = 0.75) + scale_fill_manual(values = FEAT_COL) +
  labs(x = "Permutation importance (% of total)", y = NULL, fill = NULL) + theme(axis.text.y = element_text(size = 7.5))
lab <- c(longitude = "longitude", latitude = "latitude", both_coords = "both coordinates", spatial_block = "all spatial features", depth = "depth",
         kd490 = "light (kd490)", htyperank = "habitat rank", meansummermIST = "mean summer SST", maxsummermIST = "max summer SST",
         CVsummermIST = "CV summer SST", temporal = "temporal")
d2 <- dc[dc$removed != "full", ]; d2 <- d2[order(-d2$loss), ]
d2$kind <- ifelse(d2$removed %in% c("longitude", "latitude", "both_coords", "spatial_block"), "spatial feature (b, c)",
                  ifelse(d2$removed == "temporal", "temporal (b, c)", "environmental (b, c)"))
d2$label <- factor(lab[d2$removed], levels = rev(lab[d2$removed]))
pc <- ggplot(d2, aes(loss, label, fill = kind)) + geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.3) + geom_col(width = 0.75) +
  scale_fill_manual(values = FEAT_COL) + labs(x = "Loss in CV rank correlation when removed", y = NULL, fill = NULL) +
  theme(axis.text.y = element_text(size = 7.5))
fig5 <- (pa + pb + pc) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(legend.position = "bottom", legend.text = element_text(size = 7.5))
save_png(fig5, "main/Figure5.png", 11, 4.2)

# ------------------------------------------------------------------ Figure 6
coast_df <- do.call(rbind, lapply(seq_along(coast), function(i) { P <- do.call(rbind, lapply(coast[[i]], unlist))
  if (nrow(P) < 3) return(NULL); data.frame(id = i, lon = P[, 1], lat = P[, 2]) }))
lon0 <- 114.75; lon1 <- 116.05; lat0 <- min(agg$latitude) - 0.12; lat1 <- max(agg$latitude) + 0.12
latbr <- seq(-33.5, -30, 0.5)
base_map <- function() list(
  geom_polygon(data = coast_df, aes(lon, lat, group = id), fill = "#e9e4d8", colour = "grey55", linewidth = 0.2),
  coord_cartesian(xlim = c(lon0, lon1), ylim = c(lat0, lat1), expand = FALSE),
  scale_y_continuous(breaks = latbr, labels = sprintf("%.1f", abs(latbr))),
  labs(x = "Longitude (°E)", y = "Latitude (°S)"),
  theme(axis.text = element_text(size = 7), panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.4), axis.line = element_blank()))
site$region <- factor(site$region, levels = REG)
lab7 <- aggregate(cbind(longitude, latitude) ~ region, site, mean)
p7a <- ggplot() + base_map() +
  geom_point(data = site, aes(longitude, latitude, size = dens, fill = region), shape = 21, stroke = 0.3) +
  geom_text(data = lab7, aes(pmax(lon0 + 0.03, longitude - 0.42), latitude, label = region), size = 2.6, fontface = "bold", hjust = 0) +
  scale_fill_manual(values = REG_COL, guide = "none") + scale_size_area(max_size = 3.2, guide = "none")
vlo <- floor(min(site$dens, grid$pred)); vhi <- ceiling(max(quantile(site$dens, 0.98), max(grid$pred)))
# isobaths: contours of the bathymetry grid itself (averaged to about 1 km so that the lines are legible at this scale),
# clipped to the corridor (vertices within 0.8 of a lattice step of a corridor cell). CASE_BATHY names another grid.
sx <- cos(mean(grid$latitude) * pi / 180); step <- min(diff(sort(unique(round(grid$latitude, 6))))); ISO <- c(-30, -10)
rb <- terra::rast(Sys.getenv("CASE_BATHY", res("..", "data", "bathymetry", "ausbathytopo_2026_250m_swwa.tif")))[[1]]
rb <- terra::crop(rb, terra::ext(min(grid$longitude) - 0.1, max(grid$longitude) + 0.1, min(grid$latitude) - 0.1, max(grid$latitude) + 0.1))
rb <- terra::ifel(is.na(rb) | rb > 0, 0, rb); rb <- terra::aggregate(rb, fact = max(1, round(0.01 / terra::res(rb)[1])), fun = "mean")
cv <- terra::as.contour(rb, levels = ISO); gm <- as.data.frame(terra::geom(cv))
iso <- data.frame(id = as.integer(interaction(gm$geom, gm$part, drop = TRUE)), level = terra::values(cv)$level[gm$geom], lon = gm$x, lat = gm$y)
iso$keep <- sapply(seq_len(nrow(iso)), function(i) min(((iso$lon[i] - grid$longitude) * sx)^2 + (iso$lat[i] - grid$latitude)^2) <= (0.8 * step)^2)
iso$id <- cumsum(c(TRUE, diff(iso$id) != 0) | !c(TRUE, iso$keep[-nrow(iso)]))   # break paths where vertices are dropped
iso <- iso[iso$keep, ]
iso_lab <- do.call(rbind, lapply(split(iso, iso$level), function(s) { s <- s[order(s$lat), ]; s[max(1, round(nrow(s) * c(`-10` = 0.14, `-30` = 0.7)[[as.character(s$level[1])]])), ] }))   # one label per isobath, staggered in latitude
iso_lab$txt <- paste0(abs(iso_lab$level), " m")
sq <- 1.55
p7b <- ggplot() + base_map() +
  geom_point(data = grid, aes(longitude, latitude, colour = pred), shape = 15, size = sq) +
  geom_path(data = iso, aes(lon, lat, group = id), colour = "grey15", linewidth = 0.3, alpha = 0.85) +
  geom_label(data = iso_lab, aes(lon, lat, label = txt), size = 1.9, label.size = 0, label.padding = unit(0.08, "lines"), fill = "white", alpha = 0.8) +
  geom_point(data = site, aes(longitude, latitude, fill = dens, shape = "Observed site"), size = 2.4, stroke = 0.35) +
  scale_colour_distiller(palette = "YlGnBu", direction = 1, limits = c(vlo, vhi), name = "Shoots\n0.04 m²") +
  scale_fill_distiller(palette = "YlGnBu", direction = 1, limits = c(vlo, vhi), guide = "none") +
  scale_shape_manual(values = c("Observed site" = 21), name = NULL) +
  guides(shape = guide_legend(order = 1, override.aes = list(fill = "grey75", size = 2.4)),
         colour = guide_colourbar(order = 2, barheight = unit(45, "pt"), barwidth = unit(5, "pt"), title.position = "top")) +
  theme(legend.position = c(0.84, 0.78), legend.title = element_text(size = 6.5), legend.text = element_text(size = 6),
        legend.background = element_rect(fill = alpha("white", 0.92), colour = NA), legend.spacing.y = unit(2, "pt"),
        legend.key.size = unit(8, "pt"), axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank())
grid$aoa <- factor(ifelse(grid$inside, "Inside AOA", "Outside AOA\n(extrapolation)"), levels = c("Inside AOA", "Outside AOA\n(extrapolation)"))
p7c <- ggplot() + base_map() +
  geom_point(data = grid, aes(longitude, latitude, colour = aoa), shape = 15, size = sq) +
  geom_point(data = site, aes(longitude, latitude), size = 0.9, colour = "black") +
  scale_colour_manual(values = c("Inside AOA" = OI[["skyblue"]], "Outside AOA\n(extrapolation)" = OI[["vermilion"]]), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 3))) +
  theme(legend.position = c(0.97, 0.97), legend.justification = c(1, 1), legend.text = element_text(size = 6), legend.background = element_rect(fill = alpha("white", 0.92), colour = NA),
        legend.key.size = unit(8, "pt"), axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank())
fig6 <- (p7a + p7b + p7c) + plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
save_png(fig6, "main/Figure6.png", 7.6, 7.4)

# ------------------------------------------------------------------ Figure 7
# The yearly maps differ little from one another, because differences among cells are larger than changes within a cell
# and the area of applicability is almost the same in every year. The figure therefore separates what is fixed in space
# from what changes in time:
#   (a) park trajectories: observed park means, held-out predictions, and the reconstruction averaged over the corridor
#       cells at the park's latitudes that are inside the site-year area of applicability in every year (a fixed set);
#   (b) one map of the area of applicability over the 22 years (inside in every year, in some years, in none);
#   (c) change through time by latitude: each cell of the fixed set relative to its own 2003 to 2024 mean, averaged
#       within latitude bands, with observed site-years relative to the site's own mean; same latitude axis as (b).
traj <- read.csv(O("traj.csv")); pk <- read.csv(O("park_reconstruction.csv")); tc <- read.csv(O("temporal_cells.csv")); an <- read.csv(O("hovmoller_anomaly.csv"))
years <- sort(unique(an$year)); ny <- length(years)
gap <- merge(expand.grid(region = REG, year = years), traj[c("region", "year", "obs")], all.x = TRUE); gap <- gap[is.na(gap$obs), ]
park_f <- function(d) { d$park <- factor(REG_L[as.character(d$region)], levels = REG_L[REG]); d }; pk <- park_f(pk); trp <- park_f(traj); gap <- park_f(gap)
pa7 <- ggplot() + geom_rect(data = gap, aes(xmin = year - 0.5, xmax = year + 0.5, ymin = -Inf, ymax = Inf), fill = "grey91") +
  geom_line(data = pk, aes(year, pred, colour = region, linetype = "Reconstruction, supported cells"), linewidth = 0.85) +
  geom_point(data = trp, aes(year, pred, shape = "Held-out prediction"), colour = "grey25", size = 1.4, stroke = 0.5) +
  geom_point(data = trp, aes(year, obs, shape = "Observed park mean"), colour = "black", size = 1.4) +
  facet_wrap(~park, nrow = 1) + scale_colour_manual(values = REG_COL, guide = "none") + scale_linetype_manual(values = c("Reconstruction, supported cells" = "solid"), name = NULL) +
  scale_shape_manual(values = c("Observed park mean" = 16, "Held-out prediction" = 4), breaks = c("Observed park mean", "Held-out prediction"), name = NULL) +
  guides(shape = guide_legend(order = 1), linetype = guide_legend(order = 2, override.aes = list(colour = "grey30"))) +
  scale_x_continuous(breaks = c(2005, 2015), limits = range(years) + c(-0.5, 0.5), expand = c(0, 0)) + coord_cartesian(ylim = c(0, NA), clip = "off") + labs(x = NULL, y = "Shoot density 0.04 m²") +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), strip.text = element_text(size = 8.5, face = "bold"), panel.spacing = unit(8, "pt"), axis.text = element_text(size = 7.5), legend.text = element_text(size = 8))
tc$support <- factor(ifelse(tc$years_inside == ny, "Inside in every year", ifelse(tc$years_inside == 0, "Outside in every year", "Inside in some years")),
                     levels = c("Inside in every year", "Inside in some years", "Outside in every year"))
latA <- min(tc$latitude) - 0.06; latB <- max(tc$latitude) + 0.06; lonA <- 114.82; lonB <- 115.98; stp <- min(diff(sort(unique(round(tc$latitude, 6)))))
pb7 <- ggplot() + geom_tile(data = tc, aes(longitude, latitude, fill = support), width = stp, height = stp) +
  geom_polygon(data = coast_df, aes(lon, lat, group = id), fill = "#e9e4d8", colour = "grey55", linewidth = 0.15) + geom_point(data = site, aes(longitude, latitude), size = 0.6, colour = "black") +
  scale_fill_manual(values = c("Inside in every year" = OI[["skyblue"]], "Inside in some years" = "#C7D9E8", "Outside in every year" = OI[["vermilion"]]), name = "Area of applicability,\n2003 to 2024", drop = FALSE) +
  coord_cartesian(xlim = c(lonA, lonB), ylim = c(latA, latB), expand = FALSE) + scale_x_continuous(breaks = c(115, 115.5), labels = c("115°E", "115.5°E")) +
  scale_y_continuous(breaks = seq(-33.5, -30.5, 0.5), labels = function(v) sprintf("%.1f°S", abs(v))) + labs(x = NULL, y = NULL) + guides(fill = guide_legend(ncol = 1, keywidth = unit(9, "pt"), keyheight = unit(9, "pt"))) +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.title = element_text(size = 7.5), legend.text = element_text(size = 7.5), axis.text = element_text(size = 7),
        panel.border = element_rect(fill = NA, colour = "grey40", linewidth = 0.3))
obs7 <- agg; obs7$anom <- obs7$dens - ave(obs7$dens, obs7$site_uid); obs7 <- obs7[ave(obs7$year, obs7$site_uid, FUN = length) >= 3, ]   # sites with at least three surveyed years
bh <- min(diff(sort(unique(an$lat)))); reg_lat <- aggregate(latitude ~ region, site, mean); A7 <- 12
pc7 <- ggplot() + geom_tile(data = an, aes(year, lat, fill = anomaly), width = 1, height = bh) +
  geom_point(data = obs7, aes(year, latitude, fill = anom), shape = 21, size = 1.3, stroke = 0.2, colour = "grey20") +
  scale_fill_distiller(palette = "BrBG", direction = 1, limits = c(-A7, A7), oob = scales::squish, name = "Difference from the 2003 to 2024 mean of the cell or site (shoots 0.04 m²)",
                       guide = guide_colourbar(barwidth = unit(150, "pt"), barheight = unit(6, "pt"), title.position = "top", title.hjust = 0.5)) +
  coord_cartesian(xlim = range(years) + c(-0.5, 0.5), ylim = c(latA, latB), expand = FALSE) + scale_x_continuous(breaks = seq(min(years), max(years), 3)) +
  scale_y_continuous(breaks = reg_lat$latitude, labels = REG_L[as.character(reg_lat$region)], position = "right") + labs(x = "Year", y = NULL) +
  theme(panel.background = element_rect(fill = "grey92", colour = NA), panel.grid = element_blank(), panel.border = element_rect(fill = NA, colour = "grey40", linewidth = 0.3),
        axis.text = element_text(size = 7.5), legend.position = "bottom", legend.title = element_text(size = 7.5), legend.text = element_text(size = 7))
H7 <- 5.0; W7 <- H7 * ((lonB - lonA) * cos(mean(c(latA, latB)) * pi / 180)) / (latB - latA)   # map panel width that keeps the map in proportion
fig7 <- pa7 / (pb7 + pc7 + plot_layout(widths = unit(c(W7, 1), c("in", "null")))) + plot_layout(heights = unit(c(2.1, H7), "in")) + plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
save_png(fig7, "main/Figure7.png", 8.6, 9.3)

# ------------------------------------------------------------------ Figure S8: latitudinal transect
# The prediction is averaged over the corridor cells of each latitude band that lie inside the static area of applicability
# (the line breaks where none does); the dashed line averages all cells of the band, supported or not.
g2 <- grid; g2$bin <- cut(g2$latitude, 80); g2$out <- 100 * !g2$inside
all_ <- aggregate(cbind(lat = latitude, pred_all = pred, out) ~ bin, g2, mean)
ins <- aggregate(cbind(pred, lo, hi) ~ bin, g2[g2$inside, ], mean)
band <- merge(all_, ins, by = "bin", all.x = TRUE); band <- band[order(band$lat), ]; xlim8 <- range(c(band$lat, site$latitude)) + c(-0.05, 0.05); bw <- 0.9 * min(diff(band$lat))
s8a <- ggplot() +
  geom_ribbon(data = band, aes(lat, ymin = lo, ymax = hi, fill = "80% quantile forest band (supported cells)")) +
  geom_line(data = band, aes(lat, pred_all, linetype = "stRF prediction, all cells of the band"), colour = "grey45", linewidth = 0.5) +
  geom_line(data = band, aes(lat, pred, linetype = "stRF prediction, cells inside the area of applicability"), colour = "black", linewidth = 0.8) +
  geom_point(data = site, aes(latitude, dens, colour = region), size = 1.9, shape = 21, fill = NA, stroke = 0) +
  geom_point(data = site, aes(latitude, dens, fill = region), size = 1.9, shape = 21, stroke = 0.3, show.legend = FALSE) +
  scale_fill_manual(values = c("80% quantile forest band (supported cells)" = "grey82", REG_COL), breaks = "80% quantile forest band (supported cells)", name = NULL) +
  scale_colour_manual(values = REG_COL, labels = REG_L, name = NULL) +
  scale_linetype_manual(values = c("stRF prediction, cells inside the area of applicability" = "solid", "stRF prediction, all cells of the band" = "dashed"),
                        breaks = c("stRF prediction, cells inside the area of applicability", "stRF prediction, all cells of the band"), name = NULL) +
  guides(colour = guide_legend(order = 3, override.aes = list(fill = REG_COL, stroke = 0.3, size = 2.2)), linetype = guide_legend(order = 1, nrow = 1, keywidth = unit(22, "pt"), override.aes = list(colour = c("black", "grey45"), linewidth = c(0.8, 0.5))), fill = guide_legend(order = 2)) +
  scale_x_continuous(breaks = latbr, labels = sprintf("%.1f", abs(latbr)), limits = xlim8) +
  labs(x = NULL, y = "Shoot density 0.04 m²") +
  theme(legend.text = element_text(size = 7.5), legend.box = "vertical", legend.spacing.y = unit(0, "pt"), legend.position = "bottom", axis.text.x = element_blank(), axis.ticks.x = element_blank())
s8b <- ggplot(band, aes(lat, out)) + geom_col(fill = OI[["vermilion"]], width = bw) +
  scale_x_continuous(breaks = latbr, labels = sprintf("%.1f", abs(latbr)), limits = xlim8) + scale_y_continuous(limits = c(0, 100), breaks = c(0, 50, 100)) +
  labs(x = "Latitude (°S)", y = "Cells outside the\narea of applicability (%)") + theme(axis.title.y = element_text(size = 7.5))
figS8 <- (s8a / s8b) + plot_layout(heights = c(1, 0.32), guides = "collect") + plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(legend.position = "bottom", legend.box = "vertical", legend.box.just = "center", legend.margin = margin(1, 0, 1, 0), legend.spacing.y = unit(1, "pt"), legend.text = element_text(size = 7.5))
save_png(figS8, "si/FigureS8.png", 8.6, 6.6)

# ------------------------------------------------------------------ Figure S9: forecast skill
ro <- read.csv(O("rolling_origin.csv")); FC <- c(stRF = OI[["vermilion"]], persistence = OI[["blue"]], climatology = "#666666")
lv <- aggregate(rho_level ~ horizon + method, ro, mean); lv$method <- factor(lv$method, levels = names(FC))
an <- aggregate(rho_anomaly ~ horizon, ro[ro$method == "stRF", ], mean)
pa <- ggplot(lv, aes(horizon, rho_level, colour = method)) + geom_line(linewidth = 0.8) + geom_point(size = 2) + scale_colour_manual(values = FC) +
  scale_x_continuous(breaks = unique(lv$horizon)) + labs(x = "Forecast horizon (years ahead)", y = "Spearman (predicted vs observed)", colour = NULL)
pb <- ggplot(an, aes(horizon, rho_anomaly)) + geom_hline(yintercept = 0, linetype = "22", colour = "grey60") +
  geom_line(colour = OI[["vermilion"]], linewidth = 0.8) + geom_point(colour = OI[["vermilion"]], size = 2) + ylim(-0.35, 0.35) +
  scale_x_continuous(breaks = unique(an$horizon)) + labs(x = "Forecast horizon (years ahead)", y = "Corr(predicted, observed) anomaly")
figS9 <- (pa + pb) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") & theme(legend.position = "bottom")
save_png(figS9, "si/FigureS9.png", 9, 4.2)

# ------------------------------------------------------------------ Figure S10: interval coverage and width
iv <- read.csv(O("intervals.csv")); s <- aggregate(cbind(coverage, width) ~ regime + interval, iv, mean)
IC <- c("ensemble spread" = OI[["grey"]], "QRF" = OI[["blue"]], "split conformal" = OI[["green"]])
s$interval <- factor(s$interval, levels = names(IC))
s$regime <- factor(s$regime, levels = c("interpolation (random 5-fold)", "extrapolation (LORO)"), labels = c("interpolation\n(random 5-fold)", "extrapolation\n(leave one region out)"))
pa <- ggplot(s, aes(regime, coverage, fill = interval)) + geom_col(position = position_dodge(width = 0.8), width = 0.78) +
  geom_hline(aes(yintercept = 0.8, linetype = "nominal 80%"), linewidth = 0.5) + scale_fill_manual(values = IC) + scale_linetype_manual(values = "22") +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) + labs(x = NULL, y = "Empirical coverage of nominal 80% interval", fill = NULL, linetype = NULL)
pb <- ggplot(s, aes(regime, width, fill = interval)) + geom_col(position = position_dodge(width = 0.8), width = 0.78) + scale_fill_manual(values = IC) +
  labs(x = NULL, y = "Mean interval width (shoots 0.04 m²)", fill = NULL)
figS10 <- (pa + pb) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") & theme(legend.position = "bottom")
save_png(figS10, "si/FigureS10.png", 9, 4.2)
