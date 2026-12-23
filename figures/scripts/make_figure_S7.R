# Figure S7: the prediction corridor of the case study (Supplement S7)
#   (a) corridor cells shaded by great-circle distance to the nearest monitoring site
#   (b) corridor cells shaded by great-circle distance to the nearest land
# Reads results/case_study/corridor_geometry.csv and site_geometry.csv (analysis/08b_corridor_geometry.R) and the coastline.
# A neutral grey scale is used for both distances so that no colour carrying a meaning elsewhere in the article is reused.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "figstyle.R"))
suppressPackageStartupMessages(library(jsonlite))
g <- read.csv(res("case_study", "corridor_geometry.csv")); s <- read.csv(res("case_study", "site_geometry.csv"))
coast <- fromJSON(Sys.getenv("CASE_COAST", res("..", "data", "coast_wa.json")), simplifyVector = FALSE)
coast_df <- do.call(rbind, lapply(seq_along(coast), function(i) { P <- do.call(rbind, lapply(coast[[i]], unlist))
  if (nrow(P) < 3) return(NULL); data.frame(id = i, lon = P[, 1], lat = P[, 2]) }))
lon0 <- 114.75; lon1 <- 116.05; lat0 <- min(s$latitude) - 0.12; lat1 <- max(s$latitude) + 0.12; latbr <- seq(-33.5, -30, 0.5)
lab <- aggregate(cbind(longitude, latitude) ~ region, s, mean)
panel <- function(col, name, breaks, yaxis = TRUE) {
  p <- ggplot() + geom_polygon(data = coast_df, aes(lon, lat, group = id), fill = "#e9e4d8", colour = "grey55", linewidth = 0.2) +
    geom_point(data = g, aes(longitude, latitude, colour = .data[[col]]), shape = 15, size = 1.55) +
    geom_point(data = s, aes(longitude, latitude, shape = "Monitoring site"), size = 1.5, fill = "white", colour = "black", stroke = 0.45) +
    geom_text(data = lab, aes(pmax(lon0 + 0.03, longitude - 0.42), latitude, label = region), size = 2.3, fontface = "bold", hjust = 0) +
    scale_colour_gradient(low = "grey88", high = "grey15", name = name, breaks = breaks, limits = c(0, NA)) +
    scale_shape_manual(values = c("Monitoring site" = 21), name = NULL) +
    guides(colour = guide_colourbar(order = 2, barheight = unit(45, "pt"), barwidth = unit(5, "pt"), title.position = "top"),
           shape = if (yaxis) guide_legend(order = 1) else "none") +
    coord_cartesian(xlim = c(lon0, lon1), ylim = c(lat0, lat1), expand = FALSE) +
    scale_y_continuous(breaks = latbr, labels = sprintf("%.1f", abs(latbr))) + labs(x = "Longitude (°E)", y = "Latitude (°S)") +
    theme(axis.text = element_text(size = 7), panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.4), axis.line = element_blank(),
          legend.position = c(0.83, 0.80), legend.title = element_text(size = 6.5), legend.text = element_text(size = 6),
          legend.background = element_rect(fill = alpha("white", 0.92), colour = NA), legend.spacing.y = unit(2, "pt"), legend.key.size = unit(8, "pt"))
  if (!yaxis) p <- p + theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank())
  p
}
fig <- (panel("d_site_km", "Nearest\nsite (km)", seq(0, 60, 20)) + panel("d_land_km", "Nearest\nland (km)", seq(0, 40, 10), yaxis = FALSE)) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
save_png(fig, file.path("si", "FigureS7.png"), 5.4, 7.4, dpi = 400)
