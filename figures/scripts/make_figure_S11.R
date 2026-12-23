# Figure S11: the corridor under the three depth surfaces (Supplement S7).
#   top row:    corridor depth (a) interpolated from the sites, (b) from the coarse global grid (ETOPO 2022 at 2 arc-minutes),
#               (c) from AusBathyTopo 250 m (the analysis reported)
#   bottom row: (d) to (f) the area of applicability computed with the depth of the panel above
# Reads corridor.csv and sites.csv of the main run (results/case_study) and of the comparison runs
# results/case_study/sensitivity/idw_depth and etopo_depth. Depth uses one shared colour scale (a blue-green scale not
# used elsewhere in the article); the applicability colours are those of Figure 6c.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "figstyle.R"))
suppressPackageStartupMessages(library(jsonlite))
gi <- read.csv(res("case_study", "sensitivity", "idw_depth", "corridor.csv")); ge <- read.csv(res("case_study", "sensitivity", "etopo_depth", "corridor.csv")); gg <- read.csv(res("case_study", "corridor.csv"))
s <- read.csv(res("case_study", "sites.csv"))
coast <- fromJSON(Sys.getenv("CASE_COAST", res("..", "data", "coast_wa.json")), simplifyVector = FALSE)
coast_df <- do.call(rbind, lapply(seq_along(coast), function(i) { P <- do.call(rbind, lapply(coast[[i]], unlist)); if (nrow(P) < 3) return(NULL); data.frame(id = i, lon = P[, 1], lat = P[, 2]) }))
lon0 <- 114.75; lon1 <- 116.05; lat0 <- min(s$latitude) - 0.12; lat1 <- max(s$latitude) + 0.12; latbr <- seq(-33.5, -30, 0.5)
base_map <- function(yaxis) list(
  geom_polygon(data = coast_df, aes(lon, lat, group = id), fill = "#e9e4d8", colour = "grey55", linewidth = 0.2),
  coord_cartesian(xlim = c(lon0, lon1), ylim = c(lat0, lat1), expand = FALSE),
  scale_y_continuous(breaks = latbr, labels = sprintf("%.1f", abs(latbr))), scale_x_continuous(breaks = c(115, 115.5, 116)),
  labs(x = "Longitude (°E)", y = "Latitude (°S)"),
  theme(axis.text = element_text(size = 7), panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.4), axis.line = element_blank(),
        legend.title = element_text(size = 6.5), legend.text = element_text(size = 6), legend.key.size = unit(8, "pt")),
  if (!yaxis) theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank()))
dmax <- ceiling(max(abs(gg$depth), abs(ge$depth), abs(gi$depth)) / 10) * 10
depth_panel <- function(g, yaxis) ggplot() + base_map(yaxis) +
  geom_point(data = g, aes(longitude, latitude, colour = abs(depth)), shape = 15, size = 1.3) +
  geom_point(data = s, aes(longitude, latitude), shape = 21, size = 1.1, fill = "white", colour = "black", stroke = 0.35) +
  scale_colour_viridis_c(option = "mako", direction = -1, limits = c(0, dmax), name = "Depth (m)",
                         guide = guide_colourbar(barheight = unit(60, "pt"), barwidth = unit(5, "pt"), title.position = "top"))
aoa_panel <- function(g, yaxis) { g$aoa <- factor(ifelse(as.logical(g$inside), "Inside the area of applicability", "Outside (extrapolation)"), levels = c("Inside the area of applicability", "Outside (extrapolation)"))
  ggplot() + base_map(yaxis) + geom_point(data = g, aes(longitude, latitude, colour = aoa), shape = 15, size = 1.3) +
    geom_point(data = s, aes(longitude, latitude), size = 0.7, colour = "black") +
    scale_colour_manual(values = c("Inside the area of applicability" = OI[["skyblue"]], "Outside (extrapolation)" = OI[["vermilion"]]), name = NULL, drop = FALSE,
                        guide = guide_legend(override.aes = list(size = 3), ncol = 1)) }
top <- (depth_panel(gi, TRUE) + depth_panel(ge, FALSE) + depth_panel(gg, FALSE)) + plot_layout(guides = "collect") & theme(legend.position = "right")
bottom <- (aoa_panel(gi, TRUE) + aoa_panel(ge, FALSE) + aoa_panel(gg, FALSE)) + plot_layout(guides = "collect") & theme(legend.position = "right")
fig <- wrap_plots(top, bottom, ncol = 1) + plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
save_png(fig, "si/FigureS11.png", 8.2, 9.6)
