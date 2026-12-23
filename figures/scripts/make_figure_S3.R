# Figure S3: stationarity evidence for the simulated fields (Supplement S2)
#   (a) to (e) empirical semivariograms of the standardised fields against the nominal Matern semivariogram
#       (results/si/field_variograms.csv, written by analysis/09_field_stationarity.R)
#   (f) one realisation of the spatially varying depth coefficient (results/si/coefficient_field_example.csv)
# One shared legend; black and grey only for the curves, so that no colour used for a method or a feature block
# elsewhere in the article is reused with another meaning.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "figstyle.R"))
v <- read.csv(res("si", "field_variograms.csv")); ex <- read.csv(res("si", "coefficient_field_example.csv"))
v$key <- paste(v$panel, v$range_km)
panels <- list(c("Depth covariate 45", "(a) depth covariate, range 45 km"), c("Latent field 30", "(b) latent field, range 30 km"),
               c("Latent field 80", "(c) latent field, range 80 km"), c("Latent field 200", "(d) latent field, range 200 km"),
               c("Coefficient field (non-stationary regime) 250", "(e) coefficient field, range 250 km"))
one <- function(k, lab, legend = FALSE) {
  d <- v[v$key == k, ]; m <- aggregate(cbind(gamma, nominal) ~ lag_km, d, mean)
  long <- rbind(data.frame(lag_km = m$lag_km, value = m$gamma, what = "Mean of the realisations"),
                data.frame(lag_km = m$lag_km, value = m$nominal, what = "Nominal Matérn model"))
  ggplot() + geom_hline(yintercept = 1, colour = "grey80", linewidth = 0.3) +
    geom_line(data = d, aes(lag_km, gamma, group = field, colour = "Individual realisations"), linewidth = 0.25) +
    geom_line(data = long, aes(lag_km, value, colour = what, linetype = what), linewidth = 0.75) +
    scale_colour_manual(values = c("Individual realisations" = "grey70", "Mean of the realisations" = "black", "Nominal Matérn model" = "black"),
                        breaks = c("Individual realisations", "Mean of the realisations", "Nominal Matérn model")) +
    scale_linetype_manual(values = c("Mean of the realisations" = "solid", "Nominal Matérn model" = "22"), guide = "none") +
    guides(colour = guide_legend(override.aes = list(linetype = c("solid", "solid", "22"), linewidth = c(0.4, 0.9, 0.9)))) +
    scale_x_continuous(breaks = seq(0, 200, 50), limits = c(0, 200)) + scale_y_continuous(limits = c(0, 2.05), breaks = seq(0, 2, 0.5)) +
    labs(x = "Lag distance (km)", y = "Semivariance") + tag_in(lab, x = 0.03, y = 0.98, size = 2.9) +
    theme(legend.position = if (legend) "bottom" else "none", legend.key.width = unit(16, "pt"))
}
ps <- lapply(seq_along(panels), function(i) one(panels[[i]][1], panels[[i]][2], legend = TRUE))
pf <- ggplot(ex, aes(x_km, y_km, fill = beta_depth)) + geom_raster() + coord_equal(expand = FALSE) +
  scale_fill_viridis_c(option = "cividis", name = "Depth coefficient", breaks = c(-0.9, -0.6, -0.3),
                       guide = guide_colourbar(title.position = "left", title.vjust = 0.9, barwidth = unit(48, "pt"), barheight = unit(7, "pt"))) +
  scale_x_continuous(breaks = c(0, 200, 400)) + scale_y_continuous(breaks = c(0, 200, 400)) +
  labs(x = "km", y = "km") + tag_in("(f) depth coefficient,\none realisation", x = 0.03, y = 0.98, size = 2.9) +
  theme(legend.title = element_text(size = 7.5))
fig <- wrap_plots(ps[[1]], ps[[2]], ps[[3]], ps[[4]], ps[[5]], pf, ncol = 3, guides = "collect") & theme(legend.position = "bottom", legend.box = "horizontal")
save_png(fig, file.path("si", "FigureS3.png"), width = 7.6, height = 5.5, dpi = 400)
