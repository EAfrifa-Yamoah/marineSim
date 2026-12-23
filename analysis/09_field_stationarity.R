# =============================================================================
# 09_field_stationarity.R — stationarity evidence for the simulated fields (Supplement S2, Figure S3)
# =============================================================================
# Empirical semivariograms of the standardised random fields that build the ground truths, against the
# nominal Matern semivariogram for the same range parameter and smoothness 1.5:
#   depth covariate (range 45 km), latent field (30, 80, 200 km) and the coefficient perturbation field of
#   the non-stationary regime (250 km).
# For each of the 36 fields per panel (6 ground truths x 6 realisations; for the latent field 12 per range),
# the semivariogram is computed from all pairs of cells separated along a row or a column of the 50 x 50
# lattice, at lags of 8 to 200 km (half the domain).
# Also records the range convention: practical range (correlation 0.05) as a multiple of the range parameter.
# Writes results/si/field_variograms.csv, results/si/field_range_convention.csv and
# results/si/coefficient_field_example.csv (one realisation of the depth coefficient, for the map panel).
# Usage: Rscript 09_field_stationarity.R   (about 10 s)
# =============================================================================
suppressPackageStartupMessages(library(marineSim))
OUT <- file.path(Sys.getenv("ABL_OUT_DIR", "../results"), "si"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
GRID <- marineSim:::GRID; CELL <- marineSim:::CELL_KM; LAGS <- 1:25          # 8 to 200 km
matern15 <- function(h, rho) (1 + sqrt(3) * h / rho) * exp(-sqrt(3) * h / rho)   # correlation, smoothness 1.5
semivar <- function(z) sapply(LAGS, function(k) {                              # row and column pairs at lag k cells
  dr <- z[(1 + k):GRID, ] - z[1:(GRID - k), ]; dc <- z[, (1 + k):GRID] - z[, 1:(GRID - k)]
  0.5 * mean(c(dr^2, dc^2)) })
rows <- list()
add <- function(panel, rho, id, z) rows[[length(rows) + 1]] <<- data.frame(panel = panel, range_km = rho, field = id,
  lag_km = LAGS * CELL, gamma = semivar(z), nominal = 1 - matern15(LAGS * CELL, rho))
example <- NULL
for (wg in world_grid(0:5)) {
  w <- make_world(wg$stat, wg$range_km, n_time = 1, seed = wg$seed); id <- sprintf("%s_%d", wg$cfg, wg$real)
  add("Depth covariate", 45, id, w$depth)
  add("Latent field", wg$range_km, id, w$spatial_re / 2.55)
  if (!wg$stat) { add("Coefficient field (non-stationary regime)", 250, id, (w$b_depth + 0.55) / 0.20)
    if (is.null(example) && wg$range_km == 80) { xy <- cell_xy(seq_len(GRID * GRID))
      example <- data.frame(x_km = xy[, 1], y_km = xy[, 2], beta_depth = as.vector(w$b_depth), world = id) } }
}
v <- do.call(rbind, rows); write.csv(v, file.path(OUT, "field_variograms.csv"), row.names = FALSE)
write.csv(example, file.path(OUT, "coefficient_field_example.csv"), row.names = FALSE)
# range convention
mult <- uniroot(function(x) (1 + x) * exp(-x) - 0.05, c(1, 20))$root / sqrt(3)
rc <- data.frame(range_km = c(26, 30, 35, 45, 60, 80, 120, 200, 250)); rc$correlation_at_range <- matern15(rc$range_km, rc$range_km)
rc$practical_range_km <- round(mult * rc$range_km); rc$multiplier <- mult
write.csv(rc, file.path(OUT, "field_range_convention.csv"), row.names = FALSE)
# summary printed for the text of Supplement S2
agg <- aggregate(cbind(gamma, nominal) ~ panel + range_km + lag_km, v, mean)
cat(sprintf("practical range = %.2f x range parameter; correlation at the range parameter = %.2f\n", mult, matern15(1, 1)))
for (p in unique(paste(agg$panel, agg$range_km))) { a <- agg[paste(agg$panel, agg$range_km) == p, ]
  n <- length(unique(v$field[paste(v$panel, v$range_km) == p]))
  cat(sprintf("%-48s n = %2d  semivariance at 48 / 104 / 200 km: empirical %.2f / %.2f / %.2f, nominal %.2f / %.2f / %.2f\n", p, n,
      a$gamma[a$lag_km == 48], a$gamma[a$lag_km == 104], a$gamma[a$lag_km == 200], a$nominal[a$lag_km == 48], a$nominal[a$lag_km == 104], a$nominal[a$lag_km == 200])) }
cat(sprintf("depth coefficient in the example non-stationary field: %.2f to %.2f (mean %.2f)\n", min(example$beta_depth), max(example$beta_depth), mean(example$beta_depth)))
