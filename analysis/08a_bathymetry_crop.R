# =============================================================================
# 08a_bathymetry_crop.R — bathymetry crops for the case study corridor
# =============================================================================
# Writes the two depth grids of data/bathymetry, both for 114.2 to 116.4 E and 34.4 to 29.6 S, elevation in metres,
# negative below sea level.
#
# 1. ausbathytopo_2026_250m_swwa.tif (the grid used by the analysis) and ausbathytopo_2026_250m_swwa_tid.tif
#    Source: AusBathyTopo 250m (Australia) 2026 Grid (Purdon, Berry, Siwabessy and Spinoccia, 2026, Geoscience Australia,
#    https://pid.geoscience.gov.au/dataset/ga/151280; CC BY 4.0), files AusBathyTopo_Australia_2026_250m_MSL_cog.tif
#    (elevation relative to mean sea level, 0.0025 degrees, WGS 84) and ..._MSL_tid.tif (type identifier of the source
#    of each cell). Land cells hold positive elevations.
#    Usage: Rscript 08a_bathymetry_crop.R ausbathytopo /path/to/..._MSL_cog.tif /path/to/..._MSL_tid.tif
#
# 2. etopo2022_2min_swwa.tif (the coarse grid of the comparison run, Supplement S7)
#    Source: NOAA ETOPO 2022 global relief model (60 arc-second surface, file ETOPO_2022_v1_60s_N90W180_surface.nc), as
#    redistributed at 2 arc-minutes with land masked in the object `dd_rbathy_cont` of the ggOceanMapsLargeData
#    repository (https://github.com/MikkoVihtakari/ggOceanMapsLargeData, data/dd_rbathy_cont.rda, commit f3b189e).
#    Land cells are NA.
#    Usage: Rscript 08a_bathymetry_crop.R etopo /path/to/dd_rbathy_cont.rda
# =============================================================================
suppressPackageStartupMessages(library(terra))
a <- commandArgs(TRUE); if (length(a) < 2) stop("usage: 08a_bathymetry_crop.R ausbathytopo <cog.tif> <tid.tif>  |  08a_bathymetry_crop.R etopo <dd_rbathy_cont.rda>")
dir_out <- file.path("..", "data", "bathymetry"); dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)
if (a[1] == "ausbathytopo") {
  r <- rast(a[2]); e <- ext(114.2, 116.4, -34.4, -29.6)
  if (!is.lonlat(r)) e <- ext(project(as.polygons(e, crs = "EPSG:4326"), crs(r)))
  out <- file.path(dir_out, "ausbathytopo_2026_250m_swwa.tif"); x <- crop(r, e); writeRaster(x, out, overwrite = TRUE, gdal = "COMPRESS=DEFLATE")
  cat(sprintf("wrote %s: %d x %d cells of %.4f degrees, elevation %.1f to %.1f m, %.1f%% above sea level\n", out, ncol(x), nrow(x), res(x)[1],
              global(x, "min", na.rm = TRUE)[1, 1], global(x, "max", na.rm = TRUE)[1, 1], 100 * global(x > 0, "mean", na.rm = TRUE)[1, 1]))
  if (length(a) >= 3) { out <- file.path(dir_out, "ausbathytopo_2026_250m_swwa_tid.tif"); writeRaster(crop(rast(a[3]), e), out, overwrite = TRUE, gdal = "COMPRESS=DEFLATE"); cat("wrote", out, "\n") }
} else if (a[1] == "etopo") {
  e <- new.env(); load(a[2], envir = e); st <- e$dd_rbathy_cont$raster
  d <- attr(st, "dimensions"); m <- st[[1]]                                    # matrix [x, y], depth in metres, positive down, NA on land
  lon <- d$x$offset + (seq_len(nrow(m)) - 0.5) * d$x$delta; lat <- d$y$offset + (seq_len(ncol(m)) - 0.5) * d$y$delta
  ix <- which(lon >= 114.2 & lon <= 116.4); iy <- which(lat >= -34.4 & lat <= -29.6); sub <- m[ix, iy]
  r <- rast(nrows = length(iy), ncols = length(ix), xmin = min(lon[ix]) - d$x$delta / 2, xmax = max(lon[ix]) + d$x$delta / 2,
            ymin = min(lat[iy]) - abs(d$y$delta) / 2, ymax = max(lat[iy]) + abs(d$y$delta) / 2, crs = "EPSG:4326")
  values(r) <- -as.vector(sub[, order(lat[iy], decreasing = TRUE)]); names(r) <- "elevation_m"
  out <- file.path(dir_out, "etopo2022_2min_swwa.tif"); writeRaster(r, out, overwrite = TRUE, gdal = c("COMPRESS=DEFLATE"))
  cat(sprintf("source layer %s; wrote %s: %d x %d cells of %.4f degrees, elevation %.1f to %.1f m, %.1f%% land (NA)\n",
              names(st), out, ncol(r), nrow(r), res(r)[1], min(values(r), na.rm = TRUE), max(values(r), na.rm = TRUE), 100 * mean(is.na(values(r)))))
} else stop("first argument must be ausbathytopo or etopo")
