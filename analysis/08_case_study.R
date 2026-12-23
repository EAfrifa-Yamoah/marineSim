# =============================================================================
# 08_case_study.R — Posidonia sinuosa case study (Section 4 and Supplement S7 to S9)
# Mirrors the corrected Python pipeline (case_study_corrected*.py, case_maps.py,
# make_temporal_hovmoller.py) choice for choice: aggregation and imputation, the four
# feature blocks (IDW same-year lags with fallbacks, k = 8 k-means distance fields,
# previous-year regional mean), ranger with 400 trees / min node 3 / mtry = 0.6 p, log1p
# response, three validation regimes, permutation and drop-column importance, coastal
# corridor with leaf raw-scale prediction and 80% bands, static and temporal AOA,
# rolling-origin forecasts, and interval coverage.
#
# Corridor covariates (version 2.3.0). Depth at the corridor cells is read from a bathymetry grid, because
# depth increases offshore and inverse distance weighting from the sites cannot return water deeper than the
# deepest site. The grid defaults to data/bathymetry/ausbathytopo_2026_250m_swwa.tif, a crop of AusBathyTopo 250m
# (Australia) 2026 (Geoscience Australia; provenance in data/bathymetry/README.md). Set CASE_BATHY to any other raster
# readable by terra (longitude and latitude in degrees, elevation in metres with negative values below sea level); the
# crop of NOAA ETOPO 2022 at 2 arc-minutes in the same folder is used that way for the coarse-grid comparison run.
# CASE_DEPTH=idw reproduces the site-interpolated depth of version 2.2.0 and is kept only for comparison.
# The other covariates are interpolated from the sites by inverse distance weighting (power IDW_POWER, the
# IDW_K_STATIC nearest sites for the static map and the IDW_K_YEARLY nearest for the yearly fields, no search
# radius); habitat rank is ordinal and is taken from the nearest site.
# CASE_DOMAIN restricts the prediction domain: corridor (default, all cells), nearshore_land (cells no farther from
# land than the farthest site) or sampled_depth (cells no deeper than the deepest site).
# Latitude by year summaries (hovmoller.csv) are reported for all cells of a latitude band and for the cells of the
# band that lie inside the site-year area of applicability, with the share of the band outside it; temporal_support.csv
# counts cell-years outside by year, latitude zone (park latitudes or unmonitored gaps) and depth class.
# For the yearly reconstruction (Figure 7): temporal_cells.csv gives, per cell, the number of years inside the site-year
# area of applicability, its mean prediction and its linear trend; hovmoller_anomaly.csv the difference of each latitude
# band from its own 2003 to 2024 mean, over the cells inside in every year; park_reconstruction.csv the yearly mean over
# those cells at each park's latitudes. site_depth_swap.csv predicts at the site locations for the surveyed site-years with
# the depth measured at the site and with the gridded depth, everything else as for a corridor cell.
# =============================================================================
suppressPackageStartupMessages({library(ranger); library(mgcv); library(jsonlite); library(sp); library(marineSim)})
OUT <- Sys.getenv("CASE_OUT", "../results/case_study"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
DATA <- Sys.getenv("CASE_DATA", "../data/raw/Bayesiandataset_2025_final.csv")
COVARS <- c("depth", "kd490", "htyperank", "meansummermIST", "maxsummermIST", "CVsummermIST")
TVAR <- c("kd490", "meansummermIST", "maxsummermIST", "CVsummermIST")
RADII <- c(25, 75, 150); REGIONS <- c("JBMP", "MMP", "CSMC", "SIMP", "NCMP")
BLOCKS <- c("COORD", "EDF", "LAG", "TEMP"); FULL <- BLOCKS
NTREE <- 400; MINNODE <- 3; MTRYF <- 0.6; SEED <- 7
BATHY <- Sys.getenv("CASE_BATHY", "../data/bathymetry/ausbathytopo_2026_250m_swwa.tif"); DEPTH_SOURCE <- Sys.getenv("CASE_DEPTH", "bathymetry")
DOMAIN <- Sys.getenv("CASE_DOMAIN", "corridor")   # corridor | nearshore_land | sampled_depth
IDW_POWER <- 2; IDW_K_STATIC <- 4; IDW_K_YEARLY <- 6; IDW_VARS <- c("kd490", "meansummermIST", "maxsummermIST", "CVsummermIST")

# ----------------------------------------------------------------- data
load_case <- function() {
  raw <- read.csv(DATA)
  agg <- aggregate(cbind(dens = rawcounts, latitude, longitude, depth, kd490, htyperank,
                         meansummermIST, maxsummermIST, CVsummermIST) ~ Region_5 + Site + YearSeagrassSampling,
                   data = raw, FUN = mean, na.action = na.pass)
  names(agg)[1:3] <- c("region", "site", "year")
  for (c in COVARS) {
    m <- ave(agg[[c]], agg$region, FUN = function(v) mean(v, na.rm = TRUE))
    agg[[c]][is.na(agg[[c]])] <- m[is.na(agg[[c]])]
    agg[[c]][is.na(agg[[c]])] <- mean(agg[[c]], na.rm = TRUE)
  }
  agg <- agg[!is.na(agg$dens), ]; agg$site_uid <- paste0(agg$region, ":", agg$site)
  agg$year <- as.integer(agg$year); rownames(agg) <- NULL; agg
}
hav <- function(lon1, lat1, lon2, lat2) {
  R <- 6371; p1 <- lat1 * pi / 180; p2 <- lat2 * pi / 180
  a <- sin((lat2 - lat1) * pi / 360)^2 + cos(p1) * cos(p2) * sin((lon2 - lon1) * pi / 360)^2
  2 * R * asin(sqrt(pmin(1, a)))
}
# ----------------------------------------------------------------- feature blocks
lag_block <- function(tr, q) {
  f <- matrix(0, nrow(q), length(RADII))
  for (i in seq_len(nrow(q))) {
    d <- hav(q$longitude[i], q$latitude[i], tr$longitude, tr$latitude); same <- tr$year == q$year[i]
    for (j in seq_along(RADII)) {
      done <- FALSE
      for (mask in list(same, rep(TRUE, length(d)))) {
        sel <- mask & d <= RADII[j] & d > 1e-6
        if (sum(sel) >= 2) { w <- 1 / (d[sel] + 1); f[i, j] <- sum(w * tr$dens[sel]) / sum(w); done <- TRUE; break }
      }
      if (!done) { k <- min(5, sum(d > 1e-6)); f[i, j] <- mean(tr$dens[order(d)[1:k]]) }
    }
  }
  f
}
edf_block <- function(tr, q, anchors = NULL) {
  if (is.null(anchors)) { set.seed(0); anchors <- kmeans(cbind(tr$longitude, tr$latitude), centers = min(8, nrow(tr)), nstart = 5, iter.max = 300)$centers }
  D <- sapply(seq_len(nrow(anchors)), function(a) hav(q$longitude, q$latitude, anchors[a, 1], anchors[a, 2]))
  list(D = matrix(D, nrow = nrow(q)), anchors = anchors)
}
temp_block <- function(tr, q) {
  ry <- aggregate(dens ~ region + year, tr, mean); gm <- mean(tr$dens)
  key <- paste(ry$region, ry$year); rm <- tapply(tr$dens, tr$region, mean)
  v <- numeric(nrow(q))
  for (i in seq_len(nrow(q))) {
    k <- paste(q$region[i], q$year[i] - 1); j <- match(k, key)
    v[i] <- if (!is.na(j)) ry$dens[j] else if (!is.na(rm[q$region[i]])) rm[q$region[i]] else gm
  }
  matrix(v, ncol = 1)
}
build_blocks <- function(tr, q) {
  e <- edf_block(tr, tr); eq <- edf_block(tr, q, e$anchors)
  list(tr = list(COORD = cbind(tr$longitude, tr$latitude), EDF = e$D, LAG = lag_block(tr, tr), TEMP = temp_block(tr, tr)),
       q  = list(COORD = cbind(q$longitude, q$latitude), EDF = eq$D, LAG = lag_block(tr, q), TEMP = temp_block(tr, q)))
}
design <- function(tr, q, b, subset) {
  s <- sort(subset)
  X <- do.call(cbind, c(list(as.matrix(tr[COVARS])), b$tr[s])); Q <- do.call(cbind, c(list(as.matrix(q[COVARS])), b$q[s]))
  nm <- c(COVARS, unlist(lapply(s, function(k) paste0(k, seq_len(ncol(b$tr[[k]]))))))
  colnames(X) <- colnames(Q) <- nm; list(X = X, Q = Q)
}
rf_fit <- function(X, ylog, importance = "none", quantreg = FALSE, keep = FALSE) {
  ranger(x = X, y = ylog, num.trees = NTREE, min.node.size = MINNODE, mtry = max(1, floor(MTRYF * ncol(X))),
         seed = SEED, num.threads = 1, importance = importance, quantreg = quantreg, keep.inbag = keep)
}
metrics <- function(y, yhat) { ok <- is.finite(yhat); y <- y[ok]; yhat <- yhat[ok]
  c(R2 = 1 - sum((y - yhat)^2) / sum((y - mean(y))^2), Spearman = cor(y, yhat, method = "spearman"), RMSE = sqrt(mean((y - yhat)^2))) }
fit_glm <- function(tr, q) { d <- data.frame(y = log1p(tr$dens), scale(tr[COVARS])); m <- lm(y ~ ., d)
  qq <- data.frame(scale(q[COVARS], center = attr(scale(tr[COVARS]), "scaled:center"), scale = attr(scale(tr[COVARS]), "scaled:scale")))
  expm1(predict(m, qq)) }
fit_gam <- function(tr, q) {
  d <- data.frame(y = log1p(tr$dens), tr[COVARS], lon = tr$longitude, lat = tr$latitude)
  m <- suppressWarnings(gam(y ~ s(depth, k = 5) + s(kd490, k = 5) + htyperank + s(meansummermIST, k = 5) +
                              s(maxsummermIST, k = 5) + s(CVsummermIST, k = 5) + te(lon, lat, k = c(4, 4)), data = d, method = "REML"))
  p <- predict(m, data.frame(q[COVARS], lon = q$longitude, lat = q$latitude))
  expm1(pmin(pmax(p, min(d$y)), max(d$y)))          # clipped to the training range (Section 5.6)
}
leaf_raw_mean <- function(m, X, raw, Q) {          # raw-scale conditional mean from the leaves
  Ltr <- predict(m, X, type = "terminalNodes")$predictions; Lq <- predict(m, Q, type = "terminalNodes")$predictions
  out <- numeric(nrow(Q))
  for (b in seq_len(ncol(Ltr))) { lm_ <- tapply(raw, Ltr[, b], mean); out <- out + lm_[as.character(Lq[, b])] }
  as.numeric(out / ncol(Ltr))
}

# ----------------------------------------------------------------- D. validation regimes
cv_regimes <- function(agg) {
  ladder <- list(RF = character(0), SpatialRF = "COORD", stRF = FULL); rows <- list()
  run <- function(splits, label, per_region = FALSE) {
    store <- list(); obs <- c(); reg <- c(); preds <- setNames(vector("list", 5), c(names(ladder), "GLM", "GAM"))
    for (sp_ in splits) {
      tr <- agg[sp_$tr, ]; te <- agg[sp_$te, ]; b <- build_blocks(tr, te); ylog <- log1p(tr$dens)
      for (nm in names(ladder)) { D <- design(tr, te, b, ladder[[nm]]); preds[[nm]] <- c(preds[[nm]], expm1(predict(rf_fit(D$X, ylog), D$Q)$predictions)) }
      preds$GLM <- c(preds$GLM, fit_glm(tr, te)); preds$GAM <- c(preds$GAM, fit_gam(tr, te))
      obs <- c(obs, te$dens); reg <- c(reg, te$region)
    }
    for (nm in names(preds)) {
      m <- metrics(obs, preds[[nm]])
      within <- if (per_region) mean(sapply(REGIONS, function(r) cor(obs[reg == r], preds[[nm]][reg == r], method = "spearman"))) else NA
      rows[[length(rows) + 1]] <<- data.frame(regime = label, method = nm, R2 = m[["R2"]], Spearman_pooled = m[["Spearman"]], RMSE = m[["RMSE"]], Spearman_within_park = within)
      if (per_region) for (r in REGIONS) { mm <- metrics(obs[reg == r], preds[[nm]][reg == r])
        rows[[length(rows) + 1]] <<- data.frame(regime = paste0("LORO:", r), method = nm, R2 = mm[["R2"]], Spearman_pooled = mm[["Spearman"]], RMSE = mm[["RMSE"]], Spearman_within_park = NA) }
    }
  }
  set.seed(1); f <- sample(rep(1:10, length.out = nrow(agg)))
  run(lapply(1:10, function(k) list(tr = which(f != k), te = which(f == k))), "random 10-fold")
  sites <- unique(agg$site_uid); set.seed(1); sf <- setNames(sample(rep(1:10, length.out = length(sites))), sites); g <- sf[agg$site_uid]
  run(lapply(1:10, function(k) list(tr = which(g != k), te = which(g == k))), "site-grouped")
  run(lapply(REGIONS, function(r) list(tr = which(agg$region != r), te = which(agg$region == r))), "LORO", per_region = TRUE)
  do.call(rbind, rows)
}

# ----------------------------------------------------------------- importance and drop-column
importance_study <- function(agg) {
  b <- build_blocks(agg, agg); D <- design(agg, agg, b, FULL)
  m <- rf_fit(D$X, log1p(agg$dens), importance = "permutation")
  imp <- m$variable.importance; data.frame(feature = names(imp), importance = as.numeric(imp), share = as.numeric(imp) / sum(pmax(imp, 0)))
}
dropcol_study <- function(agg) {
  set.seed(1); f <- sample(rep(1:10, length.out = nrow(agg)))
  groups <- list(full = character(0), longitude = "COORD1", latitude = "COORD2", both_coords = c("COORD1", "COORD2"),
                 spatial_block = c("COORD", "EDF", "LAG"), depth = "depth", kd490 = "kd490", htyperank = "htyperank",
                 meansummermIST = "meansummermIST", maxsummermIST = "maxsummermIST", CVsummermIST = "CVsummermIST", temporal = "TEMP")
  res <- list()
  for (g in names(groups)) {
    preds <- c(); obs <- c()
    for (k in 1:10) { tr <- agg[f != k, ]; te <- agg[f == k, ]; b <- build_blocks(tr, te); D <- design(tr, te, b, FULL)
      drop <- groups[[g]]; keep <- !(colnames(D$X) %in% drop) & !grepl(paste0("^(", paste(drop, collapse = "|"), ")\\d*$"), colnames(D$X))
      if (!length(drop)) keep <- rep(TRUE, ncol(D$X))
      preds <- c(preds, expm1(predict(rf_fit(D$X[, keep, drop = FALSE], log1p(tr$dens)), D$Q[, keep, drop = FALSE])$predictions)); obs <- c(obs, te$dens) }
    res[[g]] <- metrics(obs, preds)[["Spearman"]]
  }
  data.frame(removed = names(res), Spearman = unlist(res), loss = res$full - unlist(res))
}

# ----------------------------------------------------------------- bathymetry
# Depth at given positions from the grid named by CASE_BATHY, in the convention of the site data (metres, negative
# below the surface). Grid cells that are land (NA, or above sea level) are set to zero before bilinear interpolation
# at the position, so that depth ramps to zero at the coast of the grid.
bathy_depth <- function(lon, lat) {
  if (!requireNamespace("terra", quietly = TRUE)) stop("package terra is needed to read the bathymetry grid")
  r <- terra::rast(BATHY); if (terra::nlyr(r) > 1) r <- r[[1]]
  r <- terra::ifel(is.na(r) | r > 0, 0, r)
  pmin(terra::extract(r, cbind(lon, lat), method = "bilinear")[, 1], 0)
}
# ----------------------------------------------------------------- corridor, static AOA, transect
corridor <- function(agg) {
  site <- aggregate(cbind(latitude, longitude, dens, depth, kd490, htyperank, meansummermIST, maxsummermIST, CVsummermIST) ~ region + site_uid, agg, mean)
  o <- order(site$latitude); sp_ <- lowess(site$latitude[o], site$longitude[o], f = 0.5)
  spine <- function(lat) approx(sp_$x, sp_$y, lat, rule = 2)$y
  lats <- seq(min(site$latitude) - 0.05, max(site$latitude) + 0.05, by = 0.022); cells <- list()
  for (la in lats) { c0 <- spine(la); for (lo in seq(c0 - 0.24, c0 + 0.24 + 1e-9, by = 0.022)) cells[[length(cells) + 1]] <- c(lo, la) }
  g <- as.data.frame(do.call(rbind, cells)); names(g) <- c("longitude", "latitude")
  coast <- fromJSON(Sys.getenv("CASE_COAST", "../data/coast_wa.json"), simplifyVector = FALSE)
  onland <- rep(FALSE, nrow(g)); LAND <- list()
  for (poly in coast) { P <- do.call(rbind, lapply(poly, unlist)); if (nrow(P) < 3) next
    if (max(P[, 1]) < min(g$longitude) - 0.5 || min(P[, 1]) > max(g$longitude) + 0.5 || max(P[, 2]) < min(g$latitude) - 0.5 || min(P[, 2]) > max(g$latitude) + 0.5) next
    LAND[[length(LAND) + 1]] <- P; onland <- onland | point.in.polygon(g$longitude, g$latitude, P[, 1], P[, 2]) > 0 }
  g <- g[!onland, ]
  nn <- sapply(seq_len(nrow(g)), function(i) which.min(hav(g$longitude[i], g$latitude[i], site$longitude, site$latitude)))
  g$region <- site$region[nn]; g$year <- max(agg$year)
  g$d_site_km <- sapply(seq_len(nrow(g)), function(i) min(hav(g$longitude[i], g$latitude[i], site$longitude, site$latitude)))
  idw <- function(col, k = IDW_K_STATIC) sapply(seq_len(nrow(g)), function(i) { d <- hav(g$longitude[i], g$latitude[i], site$longitude, site$latitude); j <- order(d)[1:k]; w <- 1 / (d[j]^IDW_POWER + 1e-6); sum(w * site[[col]][j]) / sum(w) })
  for (c in IDW_VARS) g[[c]] <- idw(c)
  g$htyperank <- site$htyperank[nn]                       # ordinal: nearest site, not a weighted mean
  g$depth_idw <- idw("depth")                             # kept for comparison only (the version 2.2.0 surface)
  if (DEPTH_SOURCE == "idw") { g$depth <- g$depth_idw; site$depth_grid <- NA_real_
  } else {
    if (!nzchar(BATHY) || !file.exists(BATHY)) stop("Set CASE_BATHY to a bathymetry raster (see the header of this script), or CASE_DEPTH=idw to reproduce version 2.2.0.")
    g$depth <- bathy_depth(g$longitude, g$latitude); site$depth_grid <- bathy_depth(site$longitude, site$latitude)
    if (anyNA(g$depth)) stop(sprintf("%d corridor cells fall outside the bathymetry raster", sum(is.na(g$depth))))
  }
  g <- g[c("longitude", "latitude", "region", "year", COVARS, "depth_idw", "d_site_km")]
  # prediction domain: the whole corridor (default), or only the cells within the cross-shore range or the depth range of the sites
  if (DOMAIN != "corridor") { PL <- do.call(rbind, LAND); dl <- function(lon, lat) sapply(seq_along(lon), function(i) min(hav(lon[i], lat[i], PL[, 1], PL[, 2])))
    keep <- switch(DOMAIN, nearshore_land = dl(g$longitude, g$latitude) <= max(dl(site$longitude, site$latitude)), sampled_depth = g$depth >= min(site$depth), stop("unknown CASE_DOMAIN"))
    cat(sprintf("domain %s: %d of %d corridor cells kept\n", DOMAIN, sum(keep), length(keep))); g <- g[keep, ] }
  # stRF on all data; leaf raw mean; 80% band via quantile forest
  b <- build_blocks(agg, g); D <- design(agg, g, b, FULL); ylog <- log1p(agg$dens)
  m <- rf_fit(D$X, ylog, importance = "impurity", quantreg = TRUE)
  g$pred <- leaf_raw_mean(m, D$X, agg$dens, D$Q)
  qq <- predict(m, D$Q, type = "quantiles", quantiles = c(0.1, 0.9))$predictions; g$lo <- expm1(qq[, 1]); g$hi <- expm1(qq[, 2])
  # static AOA on site means (Equation 11 of the article): permutation importance weights, index scaled by the
  # mean nearest-neighbour distance among the sites, threshold at the 95th percentile of the site indices
  aoa_vars <- c(COVARS, "longitude", "latitude"); ref <- as.matrix(site[aoa_vars])
  imp_m <- rf_fit(ref, log1p(site$dens), importance = "permutation")
  a <- area_of_applicability(ref, as.matrix(g[aoa_vars]), importance = imp_m$variable.importance[aoa_vars])
  g$DI <- a$DI; g$inside <- a$inside
  list(grid = g, site = site, DI_thresh = a$threshold, model = m, X = D$X, band = qq, aoa_importance = imp_m$variable.importance[aoa_vars])
}

# ----------------------------------------------------------------- temporal reconstruction + temporal AOA
# Latitude zone of a position: "park latitudes" inside the latitude span of the sites of some park (padded by 0.05 degrees),
# "unmonitored gaps" otherwise.
lat_zone <- function(lat, site) { sp_ <- do.call(rbind, lapply(split(site, site$region), function(s) data.frame(lo = min(s$latitude) - 0.05, hi = max(s$latitude) + 0.05)))
  ifelse(sapply(lat, function(l) any(l >= sp_$lo & l <= sp_$hi)), "park latitudes", "unmonitored gaps") }
temporal_field <- function(agg, cor_) {
  g <- cor_$grid; site <- cor_$site; years <- min(agg$year):max(agg$year)
  # E1: site-grouped 5-fold OOF regional trajectories
  sites <- unique(agg$site_uid); set.seed(5); sf <- setNames(sample(rep(1:5, length.out = length(sites))), sites); f <- sf[agg$site_uid]
  oof <- numeric(nrow(agg))
  for (k in 1:5) { tr <- agg[f != k, ]; te <- agg[f == k, ]; b <- build_blocks(tr, te); D <- design(tr, te, b, FULL)
    m <- rf_fit(D$X, log1p(tr$dens)); oof[f == k] <- leaf_raw_mean(m, D$X, tr$dens, D$Q) }
  traj <- aggregate(cbind(obs = dens, pred = oof) ~ region + year, data.frame(agg, oof = oof), mean)
  oof_stats <- c(Spearman = cor(agg$dens, oof, method = "spearman"), bias = mean(oof - agg$dens))
  # E4: per-year corridor prediction; temporal AOA referenced to site-years, between-site calibration
  b <- build_blocks(agg, agg); D <- design(agg, agg, b, FULL); m <- rf_fit(D$X, log1p(agg$dens))
  aoa_vars <- c(COVARS, "longitude", "latitude"); ref <- as.matrix(agg[aoa_vars]); mu <- colMeans(ref); sd_ <- apply(ref, 2, sd) + 1e-12
  imp_m <- rf_fit(ref, log1p(agg$dens), importance = "permutation"); w <- sqrt(pmax(imp_m$variable.importance[aoa_vars], 0))
  Z <- sweep(sweep(ref, 2, mu), 2, sd_, "/") * rep(w, each = nrow(ref))
  Dm <- as.matrix(dist(Z)); same <- outer(agg$site_uid, agg$site_uid, "=="); Dm[same] <- Inf
  nn <- apply(Dm, 1, min); dbar <- mean(nn); thr <- quantile(nn / dbar, 0.95)
  per <- split(agg, agg$site_uid); fields <- list(); dis <- list(); anchors <- edf_block(agg, agg)$anchors
  # prediction for query rows q0 (longitude, latitude, region, depth, htyperank) in year Y: yearly covariates from the
  # IDW_K_YEARLY nearest sites (the surveyed value of the year, or of the nearest surveyed year), then the stRF blocks
  pred_year <- function(q0, Y) { q <- q0; q$year <- Y
    for (c in TVAR) { sv <- sapply(site$site_uid, function(s) { sy <- per[[s]]; j <- if (Y %in% sy$year) which(sy$year == Y)[1] else which.min(abs(sy$year - Y)); sy[[c]][j] })
      q[[c]] <- sapply(seq_len(nrow(q)), function(i) { d <- hav(q$longitude[i], q$latitude[i], site$longitude, site$latitude); j <- order(d)[1:IDW_K_YEARLY]; wt <- 1 / (d[j]^IDW_POWER + 1e-6); sum(wt * sv[j]) / sum(wt) }) }
    bq <- list(tr = b$tr, q = list(COORD = cbind(q$longitude, q$latitude), EDF = edf_block(agg, q, anchors)$D, LAG = lag_block(agg, q), TEMP = temp_block(agg, q)))
    Zq <- sweep(sweep(as.matrix(q[aoa_vars]), 2, mu), 2, sd_, "/") * rep(w, each = nrow(q))
    list(pred = leaf_raw_mean(m, D$X, agg$dens, design(agg, q, bq, FULL)$Q), di = sapply(seq_len(nrow(q)), function(i) min(sqrt(colSums((t(Z) - Zq[i, ])^2)))) / dbar) }
  qg <- g[c("longitude", "latitude", "region", "depth", "htyperank")]
  for (Y in years) { py <- pred_year(qg, Y); fields[[as.character(Y)]] <- py$pred; dis[[as.character(Y)]] <- py$di }
  # cells inside the site-year area of applicability in every year form a fixed set: summaries over it are not affected by
  # cells entering and leaving the supported set
  Fm <- do.call(cbind, fields); Im <- do.call(cbind, dis) <= thr; n_in <- rowSums(Im); fix <- n_in == length(years)
  cellsum <- data.frame(longitude = g$longitude, latitude = g$latitude, years_inside = n_in, pred_mean = rowMeans(Fm), trend_per_decade = 10 * apply(Fm, 1, function(v) coef(lm(v ~ years))[2]))
  # the depth swap at the site locations, surveyed site-years only (not available when depth is interpolated from the sites)
  qs <- site[c("longitude", "latitude", "region", "depth", "htyperank")]; qsg <- qs; qsg$depth <- site$depth_grid
  swap <- if (all(is.na(site$depth_grid))) NULL else do.call(rbind, lapply(years, function(Y) { sv <- site$site_uid %in% agg$site_uid[agg$year == Y]; if (!any(sv)) return(NULL)
    data.frame(site_uid = site$site_uid[sv], region = site$region[sv], year = Y, pred_measured_depth = pred_year(qs[sv, ], Y)$pred, pred_gridded_depth = pred_year(qsg[sv, ], Y)$pred) }))
  if (!is.null(swap)) swap <- merge(swap, data.frame(site_uid = agg$site_uid, year = agg$year, obs = agg$dens))
  nb <- 70; edges <- seq(min(g$latitude), max(g$latitude), length.out = nb + 1); bidx <- pmin(pmax(findInterval(g$latitude, edges), 1), nb)
  M <- Mdi <- Min <- Mout <- Mn <- matrix(NA, nb, length(years)); dep <- -g$depth
  # per band and year: mean over all cells of the band, mean over the cells inside the site-year area of applicability
  # (NA when none is), and the share of the band outside it
  for (yi in seq_along(years)) for (bb in 1:nb) { s <- bidx == bb; if (any(s)) { M[bb, yi] <- mean(fields[[yi]][s]); Mdi[bb, yi] <- mean(dis[[yi]][s])
    inn <- s & dis[[yi]] <= thr; Mn[bb, yi] <- sum(s); Mout[bb, yi] <- 100 * mean(dis[[yi]][s] > thr); if (any(inn)) Min[bb, yi] <- mean(fields[[yi]][inn]) } }
  # cell-years outside the area of applicability by year, latitude zone and depth class
  zn <- lat_zone(g$latitude, site); dcl <- ifelse(g$depth >= min(site$depth), "within sampled depths", "deeper than the deepest site")
  support <- do.call(rbind, lapply(seq_along(years), function(yi) { o <- dis[[yi]] > thr; a <- aggregate(cbind(cells = 1, outside = o) ~ zone + depth_class, data.frame(zone = zn, depth_class = dcl), sum); cbind(year = years[yi], a) }))
  depth_prof <- data.frame(band = 1:nb, lat = (edges[-1] + edges[-(nb + 1)]) / 2, dep_mean = tapply(dep, factor(bidx, 1:nb), mean), dep_lo = tapply(dep, factor(bidx, 1:nb), min), dep_hi = tapply(dep, factor(bidx, 1:nb), max))
  Fa <- Fm - rowMeans(Fm); lat_c <- (edges[-1] + edges[-(nb + 1)]) / 2
  anom <- do.call(rbind, lapply(seq_len(nb), function(bb) { s <- bidx == bb & fix; if (!any(s)) return(NULL); data.frame(band = bb, lat = lat_c[bb], year = years, anomaly = colMeans(Fa[s, , drop = FALSE]), cells = sum(s)) }))
  sp_ <- do.call(rbind, lapply(split(site, site$region), function(s) data.frame(region = s$region[1], lo = min(s$latitude) - 0.05, hi = max(s$latitude) + 0.05)))
  park <- do.call(rbind, lapply(seq_len(nrow(sp_)), function(i) { s <- fix & g$latitude >= sp_$lo[i] & g$latitude <= sp_$hi[i]; if (!any(s)) return(NULL); data.frame(region = sp_$region[i], year = years, pred = colMeans(Fm[s, , drop = FALSE]), cells = sum(s)) }))
  list(traj = traj, oof_stats = oof_stats, M = M, Mdi = Mdi, Min = Min, Mout = Mout, Mn = Mn, support = support, years = years, lat_centres = depth_prof$lat, DI_thresh = as.numeric(thr), depth_prof = depth_prof,
       outside_frac = mean(unlist(dis) > thr), fields = fields, dis = dis, cellsum = cellsum, anom = anom, park = park, swap = swap)
}

# ----------------------------------------------------------------- rolling origin
rolling_origin <- function(agg, horizons = c(1, 2, 3, 5)) {
  yrs <- sort(unique(agg$year)); origins <- yrs[sapply(yrs, function(y) sum(agg$year <= y) >= 200) & yrs <= yrs[length(yrs) - 1]]; rows <- list()
  for (o in origins) { tr <- agg[agg$year <= o, ]; clim <- tapply(tr$dens, tr$site_uid, mean); last <- tapply(tr$dens[order(tr$year)], tr$site_uid[order(tr$year)], function(v) v[length(v)])
    for (h in horizons) { te <- agg[agg$year == o + h, ]; te <- te[te$site_uid %in% names(clim), ]; if (nrow(te) < 15) next
      b <- build_blocks(tr, te); D <- design(tr, te, b, FULL); p_strf <- expm1(predict(rf_fit(D$X, log1p(tr$dens)), D$Q)$predictions)
      base <- clim[te$site_uid]; y <- te$dens
      for (nm in c("stRF", "climatology", "persistence")) { p <- switch(nm, stRF = p_strf, climatology = clim[te$site_uid], persistence = last[te$site_uid]); ok <- is.finite(p)
        rows[[length(rows) + 1]] <- data.frame(origin = o, horizon = h, method = nm, n = sum(ok), rho_level = cor(y[ok], p[ok], method = "spearman"),
          rho_anomaly = if (nm == "stRF") cor(y[ok] - base[ok], p[ok] - base[ok], method = "spearman") else NA, rmse = sqrt(mean((y[ok] - p[ok])^2))) } } }
  do.call(rbind, rows)
}

# ----------------------------------------------------------------- intervals + AOA coverage
interval_study <- function(agg, alpha = 0.8) {
  rows <- list(); set.seed(2); f5 <- sample(rep(1:5, length.out = nrow(agg)))
  splits <- c(lapply(1:5, function(k) list(lab = "interpolation (random 5-fold)", tr = which(f5 != k), te = which(f5 == k))),
              lapply(REGIONS, function(r) list(lab = "extrapolation (LORO)", tr = which(agg$region != r), te = which(agg$region == r))))
  for (s in splits) { tr <- agg[s$tr, ]; te <- agg[s$te, ]; if (nrow(te) < 10) next
    b <- build_blocks(tr, te); D <- design(tr, te, b, FULL); ylog <- log1p(tr$dens)
    m <- rf_fit(D$X, ylog, importance = "impurity", quantreg = TRUE)
    pt <- predict(m, D$Q, predict.all = TRUE)$predictions          # per-tree
    lo_e <- expm1(apply(pt, 1, quantile, 0.1)); hi_e <- expm1(apply(pt, 1, quantile, 0.9))
    qq <- predict(m, D$Q, type = "quantiles", quantiles = c(0.1, 0.9))$predictions; lo_q <- expm1(qq[, 1]); hi_q <- expm1(qq[, 2])
    set.seed(3); idx <- sample(nrow(tr)); ncal <- max(30, nrow(tr) %/% 4); cal <- tr[idx[1:ncal], ]; fit <- tr[idx[-(1:ncal)], ]
    bc <- build_blocks(fit, cal); Dc <- design(fit, cal, bc, FULL); m2 <- rf_fit(Dc$X, log1p(fit$dens))
    qres <- quantile(abs(log1p(cal$dens) - predict(m2, Dc$Q)$predictions), alpha)
    bt <- build_blocks(fit, te); Dt <- design(fit, te, bt, FULL); ctr <- predict(m2, Dt$Q)$predictions; lo_c <- expm1(ctr - qres); hi_c <- expm1(ctr + qres)
    # AOA on the training design (site-years) with impurity weights
    mu <- colMeans(D$X); sd_ <- apply(D$X, 2, sd) + 1e-12; w <- sqrt(pmax(m$variable.importance, 0))
    Z <- sweep(sweep(D$X, 2, mu), 2, sd_, "/") * rep(w, each = nrow(D$X)); Zq <- sweep(sweep(D$Q, 2, mu), 2, sd_, "/") * rep(w, each = nrow(D$Q))
    Dm <- as.matrix(dist(Z)); dbar <- mean(Dm[upper.tri(Dm)]); diag(Dm) <- Inf; thr <- quantile(apply(Dm, 1, min) / dbar, 0.95)
    di <- sapply(seq_len(nrow(Zq)), function(i) min(sqrt(colSums((t(Z) - Zq[i, ])^2)))) / dbar; inside <- di <= thr; y <- te$dens
    for (nm in c("ensemble spread", "QRF", "split conformal")) { lo <- switch(nm, `ensemble spread` = lo_e, QRF = lo_q, `split conformal` = lo_c); hi <- switch(nm, `ensemble spread` = hi_e, QRF = hi_q, `split conformal` = hi_c)
      cv <- y >= lo & y <= hi
      rows[[length(rows) + 1]] <- data.frame(regime = s$lab, interval = nm, coverage = mean(cv), coverage_inside = if (any(inside)) mean(cv[inside]) else NA,
        coverage_outside = if (any(!inside)) mean(cv[!inside]) else NA, width = mean(hi - lo), width_inside = if (any(inside)) mean((hi - lo)[inside]) else NA,
        width_outside = if (any(!inside)) mean((hi - lo)[!inside]) else NA, pct_outside = mean(!inside)) } }
  do.call(rbind, rows)
}

# ----------------------------------------------------------------- leakage check
leakage_check <- function(agg) {
  tr <- agg[agg$region != "CSMC", ]; te <- agg[agg$region == "CSMC", ]; b1 <- build_blocks(tr, te)
  te2 <- te; set.seed(0); te2$dens <- sample(te2$dens) * 3 + 11; b2 <- build_blocks(tr, te2)
  same <- all(sapply(BLOCKS, function(k) isTRUE(all.equal(b1$q[[k]], b2$q[[k]]))))
  j <- which.min(hav(te$longitude[1], te$latitude[1], tr$longitude, tr$latitude))   # a training row that IS a neighbour of the first query
  tr2 <- tr; tr2$dens[j] <- tr2$dens[j] + 50; b3 <- build_blocks(tr2, te)
  list(no_leakage = same, non_vacuous = !isTRUE(all.equal(b1$q$LAG, b3$q$LAG)))
}

# ================================================================= main
if (sys.nframe() == 0) {
  t0 <- Sys.time(); agg <- load_case()
  cat(sprintf("data: %d site-years, %d sites, %d coordinate pairs, %d-%d\n", nrow(agg), length(unique(agg$site_uid)), nrow(unique(agg[c("latitude", "longitude")])), min(agg$year), max(agg$year)))
  write.csv(agg, file.path(OUT, "agg.csv"), row.names = FALSE)
  cv <- cv_regimes(agg); write.csv(cv, file.path(OUT, "cv_regimes.csv"), row.names = FALSE); cat("cv regimes done\n"); print(cv[cv$regime %in% c("random 10-fold", "site-grouped", "LORO"), ], digits = 3)
  imp <- importance_study(agg); write.csv(imp, file.path(OUT, "importance.csv"), row.names = FALSE); cat("importance done\n")
  dc <- dropcol_study(agg); write.csv(dc, file.path(OUT, "dropcol.csv"), row.names = FALSE); cat("drop-column done\n"); print(dc, digits = 3)
  cor_ <- corridor(agg); write.csv(cor_$grid, file.path(OUT, "corridor.csv"), row.names = FALSE); write.csv(cor_$site, file.path(OUT, "sites.csv"), row.names = FALSE)
  cat(sprintf("corridor: %d cells, %.1f%% inside AOA, DI thresh %.2f\n", nrow(cor_$grid), 100 * mean(cor_$grid$inside), cor_$DI_thresh))
  dg <- cor_$grid; ds <- cor_$site; out <- !dg$inside
  depth_agree <- if (DEPTH_SOURCE == "idw") NULL else list(spearman = cor(ds$depth, ds$depth_grid, method = "spearman"), bias_m = mean(ds$depth_grid - ds$depth), rmse_m = sqrt(mean((ds$depth_grid - ds$depth)^2)))
  corridor_summary <- list(depth_source = DEPTH_SOURCE, domain = DOMAIN, cells = nrow(dg), depth_min_m = min(dg$depth), depth_median_m = median(dg$depth),
    pct_deeper_than_deepest_site = 100 * mean(dg$depth < min(ds$depth)), pct_outside_aoa = 100 * mean(out),
    pct_outside_aoa_within_site_depths = 100 * mean(out[dg$depth >= min(ds$depth)]), pct_outside_aoa_beyond_site_depths = if (any(dg$depth < min(ds$depth))) 100 * mean(out[dg$depth < min(ds$depth)]) else NA,
    pct_outside_aoa_within_30km = 100 * mean(out[dg$d_site_km <= 30]), pct_outside_aoa_beyond_30km = 100 * mean(out[dg$d_site_km > 30]),
    pred_min = min(dg$pred), pred_max = max(dg$pred), pred_min_inside = min(dg$pred[!out]), pred_max_inside = max(dg$pred[!out]),
    band_width_inside = mean((dg$hi - dg$lo)[!out]), band_width_outside = if (any(out)) mean((dg$hi - dg$lo)[out]) else NA,
    aoa_importance = as.list(cor_$aoa_importance), idw = list(power = IDW_POWER, k_static = IDW_K_STATIC, k_yearly = IDW_K_YEARLY, variables = IDW_VARS))
  print(str(corridor_summary[1:13], give.attr = FALSE)); if (!is.null(depth_agree)) cat(sprintf("gridded vs in-situ depth at %d sites: Spearman %.2f, bias %.2f m, RMSE %.2f m\n", nrow(ds), depth_agree$spearman, depth_agree$bias_m, depth_agree$rmse_m))
  tf <- temporal_field(agg, cor_); write.csv(tf$traj, file.path(OUT, "traj.csv"), row.names = FALSE)
  write.csv(data.frame(band = rep(1:70, length(tf$years)), lat = rep(tf$lat_centres, length(tf$years)), year = rep(tf$years, each = 70), pred = as.vector(tf$M), DI = as.vector(tf$Mdi),
                       cells = as.vector(tf$Mn), pct_outside = as.vector(tf$Mout), pred_inside = as.vector(tf$Min)), file.path(OUT, "hovmoller.csv"), row.names = FALSE)
  write.csv(tf$support, file.path(OUT, "temporal_support.csv"), row.names = FALSE)
  write.csv(tf$cellsum, file.path(OUT, "temporal_cells.csv"), row.names = FALSE); write.csv(tf$anom, file.path(OUT, "hovmoller_anomaly.csv"), row.names = FALSE)
  write.csv(tf$park, file.path(OUT, "park_reconstruction.csv"), row.names = FALSE); if (!is.null(tf$swap)) write.csv(tf$swap, file.path(OUT, "site_depth_swap.csv"), row.names = FALSE)
  write.csv(tf$depth_prof, file.path(OUT, "depth_profile.csv"), row.names = FALSE)
  cat(sprintf("temporal: OOF Spearman %.3f bias %.2f | temporal AOA thresh %.2f, %.1f%% outside\n", tf$oof_stats[1], tf$oof_stats[2], tf$DI_thresh, 100 * tf$outside_frac))
  ro <- rolling_origin(agg); write.csv(ro, file.path(OUT, "rolling_origin.csv"), row.names = FALSE); cat("rolling origin done\n")
  iv <- interval_study(agg); write.csv(iv, file.path(OUT, "intervals.csv"), row.names = FALSE); cat("intervals done\n")
  lk <- leakage_check(agg)
  meta <- list(n_siteyears = nrow(agg), n_sites = length(unique(agg$site_uid)), n_coords = nrow(unique(agg[c("latitude", "longitude")])),
               corridor_cells = nrow(cor_$grid), static_inside_pct = 100 * mean(cor_$grid$inside), static_DI_thresh = cor_$DI_thresh,
               temporal_DI_thresh = tf$DI_thresh, temporal_outside_pct = 100 * tf$outside_frac, oof_spearman = tf$oof_stats[[1]], oof_bias = tf$oof_stats[[2]],
               corridor = corridor_summary, depth_agreement = depth_agree,
               leakage = lk, runtime_min = as.numeric(difftime(Sys.time(), t0, units = "mins")))
  write(toJSON(meta, auto_unbox = TRUE, pretty = TRUE, digits = 12), file.path(OUT, "meta.json"))
  cat("CASE STUDY COMPLETE\n")
}
