# =============================================================================
# 08d_aoa_sensitivity.R — how robust is the flagged share of the corridor to analysis choices and to depth error?
# =============================================================================
# Recomputes the static area of applicability of a corridor run (sites.csv and corridor.csv written by 08_case_study.R)
# under alternative choices, holding the corridor covariates fixed:
#   weights   : permutation importance (as run), impurity importance, equal weights, permutation with depth removed
#   threshold : 95th percentile of the site indices (as run), outlier-removed maximum (third quartile + 1.5 IQR,
#               capped at the maximum), maximum
# and, for the choices as run, after shifting the gridded depth of every cell towards the surface by 1 and 2 times the
# root mean squared difference between gridded and in-situ depth at the sites (a bracket for bathymetry error).
# The index follows area_of_applicability() of the package (weights sqrt of importance on standardised predictors,
# nearest training point, scaled by the mean nearest-neighbour distance among the sites).
# Usage: Rscript 08d_aoa_sensitivity.R   (about 10 s; SENS_RUN and SENS_OUT override the run read and the output directory)
# =============================================================================
suppressPackageStartupMessages({library(ranger); library(marineSim); library(jsonlite)})
RUN <- Sys.getenv("SENS_RUN", "../results/case_study"); OUT <- Sys.getenv("SENS_OUT", file.path(RUN, "sensitivity")); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
NTREE <- 400; MINNODE <- 3; MTRYF <- 0.6; SEED <- 7                      # as in 08_case_study.R
COVARS <- c("depth", "kd490", "htyperank", "meansummermIST", "maxsummermIST", "CVsummermIST"); V <- c(COVARS, "longitude", "latitude")
s <- read.csv(file.path(RUN, "sites.csv")); g <- read.csv(file.path(RUN, "corridor.csv")); ref <- as.matrix(s[V]); y <- log1p(s$dens)
fit <- function(imp) ranger(x = ref, y = y, num.trees = NTREE, min.node.size = MINNODE, mtry = max(1, floor(MTRYF * ncol(ref))), seed = SEED, num.threads = 1, importance = imp)$variable.importance[V]
# permutation weights exactly as used by the run (meta.json); the refit from sites.csv is printed beside them as a check
asrun <- unlist(fromJSON(file.path(RUN, "meta.json"))$corridor$aoa_importance)[V]; refit <- fit("permutation")
cat(sprintf("largest difference between the recorded and the refitted permutation importance: %.5f\n", max(abs(asrun - refit))))
W <- list(permutation = asrun, impurity = fit("impurity"), equal = setNames(rep(1, length(V)), V))
W$`permutation, depth removed` <- replace(W$permutation, "depth", 0)
di <- function(w, q) { w <- sqrt(pmax(w, 0)); if (all(w == 0)) w[] <- 1; mu <- colMeans(ref); sdv <- apply(ref, 2, sd); sdv[sdv == 0] <- 1
  Z <- sweep(sweep(ref, 2, mu), 2, sdv, "/") * rep(w, each = nrow(ref)); Zq <- sweep(sweep(q, 2, mu), 2, sdv, "/") * rep(w, each = nrow(q))
  D <- as.matrix(dist(Z)); diag(D) <- Inf; nn <- apply(D, 1, min); dbar <- mean(nn)
  list(tr = nn / dbar, q = apply(Zq, 1, function(z) min(sqrt(colSums((t(Z) - z)^2)))) / dbar) }
thr <- function(tr) c(`95th percentile` = unname(quantile(tr, 0.95)), `outlier-removed maximum` = min(max(tr), unname(quantile(tr, 0.75) + 1.5 * IQR(tr))), maximum = max(tr))
q0 <- as.matrix(g[V]); deep <- max(abs(s$depth)); within <- abs(g$depth) <= deep
rows <- list()
for (wn in names(W)) { d <- di(W[[wn]], q0); t <- thr(d$tr)
  for (tn in names(t)) rows[[length(rows) + 1]] <- data.frame(weights = wn, threshold = tn, depth_shift_m = 0, pct_outside = round(100 * mean(d$q > t[tn]), 1),
    pct_outside_within_sampled_depths = round(100 * mean(d$q[within] > t[tn]), 1), pct_outside_beyond_sampled_depths = round(100 * mean(d$q[!within] > t[tn]), 1)) }
chk <- area_of_applicability(ref, q0, importance = W$permutation)          # must reproduce the run
cat(sprintf("flagged share: %.1f%% in the run, %.1f%% recomputed here\n", 100 * mean(!as.logical(g$inside)), 100 * mean(!chk$inside)))
stopifnot(abs(100 * mean(!chk$inside) - rows[[1]]$pct_outside) < 0.06, abs(100 * mean(!chk$inside) - 100 * mean(!as.logical(g$inside))) < 0.5)
rmse <- if (all(is.na(s$depth_grid))) NA else sqrt(mean((s$depth_grid - s$depth)^2))
if (!is.na(rmse)) for (k in 1:2) { q <- q0; q[, "depth"] <- pmin(q[, "depth"] + k * rmse, 0); d <- di(W$permutation, q); t <- thr(d$tr)[1]; w2 <- abs(q[, "depth"]) <= deep
  rows[[length(rows) + 1]] <- data.frame(weights = "permutation", threshold = "95th percentile", depth_shift_m = round(k * rmse, 1), pct_outside = round(100 * mean(d$q > t), 1),
    pct_outside_within_sampled_depths = round(100 * mean(d$q[w2] > t), 1), pct_outside_beyond_sampled_depths = if (any(!w2)) round(100 * mean(d$q[!w2] > t), 1) else NA)
  cat(sprintf("depth shifted %.1f m towards the surface: %.1f%% of cells remain deeper than the deepest site\n", k * rmse, 100 * mean(!w2))) }
tab <- do.call(rbind, rows); print(tab, row.names = FALSE)
cat("importance shares:\n"); print(round(sapply(W[1:2], function(w) pmax(w, 0) / sum(pmax(w, 0))), 3))
write.csv(tab, file.path(OUT, "sensitivity_aoa_choices.csv"), row.names = FALSE)
