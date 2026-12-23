# =============================================================================
# 04_core_benchmark_table.R — the five method core benchmark (Figure 1, Tables 2 and 3)
# =============================================================================
# Extracts GLM, standard RF (v_BASE), spatial RF (v_COORD) and stRF
# (v_COORD+EDF+LAG+TEMP) from Stage A of the ablation and merges the GAM scores.
# Writes results/core_five_methods.csv and results/core_performance_by_n.csv (Table 3):
# the smallest n at which median test AUC reaches 0.75, and the percentage of the
# 45 design x size x span scenarios in which each method had the highest mean AUC.
# Usage: Rscript 04_core_benchmark_table.R
# =============================================================================
OUT_DIR <- Sys.getenv("ABL_OUT_DIR", "../results")
d <- read.csv(file.path(OUT_DIR, "ablation_expanded.csv"), check.names = FALSE, stringsAsFactors = FALSE)
A <- d[d$stage == "A_designs", ]
g <- read.csv(file.path(OUT_DIR, "si", "gam_core.csv"), stringsAsFactors = FALSE)
core <- data.frame(world_cfg = A$world_cfg, realisation = A$realisation, design = A$design, n = A$n, n_time = A$n_time,
                   GLM = A$GLM, RF = A[["v_BASE"]], SRF = A[["v_COORD"]], STRF = A[["v_COORD+EDF+LAG+TEMP"]])
core <- merge(core, g, by = c("world_cfg", "realisation", "design", "n", "n_time"))
core <- core[order(core$world_cfg, core$realisation, core$design, core$n, core$n_time), ]
M <- c("GLM", "GAM", "RF", "SRF", "STRF")
write.csv(core, file.path(OUT_DIR, "core_five_methods.csv"), row.names = FALSE)
cat("merged datasets:", nrow(core), "\n")
cat("mean AUC:\n"); print(round(colMeans(core[M]), 3))
med <- aggregate(core[M], by = list(n = core$n), FUN = median)
sc <- aggregate(core[M], by = list(design = core$design, n = core$n, n_time = core$n_time), FUN = mean)
best <- table(factor(M[apply(sc[M], 1, which.max)], levels = M))
cat("\nScenario summary\n")
for (m in M) {
  reach <- med$n[med[[m]] >= 0.75]
  cat(sprintf("  %-5s n for AUC >= 0.75: %-12s best in %.1f%% of %d scenarios\n", m,
              if (length(reach)) as.character(min(reach)) else "Not reached", 100 * best[[m]] / nrow(sc), nrow(sc)))
}

# ---- performance summary by sample size (main text Table 3) ------------------
# Mean test AUC of each method at each per timestep sample size, pooled over the
# three designs and spans of one, three and five timesteps, with the overall mean,
# the smallest n at which median AUC reaches 0.75 and the share of scenarios won.
by_n <- aggregate(core[M], by = list(n = core$n), FUN = mean)
perf <- data.frame(method = M, t(as.matrix(by_n[M])), check.names = FALSE)
names(perf)[-1] <- paste0("n", by_n$n)
perf$overall <- colMeans(core[M])
perf$n_auc_075 <- sapply(M, function(m) { r <- med$n[med[[m]] >= 0.75]; if (length(r)) as.character(min(r)) else "Not reached" })
perf$best_pct <- as.numeric(100 * best[M] / nrow(sc))
perf$strf_ahead_pct <- sapply(M, function(m) if (m == "STRF") NA else 100 * mean(core$STRF > core[[m]]))
write.csv(perf, file.path(OUT_DIR, "core_performance_by_n.csv"), row.names = FALSE)
cat("\nPerformance by sample size (Table 3)\n"); print(cbind(perf[1], round(perf[2:7], 3), perf[8], round(perf[9:10], 1)), row.names = FALSE)
