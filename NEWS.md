# marineSim 2.3.0 (2026-12-23)

No simulation result changes. This release responds to a collaborator review of
the case study maps and of the description of the simulated fields. Depth over
the case study corridor is now read from a bathymetry grid, the corridor
results are reported with comparison runs and sensitivity tables, and the
simulated fields are documented with their semivariograms. The validation,
importance, rolling-origin and interval results of the case study do not depend
on the corridor and are identical to those of 2.2.0.

Case study corridor:

* **Corridor depth from AusBathyTopo 250 m (2026).** `analysis/08_case_study.R`
  reads depth at the corridor cells from a crop of the AusBathyTopo 250m
  (Australia) 2026 grid (Geoscience Australia) instead of interpolating it from
  the sites. The crop is archived in `data/bathymetry/` with its type
  identifier grid and its provenance; land cells of the grid are treated as
  zero depth, and `CASE_BATHY` points at any other grid readable by terra. At
  the 61 sites the gridded depth agrees with measured depth with a Spearman
  correlation of 0.58 and an RMSE of 3.1 m. With this depth, 82% of the
  corridor and 88% of corridor cell-years lie outside the area of applicability
  (7% and 30% in 2.2.0, where interpolation from the sites could not return
  water deeper than the deepest site).
* Habitat rank at a corridor cell is taken from the nearest site, and the
  inverse distance weighting of the remaining covariates is declared as
  constants (power 2, 4 nearest sites for the static map, 6 for the yearly
  fields, no search radius). The static and site-year areas of applicability
  use permutation importance and, for the static map, `area_of_applicability()`
  of the package (index scaled by the mean nearest-neighbour distance).
  `meta.json` gains a corridor summary and the agreement of gridded and in-situ
  depth at the sites. The archived `corridor.csv`, `hovmoller.csv`,
  `depth_profile.csv`, `sites.csv` and `meta.json` are regenerated, as are
  Figures 6, 7 and S8.
* Yearly reconstruction. `hovmoller.csv` now also holds, for each latitude band
  and year, the mean prediction over the cells inside the site-year area of
  applicability and the share of cells outside it, and `temporal_support.csv`
  counts cell-years outside by year, latitude zone and depth class. New
  outputs: `temporal_cells.csv` (years inside the site-year area of
  applicability, mean and trend per cell), `hovmoller_anomaly.csv` (differences
  from each band's own mean, over the cells inside in every year),
  `park_reconstruction.csv` (yearly means over those cells at each park's
  latitudes) and `site_depth_swap.csv` (predictions at the site locations with
  measured and with gridded depth).
* Comparison runs. `08_case_study.R` gains `CASE_DOMAIN` (corridor,
  nearshore_land, sampled_depth) and `CASE_DEPTH=idw`, which reproduces the
  site-interpolated depth of 2.2.0. Four runs are archived in
  `results/case_study/sensitivity/`: `etopo_depth` (depth from a crop of NOAA
  ETOPO 2022 at 2 arc-minutes, also in `data/bathymetry/`), `idw_depth`,
  `nearshore_land` and `sampled_depth`. Only their corridor outputs are
  archived, because their site-based outputs are identical to those of the main
  run. The coarse ETOPO grid agrees poorly with measured depth at the sites
  (Spearman 0.06; RMSE 6.3 m), yet the corridor-wide results are almost
  unchanged (81% and 87% outside, against 82% and 88%).
* New scripts: `08a_bathymetry_crop.R` (writes the two bathymetry crops),
  `08b_corridor_geometry.R` (distance of every corridor cell and site to the
  nearest land and of every cell to the nearest site; Figure S7),
  `08c_corridor_sensitivity.R` (the main run against the four comparison runs,
  the agreement of both grids with measured depth and the depth swap at the
  sites; Tables S12 and S13), `08d_aoa_sensitivity.R` (flagged share under
  alternative weights, thresholds and depth error; Table S14) and
  `08e_manuscript_values.R` (ledger of every corridor number quoted in the
  article, `results/case_study/manuscript_values.csv`).

Simulated fields:

* New `analysis/09_field_stationarity.R`: empirical semivariograms of the
  simulated fields against the nominal Matern model, and the range convention
  (Supplement S2, Figure S3).

Figures, tables and Makefile:

* Figure 6 draws its isobaths from the bathymetry grid. Figure 7 is redesigned:
  park trajectories, one map of the area of applicability over the 22 years,
  and change through time by latitude on a shared latitude axis. Figures 7 and
  S8 average over the cells inside the area of applicability, because a mean
  over the full corridor width is dominated by the deeper, unsupported cells.
* Supplement figures are numbered in order of appearance. Figures S3 (field
  semivariograms), S7 (corridor geometry) and S11 (corridor depth and area of
  applicability under the three depth surfaces) are new; the former S3 to S5
  are S4 to S6, the former S6 to S8 are S8 to S10 and the former S9 is S12.
  Scripts renamed accordingly: `make_figures_S2_S4_S5.R`, `make_figure_S6.R`
  (sdmTMB) and `make_figure_S12.R`; `make_figure_S3.R`, `make_figure_S7.R` and
  `make_figure_S11.R` are new.
* In-figure labels say control instead of placebo (Figures 3, S1 and S12), as
  do the README, the package documentation, the vignette and the engine checks
  (single-timestep control).
* All figure text is set in DejaVu Sans. Text drawn inside the panels (labels,
  annotations and panel tags) used to take the default sans-serif font of the
  machine, so the figures differed between machines; `figstyle.R` now sets the
  family for these layers as well. Figures 3, 6, S1, S3, S7 and S12 are redrawn
  with no change other than their text. So that the labels keep their place in
  the wider typeface, the park labels of Figures 6 and S7 are slightly smaller
  and the tag of Figure S3(f) is on two lines.
* Supplement Tables S12 to S14 are new and the former Tables S12 to S19 are S15
  to S22.
* `make case` also runs the corridor geometry. `make sensitivity` runs the four
  comparison runs, the sensitivity tables and the ledger; `make ledger` and
  `make corridor` rebuild the tables, the ledger and the corridor geometry from
  the archived results without the monitoring data. `make fields` writes the
  semivariograms and is part of `make all`.

# marineSim 2.2.0 (2026-12-14)

No simulation result changes. The article is reorganised around stRF as the
subject (performance, then the source of the gain, then the conditions that
limit it), and the repository follows the new figure and table numbers.

* `analysis/04_core_benchmark_table.R` now also writes
  `results/core_performance_by_n.csv`: mean test AUC by method and per timestep
  sample size, the overall mean, the smallest n at which median AUC reaches
  0.75, the share of scenarios won and the share of datasets in which stRF is
  ahead (main text Table 3).
* Main text figure order is now: Figure 1 method comparison, Figure 2
  decomposition, Figure 3 temporal block, Figure 4 robustness. Scripts renamed
  accordingly: `make_figure_1.R` (methods), `make_figures_2_4.R`
  (decomposition and robustness), `make_figure_3.R` (temporal). The figures
  themselves are byte identical to 2.1.0.
* Main text Table 4 is the decomposition by sample size
  (`expanded_T9_decomposition_by_n.csv`); the decomposition by design,
  detection and response is reported in the supplement only (Tables S12, S13
  and S15). Supplement tables are numbered in order of appearance.

# marineSim 2.1.0 (2026-10-22)

No simulation result changes. This release adds the decomposition along the
sample size gradient and reorders the main text figures so that the data
limited result leads.

* New `analysis/02c_decompose_by_n.R` writes
  `results/expanded_T9_decomposition_by_n.csv` (exact Shapley decomposition
  within each per timestep sample size, pooled over designs; main text Table 3,
  Figure 1a, Appendix S9 Table S16) and
  `results/expanded_T10_decomposition_by_n_design.csv` (the same within each
  design; Appendix S9 Table S17).
* Supplement figures S5 to S8 are renumbered in order of appearance: the
  sdmTMB figure (Appendix S6) is now Figure S5 and the case study figures
  (Appendix S7) are S6 to S8; `make_figure_S8.R` becomes `make_figure_S5.R`.
* Main text figure order is now: Figure 1 decomposition (new panel (a) against
  sample size), Figure 2 temporal block, Figure 3 robustness, Figure 4 method
  comparison. Scripts renamed accordingly: `make_figures_1_3.R`,
  `make_figure_2.R` (temporal), `make_figure_4.R` (methods).

# marineSim 2.0.0 (2026-10-09)

Results change in this release: every clustered and stratified design number in
the article is replaced. Version 1.0.0 (Zenodo 10.5281/zenodo.23103920) remains
the record of the earlier generator. (The July revision's local tags v2.0.0 and
v2.0.1, never pushed, are dropped so that this release can carry the number;
that revision remains in the history before 1.0.0.)

* `sample_sites()` now implements the clustered design as preferential sampling
  (cells drawn without replacement with probability proportional to a three
  component Gaussian intensity), so exactly n distinct cells are returned and the
  design stays clustered at every n. The 1.0.0 generator rounded continuous
  draws to cells and topped up collisions with uniformly random cells, which made
  14% (n = 100), 25% (n = 200) and 45% (n = 500) of "clustered" sites random; it
  is retained as `"clustered_legacy"`. The stratified design now draws one cell
  per chosen block (previously about 3% of sites collided at n = 500 and were
  topped up at random; retained as `"stratified_legacy"`).
* The clustered and stratified arms of the benchmark (2,520 datasets) and their
  GAM comparator fits were rerun; random design rows are unchanged and reproduce
  the 1.0.0 archive exactly. `results/` and all affected figures and tables are
  updated. Six clustered draws with a degenerate training response were
  discarded (3,774 datasets, 79,254 fits).
* Figure 3 now resolves the temporal block by span, sample size and spatial
  coverage (tables T6 to T8, `02b_temporal_coverage.R`); the former pooled figure
  is Supplement Figure S9. Figure 2 shows the clustered and stratified design
  effects in separate panels.
* `01_ablation_expanded.R` and `03_gam_core.R` accept `ABL_DESIGNS` to rerun a
  subset of designs; `05_si_figures_data.R`, `06_s6_sdmtmb.R` and `07_s6_pooled.R`
  attach ranger explicitly. The vignette is updated for the corrected designs.

# marineSim 1.0.0 (2026-10-02)

Release accompanying the submitted article. R is the sole computational engine.
The earlier tags v2.0.0 and v2.0.1 belong to the July revision (whose DESCRIPTION
still read 0.3.0); this release of the replaced engine is numbered 1.0.0.

* The package now contains the harmonised simulation engine of Section 3.1 to 3.4
  (ground truth generator with occurrence and Poisson abundance, three sampling
  designs, the four feature blocks, forest and GLM scoring, exact Shapley
  decomposition with cluster bootstrap, area of applicability). Function bodies
  are those of the scripts that produced the reported results; a rerun through
  the installed package reproduces the archived rows exactly.
* `analysis/` holds the numbered scripts that generate every number in the
  article and Supplement, including the expanded grid (three designs, six
  realisations, T = 10, detection 0.7, Poisson abundance), the GAM and sdmTMB
  comparators, and the R implementation of the seagrass case study.
* `results/` and `figures/` hold the reported outputs; `figures/scripts/` draws
  the figures from `results/` with ggplot2, so the whole repository is R.
* Removed: the earlier Python pipeline (`python/`), the `{targets}` pipeline and
  the previous `R/` sources, all of which implemented an earlier generator and
  are superseded. They remain in the git history before this release.
