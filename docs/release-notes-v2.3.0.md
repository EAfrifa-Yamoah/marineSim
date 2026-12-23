No simulation result changes. This release responds to a collaborator review of the case study maps and of the description of the simulated fields. Depth over the case study corridor is now read from a bathymetry grid, the corridor results are reported with comparison runs and sensitivity tables, and the simulated fields are documented with their semivariograms. The validation, importance, rolling-origin and interval results of the case study do not depend on the corridor and are identical to those of 2.1.0.

Version 2.2.0 was not tagged, so this release also carries its changes (the last section below). `NEWS.md` holds the full entries for both versions.

## Case study corridor

* **Corridor depth from AusBathyTopo 250 m (2026).** `analysis/08_case_study.R` reads depth at the corridor cells from a crop of the AusBathyTopo 250m (Australia) 2026 grid (Geoscience Australia) instead of interpolating it from the sites. The crop is archived in `data/bathymetry/` with its type identifier grid and its provenance. Land cells of the grid are treated as zero depth, and `CASE_BATHY` points at any other grid readable by terra.
* At the 61 sites the gridded depth agrees with measured depth with a Spearman correlation of 0.58 and an RMSE of 3.1 m.
* With this depth, 82% of the corridor and 88% of corridor cell-years lie outside the area of applicability (7% and 30% in 2.1.0, where interpolation from the sites could not return water deeper than the deepest site).
* Habitat rank at a corridor cell is taken from the nearest site, and the inverse distance weighting of the remaining covariates is declared as constants (power 2, 4 nearest sites for the static map, 6 for the yearly fields, no search radius). The static and site-year areas of applicability use permutation importance and, for the static map, `area_of_applicability()` of the package.
* `results/case_study/corridor.csv`, `hovmoller.csv`, `depth_profile.csv`, `sites.csv` and `meta.json` are regenerated. New outputs: `temporal_cells.csv`, `temporal_support.csv`, `hovmoller_anomaly.csv`, `park_reconstruction.csv` and `site_depth_swap.csv`.

## Comparison runs and sensitivity

* `08_case_study.R` gains `CASE_DOMAIN` (corridor, nearshore_land, sampled_depth) and `CASE_DEPTH=idw`, which reproduces the site-interpolated depth of the earlier versions.
* Four comparison runs are archived in `results/case_study/sensitivity/`: `etopo_depth` (depth from a crop of NOAA ETOPO 2022 at 2 arc-minutes, also in `data/bathymetry/`), `idw_depth`, `nearshore_land` and `sampled_depth`. Only their corridor outputs are archived, because their site-based outputs are identical to those of the main run.
* The coarse ETOPO grid agrees poorly with measured depth at the sites (Spearman 0.06; RMSE 6.3 m), yet the corridor-wide results are almost unchanged (81% and 87% outside, against 82% and 88%).

## New scripts

* `analysis/08a_bathymetry_crop.R` writes the two bathymetry crops.
* `analysis/08b_corridor_geometry.R` computes the distance of every corridor cell and site to the nearest land and of every cell to the nearest site (Figure S7).
* `analysis/08c_corridor_sensitivity.R` compares the main run with the four comparison runs and tabulates the agreement of both grids with measured depth and the depth swap at the sites (Tables S12 and S13).
* `analysis/08d_aoa_sensitivity.R` gives the flagged share under alternative weights, thresholds and depth error (Table S14).
* `analysis/08e_manuscript_values.R` writes the ledger of every corridor number quoted in the article, `results/case_study/manuscript_values.csv`.
* `analysis/09_field_stationarity.R` writes the empirical semivariograms of the simulated fields against the nominal Matern model, and the range convention (Supplement S2, Figure S3).

## Figure numbering

Main text (the order changed in 2.2.0):

| Content | 2.1.0 | 2.3.0 | Script |
|---|---|---|---|
| Five method comparison | Figure 4 | Figure 1 | `make_figure_1.R` |
| Shapley decomposition by sample size and design; NN0 control | Figure 1 | Figure 2 | `make_figures_2_4.R` |
| Temporal block by span, sample size and spatial coverage | Figure 2 | Figure 3 | `make_figure_3.R` |
| Robustness: detection; occurrence and abundance shares | Figure 3 | Figure 4 | `make_figures_2_4.R` |
| Case study | Figures 5 to 7 | Figures 5 to 7 | `make_figures_case.R` |

Supplement:

| Content | 2.1.0 | 2.3.0 | Script |
|---|---|---|---|
| Semivariograms of the simulated fields | new | Figure S3 | `make_figure_S3.R` |
| Tuning sensitivity; calibration | Figures S3 and S4 | Figures S4 and S5 | `make_figures_S2_S4_S5.R` |
| stRF versus sdmTMB | Figure S5 | Figure S6 | `make_figure_S6.R` |
| Corridor geometry | new | Figure S7 | `make_figure_S7.R` |
| Case study | Figures S6 to S8 | Figures S8 to S10 | `make_figures_case.R` |
| Corridor depth and area of applicability under three depth surfaces | new | Figure S11 | `make_figure_S11.R` |
| Pooled temporal contribution under three estimators | Figure S9 | Figure S12 | `make_figure_S12.R` |

Figures S1 and S2 keep their numbers. Supplement Tables S12 to S14 are new and the former Tables S12 to S19 are S15 to S22.

## Figure changes

* Figure 6 draws its isobaths from the bathymetry grid.
* Figure 7 is redesigned: park trajectories, one map of the area of applicability over the 22 years, and change through time by latitude on a shared latitude axis.
* Figures 7 and S8 average over the cells inside the area of applicability, because a mean over the full corridor width is dominated by the deeper, unsupported cells.
* In-figure labels say control instead of placebo (Figures 3, S1 and S12), as do the README, the package documentation, the vignette and the engine checks (single-timestep control).
* All figure text is set in DejaVu Sans. Text drawn inside the panels (labels, annotations and panel tags) used to take the default sans-serif font of the machine, so the figures differed between machines; `figstyle.R` now sets the family for these layers as well. Figures 3, 6, S1, S3, S7 and S12 are redrawn with no change other than their text. So that the labels keep their place in the wider typeface, the park labels of Figures 6 and S7 are slightly smaller and the tag of Figure S3(f) is on two lines.

## Scripts renamed

* `make_figure_4.R` (method comparison) is now `make_figure_1.R`.
* `make_figures_1_3.R` is now `make_figures_2_4.R`.
* `make_figure_2.R` (temporal) is now `make_figure_3.R`.
* `make_figures_S2_S3_S4.R` is now `make_figures_S2_S4_S5.R`.
* `make_figure_S5.R` (sdmTMB) is now `make_figure_S6.R`.
* `make_figure_S9.R` is now `make_figure_S12.R`.

`make figures` runs the renamed scripts.

## Makefile

* `make case` also runs the corridor geometry.
* `make sensitivity` runs the four comparison runs, the sensitivity tables and the ledger.
* `make ledger` and `make corridor` rebuild the tables, the ledger and the corridor geometry from the archived results without the monitoring data.
* `make fields` writes the semivariograms and is part of `make all`.

## Changes from version 2.2.0

* `analysis/04_core_benchmark_table.R` also writes `results/core_performance_by_n.csv`: mean test AUC by method and per timestep sample size, the overall mean, the smallest n at which median AUC reaches 0.75, the share of scenarios won and the share of datasets in which stRF is ahead.
* The article is reorganised around stRF as the subject (performance, then the source of the gain, then the conditions that limit it), and the repository follows the new figure and table numbers.

## Metadata and documentation

* Version 2.3.0 in `DESCRIPTION`, `CITATION.cff` (released 2026-12-23) and `.zenodo.json`.
* README, NEWS, Makefile, vignette, `RELEASE.md` and script headers follow the new numbering.

## Reproducing

```bash
make fields        # semivariograms of the simulated fields
make case          # case study and corridor geometry (needs the monitoring data)
make sensitivity   # four comparison runs, sensitivity tables and the ledger (needs the monitoring data)
make ledger        # sensitivity tables and the ledger from the archived runs
make figures       # all figures from results/
```

## Citation

The concept DOI [10.5281/zenodo.23103919](https://doi.org/10.5281/zenodo.23103919) resolves to the latest archived version.

**Full changelog:** https://github.com/EAfrifa-Yamoah/marineSim/compare/v2.1.0...v2.3.0
