# marineSim — spatio-temporal random forests for marine SDM under data limitation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23103919.svg)](https://doi.org/10.5281/zenodo.23103919)

Code, results and figures behind the article

> Afrifa-Yamoah, E., Fouedjio, F., Arya, E., Awuah-Mensah, Y. K., Siqueira, A. and Mueller, U.
> *Spatio-temporal random forests with adaptive local features for marine species
> distribution modelling under data limitation.* Methods in Ecology and Evolution
> (submitted).

Everything reported in the article and its Supplement, numbers and figures alike,
is produced in **R** by the `marineSim` package, the scripts in `analysis/` and the
ggplot2 scripts in `figures/scripts/`.

## What the method does

stRF is an ordinary random forest fitted on an augmented feature map
Φ = [covariates | C | E | L | T] built from the training sites alone:

| Block | Name | Content |
|---|---|---|
| C | Coordinates | x, y |
| E | Euclidean distance fields | distance to k-means anchors of the training sites (15 in the simulation, 8 in the case study) |
| L | Multi scale spatial lags | mean training response within 25, 75 and 150 km, leave one out at training sites |
| T | Temporal features | previous timestep response and site history mean, read at the nearest training site |

The benchmark attributes the gain of stRF over a covariate only GLM to algorithmic
flexibility (RF on covariates minus GLM) and to each block by an exact Shapley
decomposition over the 16 coalitions of {C, E, L, T}, with a single-timestep control (T = 1), a
same-timestep nearest neighbour control (NN0) and a cluster bootstrap over
independent field realisations. A standard RF is the empty coalition, a spatial RF
is {C} and stRF is {C, E, L, T}.

## Repository layout

```
marineSim/              R package: the simulation engine (install this first)
  R/                    grf, world, designs, features, dataset, fit, coalitions, aoa
  tests/testthat/       the verification protocol as unit tests
analysis/               scripts that produce every number in the article, in order
  00_verify_engine.R    PASS/FAIL mechanism checks (run first)
  01_ablation_expanded.R  GLM + 20 coalitions on the expanded grid (resumable, shardable)
  02_decompose.R        Shapley tables T1 to T7 with cluster bootstrap
  02c_decompose_by_n.R  Shapley tables T9 and T10 along the sample size gradient
  02b_temporal_coverage.R  temporal value against nearest site distance (T8); clustered design random fill
  03_gam_core.R         spatial GAM on the Stage A datasets
  04_core_benchmark_table.R  five method core benchmark (Figure 1, Tables 2 and 3)
  05_si_figures_data.R  worlds, tuning sensitivity, calibration (S2 to S5)
  06_s6_sdmtmb.R        sdmTMB comparator (S6)
  07_s6_pooled.R        stRF on pooled timesteps (S6)
  08_case_study.R       Posidonia sinuosa case study (Section 4, S7); corridor depth from the bathymetry grid in data/bathymetry
                        (CASE_BATHY points at another grid; CASE_DEPTH and CASE_DOMAIN select the sensitivity runs)
  08a_bathymetry_crop.R    writes the bathymetry crops in data/bathymetry (AusBathyTopo 250 m and ETOPO 2022; see its README)
  08b_corridor_geometry.R  distance of corridor cells and sites to land and to the nearest site (S7, Figure S7)
  08c_corridor_sensitivity.R  the corridor under a coarse grid, site-interpolated depth and restricted domains; the depth
                           swap at the sites (S7, Tables S12 and S13)
  08d_aoa_sensitivity.R    flagged share under alternative weights, thresholds and depth error (S7, Table S14)
  08e_manuscript_values.R  ledger of every corridor number quoted in the article (results/case_study/manuscript_values.csv)
  09_field_stationarity.R  semivariograms of the simulated fields against the nominal model (S2, Figure S3)
results/                outputs of the scripts above, as reported
  ablation_expanded.csv       3,774 datasets x (GLM + 20 coalitions)
  expanded_T1..T8_*.csv       decomposition tables (T6 to T8 resolve the temporal block by n, design and coverage)
  temporal_coverage_T5.csv    per dataset nearest site distance and Shapley values behind Figure 3c
  clustered_legacy_random_fill.csv  random fill of the 3.0.x clustered generator, kept for the record
  core_five_methods.csv       Figure 1 data
  core_performance_by_n.csv   Table 3 (mean AUC by method and sample size)
  si/                         gam_core, figS2..S4 data, tableS1/S5/S6
  case_study/                 cv_regimes, importance, corridor, rolling_origin, intervals, meta.json, corridor_geometry;
                              for the yearly reconstruction temporal_cells, hovmoller_anomaly, park_reconstruction,
                              temporal_support, hovmoller and site_depth_swap; manuscript_values (the ledger of quoted
                              corridor numbers)
  case_study/sensitivity/     the four comparison runs (etopo_depth, idw_depth, nearshore_land, sampled_depth) and
                              sensitivity_*.csv
figures/
  main/Figure1..7.png   article figures (the Supplement's Figure S1 is the schematic)
  si/FigureS1..S12.png  Supplement figures (S3 field semivariograms, S7 corridor map and S11 depth surfaces added in 2.3.0)
  scripts/              ggplot2 scripts that draw the figures from results/ (figstyle.R holds the palette)
data/
  coast_wa.json         simplified Western Australian coastline used for the corridor maps
  bathymetry/           crops of AusBathyTopo 250 m (2026; the grid used) and of NOAA ETOPO 2022 at 2 arc-minutes (the
                        coarse grid of the comparison run), with their provenance
  raw/                  (not distributed) case study data, see Data availability
```

## Reproducing the study

### 1. Install

R >= 4.1 with `ranger` (the only hard dependency of the package). The auxiliary
scripts also use `mgcv`, `jsonlite`, `sp` and, for Supplement S6, `sdmTMB`; the
figure scripts use `ggplot2`, `patchwork`, `scales` and (optionally) `ragg`.

```r
install.packages(c("ranger", "mgcv", "jsonlite", "sp", "testthat", "ggplot2", "patchwork", "scales", "ragg"))
install.packages("marineSim", repos = NULL, type = "source")   # from the repository root
# or: remotes::install_github("EAfrifa-Yamoah/marineSim", subdir = "marineSim")
```

The reported results were produced with R 4.3.3, ranger 0.16.0 and mgcv 1.9-1 on
x86_64 Linux; sdmTMB was installed from its GitHub source at the time of the S6 run
and its version string was not captured in the archived outputs (record it with
`packageVersion("sdmTMB")` when S6 is rerun). Forest fits are seeded and single threaded
(`num.threads = 1`), so results are reproducible on the same ranger version;
a different ranger version may change the forest's random stream.

### 2. Verify the engine (two minutes)

```bash
cd analysis
Rscript 00_verify_engine.R        # every line must read PASS
```

The same checks run as `testthat` tests inside the package (`R CMD check`).

### 3. Run the simulation benchmark

Single core, about 4 to 5 hours:

```bash
Rscript 01_ablation_expanded.R    # stages A_designs B_T10 C_detect D_abundance
```

In parallel, one shard per core, writing separate files that are merged afterwards:

```bash
for k in 0 1 2 3; do ABL_SHARD=$k/4 Rscript 01_ablation_expanded.R & done; wait
Rscript -e 'f <- list.files("../results", "^ablation_expanded_shard.*csv$", full.names = TRUE)
  d <- do.call(rbind, lapply(f, read.csv, check.names = FALSE))
  key <- c("response","detection","design","world_cfg","realisation","n","n_time","rep")
  write.csv(d[!duplicated(d[key]), ], "../results/ablation_expanded.csv", row.names = FALSE)'
```

Both forms are resumable (completed dataset keys are skipped) and give identical
rows, because every dataset seed is a deterministic function of the world seed,
sample size, timesteps, design, replicate, detection and response type
(`dataset_seed()`).

Then:

```bash
Rscript 02_decompose.R            # tables T1 to T7            (minutes)
Rscript 02c_decompose_by_n.R      # tables T9 and T10 by sample size (minutes)
Rscript 02b_temporal_coverage.R   # table T8, coverage per dataset (~5 min)
Rscript 03_gam_core.R             # spatial GAM                 (~1 h)
Rscript 04_core_benchmark_table.R # Figure 1 data, Table 3
Rscript 05_si_figures_data.R      # S2 to S5 data              (~30 min)
Rscript 07_s6_pooled.R            # S6 pooled stRF             (minutes)
Rscript 06_s6_sdmtmb.R            # S6 sdmTMB (needs sdmTMB)   (~2 h)
```

### 4. Run the case study

Place the site level monitoring data at `data/raw/Bayesiandataset_2025_final.csv`
(see Data availability), then

```bash
Rscript 08_case_study.R           # ~4 min on one core; needs terra to read the bathymetry grid
Rscript 08b_corridor_geometry.R   # distances of cells and sites to land and to the nearest site
cd .. && make sensitivity         # four comparison runs, Tables S12 to S14 and the ledger (~15 min)
```

Depth at the corridor cells comes from `data/bathymetry/ausbathytopo_2026_250m_swwa.tif` (AusBathyTopo 250 m, 2026;
provenance in `data/bathymetry/README.md`). To rerun on another grid, set `CASE_BATHY` to its path before the
commands above. `results/case_study/manuscript_values.csv` then lists every corridor number quoted in the article
as recomputed, so the sentences that need revising can be found by comparing it with the committed copy.

### 5. Draw the figures

```bash
cd ../figures/scripts
Rscript make_figure_1.R; Rscript make_figures_2_4.R; Rscript make_figure_3.R
Rscript make_figures_S2_S4_S5.R; Rscript make_figure_S3.R; Rscript make_figure_S6.R; Rscript make_figure_S1.R
Rscript make_figure_S7.R; Rscript make_figure_S12.R
Rscript make_figures_case.R       # Figures 5 to 7 and S8 to S10
Rscript make_figure_S11.R         # corridor depth and applicability under the three depth surfaces
```

`make figures` runs them all. Each script reads only `results/` (and `data/coast_wa.json` for the maps) and
writes 300 dpi PNG files to `figures/main/` and `figures/si/`. The committed PNG
files were produced by these scripts with ggplot2 3.4.4, patchwork 1.2.0 and ragg
1.2.7; another ggplot2 version may differ in minor layout details. All figure text is
set in DejaVu Sans, which must be installed for the figures to be reproduced exactly.

## Verification performed before release

* `R CMD check` passes (one NOTE: sdmTMB, a suggested package, was not installed on the checking machine).
* A 131 dataset slice of Stage A rerun through the installed package reproduces the
  archived `ablation_expanded.csv` rows exactly (21 score columns, maximum absolute
  difference 0); after the 4.0.0 design change the random design rows were rerun
  again and still match.
* `02_decompose.R`, `02c_decompose_by_n.R` and `04_core_benchmark_table.R` reproduce the archived tables
  exactly from `ablation_expanded.csv`.
* The case study rerun from `08_case_study.R` reproduces every archived CSV in `results/case_study/` exactly. Its
  validation, importance, rolling-origin and interval outputs are identical to those of version 2.2.0; the corridor
  outputs changed with the depth surface (see NEWS.md). The comparison run on the coarse grid reproduces the corridor
  outputs committed on 23 December 2026 for that grid exactly.
* Twelve GAM fits rerun through `03_gam_core.R` match `si/gam_core.csv` to 1e-9.
* The figure files were regenerated from `results/` by the R scripts.

## Data availability

The simulation is fully synthetic and regenerates from the seeds in `world_grid()`.
The case study uses long term *Posidonia sinuosa* monitoring data from five Western
Australian marine parks that are not ours to redistribute; they are available from
the data custodians on request (see the article's Data Availability Statement).
`data/raw/` is excluded by `.gitignore`.

## Citation

See `CITATION.cff`. Please cite both the article and the archived software release.
Version 1.0.0 is archived on Zenodo at https://doi.org/10.5281/zenodo.23103920 (version DOI); version 2.0.0 corrects the clustered and stratified sampling designs and replaces the affected results (see NEWS.md).
The concept DOI https://doi.org/10.5281/zenodo.23103919 always resolves to the latest version.

## Licence

MIT, see `LICENSE`.
