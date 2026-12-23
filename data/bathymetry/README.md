# Bathymetry for the case study corridor

Two crops for 114.2 to 116.4 E and 34.4 to 29.6 S, elevation in metres, negative below sea level. Both are written by
`analysis/08a_bathymetry_crop.R`.

## `ausbathytopo_2026_250m_swwa.tif` (the grid used by the analysis)

* Source: AusBathyTopo 250m (Australia) 2026 Grid - A national-scale depth and elevation dataset and derived terrain
  variables (Purdon, K., Berry, C., Siwabessy, J. and Spinoccia, M., 2026, Geoscience Australia;
  https://pid.geoscience.gov.au/dataset/ga/151280). File `AusBathyTopo_Australia_2026_250m_MSL_cog.tif`: elevation
  relative to mean sea level, 0.0025 degrees (about 250 m), WGS 84; land cells hold positive elevations.
  (c) Commonwealth of Australia (Geoscience Australia) 2026, Creative Commons Attribution 4.0 International Licence.
* The crop is 880 by 1,920 cells. `ausbathytopo_2026_250m_swwa_tid.tif` is the matching crop of the type identifier
  grid (`..._MSL_tid.tif`), which records the kind of source behind each cell. The codes present in the crop are 0, 11,
  14, 15, 16 and 70; 60 of the 61 monitoring sites fall on code 15 and one on code 14. Take the meaning of the codes
  from the product documentation; the analysis does not use them.
* How it is used: `analysis/08_case_study.R` reads depth at each corridor cell and at each site by bilinear
  interpolation, with land cells set to zero. The models are trained on the depth measured at the sites.
* Agreement with measured depth at the 61 sites: Spearman correlation 0.58, root mean squared difference 3.1 m, median
  absolute difference 0.9 m; the grid is 0.2 m deeper on average. Medians by park (measured, gridded): Jurien Bay 4.1,
  1.6 m; Marmion 8.9, 8.8; Cockburn Sound 3.8, 4.0; Shoalwater 2.8, 3.4; Ngari Capes 9.7, 9.8.

## `etopo2022_2min_swwa.tif` (the coarse grid of the comparison run)

* Source: NOAA ETOPO 2022 global relief model (NOAA National Centers for Environmental Information, 2022,
  doi:10.25921/fd45-gt74; MacFerrin et al., 2025, doi:10.5194/essd-17-1835-2025), 60 arc-second surface
  (`ETOPO_2022_v1_60s_N90W180_surface.nc`), as redistributed at 2 arc-minutes with land masked (NA) in the object
  `dd_rbathy_cont` of https://github.com/MikkoVihtakari/ggOceanMapsLargeData (file `data/dd_rbathy_cont.rda`,
  commit f3b189e, 22 June 2026). 66 by 144 cells of about 3.1 by 3.7 km.
* Agreement with measured depth at the 61 sites: Spearman correlation 0.06, root mean squared difference 6.3 m; for 19
  sites the nearest cell is land.
* How it is used: the run `results/case_study/sensitivity/etopo_depth` (`CASE_BATHY` pointed at this file) shows that
  the corridor-wide results do not depend on the resolution of the bathymetry (Supplement S7, Table S12).

## Using another grid

Point `CASE_BATHY` at any raster readable by terra (longitude and latitude in degrees, elevation in metres, negative
below sea level) and run `make case sensitivity figures`. `analysis/08e_manuscript_values.R` rewrites the ledger of
quoted numbers, which shows what would change in the article.
