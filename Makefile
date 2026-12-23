# marineSim — reproduce the article from the repository root.
# The ablation grid takes hours; everything else runs in minutes to an hour.
RS   := Rscript
A    := analysis
F    := figures/scripts
DATA ?= data/raw/Bayesiandataset_2025_final.csv

.PHONY: help install check verify benchmark decompose gam core si fields s6 case sensitivity corridor ledger figures all

help:
	@grep -E '^[a-z]+:.*?##' $(MAKEFILE_LIST) | sed 's/:.*##/\t/'

install:  ## build, check and install the R package
	R CMD build marineSim && _R_CHECK_FORCE_SUGGESTS_=false R CMD check --no-manual marineSim_*.tar.gz && R CMD INSTALL marineSim_*.tar.gz

verify:  ## engine mechanism checks (run first)
	cd $(A) && $(RS) 00_verify_engine.R

benchmark:  ## expanded ablation grid, one core, resumable (~4-5 h)
	cd $(A) && $(RS) 01_ablation_expanded.R

decompose:  ## Shapley tables T1-T10 and the coverage analysis
	cd $(A) && $(RS) 02_decompose.R && $(RS) 02b_temporal_coverage.R && $(RS) 02c_decompose_by_n.R

gam:  ## spatial GAM on Stage A datasets (~1 h)
	cd $(A) && $(RS) 03_gam_core.R

core:  ## five method core benchmark tables (Figure 1, Table 3)
	cd $(A) && $(RS) 04_core_benchmark_table.R

si:  ## S2-S5 data and S6 pooled stRF
	cd $(A) && $(RS) 05_si_figures_data.R && $(RS) 07_s6_pooled.R

s6:  ## sdmTMB comparator (needs sdmTMB; ~2 h)
	cd $(A) && $(RS) 06_s6_sdmtmb.R

fields:  ## semivariograms of the simulated fields (Supplement S2, Figure S3)
	cd $(A) && $(RS) 09_field_stationarity.R

case: $(DATA)  ## case study (needs the monitoring data; depth from AusBathyTopo in data/bathymetry unless CASE_BATHY names another grid)
	cd $(A) && $(RS) 08_case_study.R && $(RS) 08b_corridor_geometry.R

sensitivity: $(DATA)  ## corridor sensitivity runs and tables (Supplement S7, Tables S12 to S14), then the ledger of quoted numbers
	cd $(A) && CASE_OUT=../results/case_study/sensitivity/etopo_depth CASE_BATHY=../data/bathymetry/etopo2022_2min_swwa.tif $(RS) 08_case_study.R \
	  && CASE_OUT=../results/case_study/sensitivity/idw_depth CASE_DEPTH=idw $(RS) 08_case_study.R \
	  && CASE_OUT=../results/case_study/sensitivity/nearshore_land CASE_DOMAIN=nearshore_land $(RS) 08_case_study.R \
	  && CASE_OUT=../results/case_study/sensitivity/sampled_depth CASE_DOMAIN=sampled_depth $(RS) 08_case_study.R \
	  && $(RS) 08c_corridor_sensitivity.R && $(RS) 08d_aoa_sensitivity.R && $(RS) 08e_manuscript_values.R

ledger:  ## sensitivity tables and ledger from the archived runs (no data needed)
	cd $(A) && $(RS) 08c_corridor_sensitivity.R && $(RS) 08d_aoa_sensitivity.R && $(RS) 08e_manuscript_values.R

corridor:  ## corridor geometry from the archived case study results (no data needed)
	cd $(A) && $(RS) 08b_corridor_geometry.R

$(DATA):
	@echo "Missing $(DATA). Case study data are not redistributed; see README, Data availability."; exit 1

figures:  ## draw all figures from results/ (ggplot2)
	cd $(F) && $(RS) make_figure_1.R && $(RS) make_figures_2_4.R && $(RS) make_figure_3.R && $(RS) make_figures_S2_S4_S5.R \
	  && $(RS) make_figure_S3.R && $(RS) make_figure_S6.R && $(RS) make_figure_S1.R && $(RS) make_figure_S12.R && $(RS) make_figure_S7.R && $(RS) make_figures_case.R && $(RS) make_figure_S11.R

all: verify benchmark decompose gam core si fields figures  ## everything except sdmTMB and the case study
