# 00_run_all.R -- rebuild everything from Sophie's source spreadsheets.
# Run from the ajare_rebuild/ folder:  Rscript R/00_run_all.R

stopifnot(file.exists(file.path("R", "lp_functions.R")))
for (d in c("data", "output", file.path("output", "figures"), file.path("output", "tables")))
  dir.create(d, showWarnings = FALSE)

source(file.path("R", "01_build_panel.R"), echo = FALSE)
source(file.path("R", "13_build_farm_invest.R"), echo = FALSE)   # farm building consents + fertiliser/tractor imports
source(file.path("R", "02_replicate.R"),   echo = FALSE)
source(file.path("R", "03_gating.R"),      echo = FALSE)
source(file.path("R", "04_phaseB.R"),      echo = FALSE)
source(file.path("R", "05_fig_covid_control.R"), echo = FALSE)
source(file.path("R", "06_fig_cpu_index.R"),   echo = FALSE)
source(file.path("R", "19_fig_cpu_epu.R"),     echo = FALSE)   # Figure 2: CPU vs EPU
source(file.path("R", "07_narrative.R"),      echo = FALSE)
source(file.path("R", "08_narrative_ag.R"),   echo = FALSE)
source(file.path("R", "09_h24.R"),            echo = FALSE)
source(file.path("R", "10_ag_event_h24.R"),   echo = FALSE)
source(file.path("R", "11_fx_control.R"),     echo = FALSE)
source(file.path("R", "12_twi.R"),            echo = FALSE)
source(file.path("R", "14_farm_invest_lp.R"), echo = FALSE)
source(file.path("R", "15_fert_price.R"),     echo = FALSE)
source(file.path("R", "21_farm_machinery.R"), echo = FALSE)   # farm machinery imports: build, seasonally adjust, deflate, LP checks
source(file.path("R", "22_fertiliser.R"), echo = FALSE)      # fertiliser + phosphate rock imports: build, seasonally adjust, deflate, LP checks
source(file.path("R", "16_paper_figs.R"),     echo = FALSE)   # main-text figures 2-4
source(file.path("R", "23_fig_cpu_basaglia.R"), echo = FALSE)  # Figure A1: our index vs Basaglia et al. (2025)
source(file.path("R", "24_basaglia_appendix.R"), echo = FALSE) # appendix: figures 2-6 with the Basaglia et al. (2025) index
source(file.path("R", "17_gdp_sector_decomp.R"), echo = FALSE) # industry decomposition of the GDP response
source(file.path("R", "18_gdp_official.R"),   echo = FALSE)   # official GDP(P) vs dissertation GDP series
source(file.path("R", "20_svar_figs.R"),      echo = FALSE)   # SVAR alternative to the expectations and output figures (~3 min)

writeLines(capture.output(sessionInfo()), file.path("output", "sessionInfo.txt"))
cat("\nDone. Figures in output/figures, tables in output/tables.\n")
