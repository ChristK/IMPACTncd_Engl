# if (requireNamespace("IMPACTncdEngland", quietly = TRUE)) {
#   remove.packages("IMPACTncdEngland")
#   # Also delete snapshot so installLocalPackageIfChanged() will reinstall
#   unlink("./Rpackage/.IMPACTncd_England_model_pkg_snapshot.rds")
# }
source("./global.R")
IMPACTncd <- Simulation$new("scenarios/Ethnicity/sim_design_ethnicity.yaml")

IMPACTncd$
  del_logs()$
  del_outputs()$
  # del_synthpops()$
  # del_parfs()$
  run(1:100, multicore = TRUE, "sc0")

IMPACTncd$export_summaries(multicore = TRUE)

# Output strata, defined ONCE and passed to both export_tables() calls below,
# so tables/ (5-year age bands) and tables2agegrps/ (30-64 / 65-99) always
# hold the same set of tables. Under two_agegrps = TRUE, `agegrp` in a stratum
# means the two coarse groups; a stratum without `agegrp` gives the same table
# in both folders (kept in both, so each folder is complete on its own).
# Elements not listed here (le_ons, le_esp, equity) keep their defaults.
strata_ethnicity <- list(
  ons = list(
    "year",
    c("year", "ethnicity"),
    c("year", "dimd"),
    c("year", "ethnicity", "dimd"),
    c("year", "agegrp"),
    c("year", "agegrp", "ethnicity"),
    c("year", "agegrp", "ethnicity", "dimd")
  ),
  esp = list(
    "year",
    c("year", "ethnicity"),
    c("year", "dimd"),
    c("year", "ethnicity", "dimd")
  ),
  mrtl_ons = list(
    "year",
    c("year", "ethnicity"),
    c("year", "dimd"),
    c("year", "agegrp"),
    c("year", "agegrp", "ethnicity"),
    c("year", "agegrp", "ethnicity", "dimd")
  ),
  mrtl_esp = list(
    "year",
    c("year", "ethnicity"),
    c("year", "dimd"),
    c("year", "ethnicity", "dimd")
  ),
  disease_char = list(
    "year",
    c("year", "ethnicity"),
    c("year", "dimd"),
    c("year", "ethnicity", "dimd")
  ),
  xps_ons = list(
    "year",
    c("year", "ethnicity"),
    c("year", "agegrp20"),
    c("year", "agegrp20", "ethnicity"),
    c("year", "agegrp20", "ethnicity", "qimd")
  ),
  xps_esp = list(
    "year",
    c("year", "ethnicity"),
    c("year", "qimd"),
    c("year", "ethnicity", "qimd")
  )
)

IMPACTncd$export_tables(
  baseline_year_for_change_outputs = 2026L,
  two_agegrps = FALSE, # -> tables/
  multicore = TRUE,
  cea = FALSE, # sc0 only — nothing to contrast
  equity = FALSE, # ditto
  strata = strata_ethnicity
)
IMPACTncd$export_tables(
  baseline_year_for_change_outputs = 2026L,
  two_agegrps = TRUE, # -> tables2agegrps/
  multicore = TRUE,
  cea = FALSE, # sc0 only — nothing to contrast
  equity = FALSE, # ditto
  strata = strata_ethnicity
)

print("Simulation has finished!")
