# To enable computation on multiple instances simultaneously,
# results are documented separately for each estimation
# all results are then merged using this code
# If computing remotely, this code should be run locally after downloading all results

library(here)
library(dplyr)

source(here("code", "sunab_aggregate_vcov.R"))
source(here("code", "weight_dydid_pipeline_v9.R"))

version <- "v9"
dir_results <- here("results-exo", version)

# Rebuild merged weighting tables ----

all_weighting_tables <- rebuild_weighting_tables(
  dir_out = dir_results,
  write_csv = TRUE
)

# Rebuild merged estimation tables ----

all_estimation_tables <- rebuild_estimation_tables(
  dir_out = dir_results,
  write_csv = TRUE
)

# Rebuild merged descriptive tables ----

all_descriptive_tables <- rebuild_descriptive_tables(
  dir_out = dir_results,
  write_csv = TRUE
)