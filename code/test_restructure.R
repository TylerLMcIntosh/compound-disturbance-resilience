# script for testing re-structure of estimation runner
# We find that we get exactly equivalent results from the two approaches
# move forward with re-structuring that makes sensitivity analyses easier

# when we assess the effect of removing data from very far pre-fire (e.g. more than 10-15 years pre-fire),
# we find that estimated coefficients in our test data do not change,
# while SE estimates change by 0.001 or less

# This suggests that restricting the data can increase computational efficiency while maintaining
# robust estimates. 
# In our test case of lodgepole pine forests, min15 reduced coeffiecients estimated by 14.4% and the covariance elements by 26.6%
# while min10 reduced coefficients by 27% and vcov elements by 46.8%
# reducing peak computational needs dramatically


# test_restructure.R
# Matched regression test of the old explicit-spec runner and the new
# base-spec runner (08_dydid_estimation2_v9.R, outcome-specific weighting).
# Both branches use the SAME statistical pipeline and original v6 data.
# Run from the project root: Rscript code/test_restructure.R
# No production runner or supporting script is modified.

# 1. Shared setup and test settings ----
required_pkgs <- c("here", "dplyr", "tidyr", "purrr", "tibble", "stringr",
                   "readr", "arrow", "fixest", "WeightIt", "cobalt", "ggplot2",
                   "glue", "rlang", "jsonlite", "ggplot")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace,
                                      logical(1), quietly = TRUE)]
if (length(missing_pkgs)) stop("Install: ", paste(missing_pkgs, collapse = ", "))
library(dplyr)
library(fixest)
library(here)

source(here::here("code", "sunab_aggregate_vcov.R"))
# Use the SAME version for both branches to isolate runner restructuring.
# The original runner sourced v7; use v7 here instead if that is the version
# you want to validate both runners against.
pipeline_file <- here::here("code", "weight_dydid_pipeline_v9.R")
source(pipeline_file)

seed <- 1234L
nthreads <- 48L
fixest::setFixest_nthreads(nthreads)
run_name <- "GEE_resilience_v6_operational_ss500_ts50000"
dir_data <- here::here("data", "derived", run_name)
dir_parquet_short <- file.path(dir_data, "parquet_short")
dir_parquet_long <- file.path(dir_data, "parquet_long")
dir_test <- here::here("results-exo", "test_restructure")
dir_old <- file.path(dir_test, "old")
dir_new <- file.path(dir_test, "new")
stopifnot(dir.exists(dir_parquet_short), dir.exists(dir_parquet_long))
dir_ensure_local(c(dir_old, dir_new))

# Select only one weighted, six-year model in each branch.
# No event-time truncation: preserve the original runner's sample.
analysis_portion <- 1:15
forest_type <- "lodgepole_pine"
split_col <- "nfg_factor_clean"
percentile <- 90
b_nm <- "biotic_relaxedforestnorm_sum_n5_to_p0"
d_nm <- "pdsi_annual_sum_n5_to_p0"
outcome <- "rap_tree"
ref_period <- -6L
ci_level <- 0.95
dummy_cols <- c("cd_f", "cd_bf", "cd_df", "cd_bdf")
# Keep all three covariance specifications from the old runner.
# Set FALSE for a faster smoke test using only cluster_pt.
all_vcov <- FALSE
# TRUE produces observed trajectories for both models.
run_descriptive <- FALSE
# Reuse outputs only when the test settings below are unchanged.
skip_existing <- TRUE
# Numerical comparison tolerance (relative, with all.equal()).
tolerance <- 1e-6

settings <- list(run_name = run_name, analysis_portion = analysis_portion,
                 forest_type = forest_type, split_col = split_col,
                 percentile = percentile, threshold_population = "all_units",
                 b_nm = b_nm, d_nm = d_nm, outcome = outcome,
                 ref_period = ref_period, all_vcov = all_vcov,
                 run_descriptive = run_descriptive, seed = seed, nthreads = nthreads,
                 ci_level = ci_level, pipeline = basename(pipeline_file),
                 helper_md5 = unname(tools::md5sum(c(pipeline_file, here::here("code", "sunab_aggregate_vcov.R")))),
                 temporal_window = "unrestricted")
settings_file <- file.path(dir_test, "test_settings.rds")
if (file.exists(settings_file)) {
  if (!identical(readRDS(settings_file), settings)) {
    stop("Test settings changed. Archive test_restructure before rerunning.")
  }
} else {
  if (any(lengths(lapply(c(dir_old, dir_new), list.files)) > 0)) {
    stop("Existing test outputs without a settings record. Archive them first.")
  }
  saveRDS(settings, settings_file)
}

# Same dataset mappings, population filter, covariance and aggregation in both.
dataset_spec <- make_dataset_spec(unit_id = "pt_id", time_var = "year",
                                  trt_col = "fire", cohort_var = "FirstTreat",
                                  event_id = "fireid")
base_filter <- rlang::new_formula(NULL, rlang::expr(
  fire == 0 | (fire == 1 & analysis_subset %in% !!analysis_portion)
))

vcov_specs <- tibble::tibble(
  vcov_id = c(
    "cluster_pt",
    "cluster_h3",
    "conley_75km_5km"
  ),
  vcov_label = c(
    "Clustered SEs: pt_id",
    "Clustered SEs: h3jsr_5",
    "Conley SEs: 75 km cutoff, 5 km pixel"
  ),
  vcov = list(
    stats::as.formula("~ pt_id"),
    stats::as.formula("~ h3jsr_5"),
    fixest::vcov_conley(lat = "lat", lon = "long", cutoff = 75, pixel = 5, distance = "triangular")
  ),
  vcov_vars = list("pt_id", "h3jsr_5", c("lat", "long"))
)

if (!all_vcov) vcov_specs <- filter(vcov_specs, vcov_id == "cluster_pt")

agg_specs <- list(
  
  # Standard event study: cohort-averaged ATT per event_time x dummy_group.
  # Primary aggregation for pre-trend tests, ATT windows, and pairwise comparisons.
  make_agg_spec(
    id    = "event_study",
    agg   = "(year::-?[0-9]+):cohort::[0-9]+:(cd_.*)",
    group_fun = function(x) {
      x |>
        dplyr::mutate(
          event_time  = as.integer(stringr::str_extract(group_1, "-?[0-9]+")),
          dummy_group = group_2
        ) |>
        dplyr::select(term, event_time, dummy_group)
    },
    label = "Cohort-averaged event study by dummy group"
  ),
  
  # Cohort-bin event study: same estimates further stratified by cohort bin.
  # Script 3 subsets by cohort_bin to run cohort-stratified inference.
  # Adjust min/max cohort years to match your data.
  make_agg_spec(
    id    = "cohort_early_late",
    agg   = "(year::-?[0-9]+):cohort::([0-9]+):(cd_.*)",
    group_fun = function(x) {
      x |>
        dplyr::mutate(
          event_time  = as.integer(stringr::str_extract(group_1, "-?[0-9]+")),
          cohort      = as.integer(group_2),
          dummy_group = group_3,
          cohort_bin  = dplyr::case_when(
            cohort >= 2002 & cohort <= 2011 ~ "early",
            cohort >= 2012 & cohort <= 2021 ~ "late",
            TRUE ~ NA_character_
          )
        ) |>
        dplyr::filter(!is.na(cohort_bin)) |>
        dplyr::select(term, event_time, cohort_bin, dummy_group)
    },
    label = "Event study by cohort bin (early 2002-2011 / late 2012-2021) and dummy group"
  )
  
)

group_palette <- c(cd_f = "#E69F00", cd_bf = "#56B4E9",
                   cd_df = "#009E73", cd_bdf = "#CC79A7")

# Read the FULL unit-level dataset for universal thresholds, not just lodgepole.
# Use the same quantile definition in the two branches, independently computed.
short_data <- arrow::open_dataset(dir_parquet_short) |>
  select(all_of(c("pt_id", "fire", "analysis_subset", split_col, b_nm, d_nm))) |>
  collect()
stopifnot(nrow(short_data) > 0, !anyNA(short_data$pt_id),
          !anyDuplicated(short_data$pt_id), all(short_data$fire %in% c(0, 1)))
thresholds_use_model_filter <- FALSE
threshold_data <- short_data
lodgepole_units <- short_data |>
  filter(!!rlang::f_rhs(base_filter), .data[[split_col]] == forest_type)
stopifnot(nrow(lodgepole_units) > 0)

# The old classifier infers the drought tail from the sign of its cutoff.
# For this matched test require a negative PDSI cutoff, so it uses exactly
# the same lower-tail rule as the new classifier.
old_b_threshold <- stats::quantile(short_data[[b_nm]], .90, na.rm = TRUE, names = FALSE)
old_d_threshold <- stats::quantile(short_data[[d_nm]], 1 - .90, na.rm = TRUE, names = FALSE)
stopifnot(is.finite(old_b_threshold), is.finite(old_d_threshold))
if (old_d_threshold >= 0) stop("Old classifier assumes upper-tail drought when cutoff is nonnegative; cannot match new lower-tail PDSI rule.")

# Helpers for the test only. These do not replace any pipeline methods.
check_results <- function(result, stage) {
  errors <- purrr::keep(result$run_results, function(x) !is.null(x$error))
  if (length(errors)) stop(stage, ": ", paste(vapply(errors, function(x) x$error,
                                                     character(1)), collapse = "; "))
  invisible(result)
}

check_outputs <- function(dir_out, model_dir) {
  expected <- c("run_spec.rds", "coef.parquet", "dummy_group.parquet",
                "support.parquet", "registry.parquet")
  for (a in agg_specs) {
    expected <- c(expected, paste0("agg_", a$id, ".parquet"),
                  paste0("agg_", a$id, "__", vcov_specs$vcov_id, ".rds"))
  }
  missing <- expected[!file.exists(file.path(model_dir, expected))]
  if (length(missing)) stop("Incomplete run in ", model_dir, ": ",
                            paste(missing, collapse = ", "))
  coef_vcov <- unique(arrow::read_parquet(file.path(model_dir, "coef.parquet"))$vcov_id)
  if (!setequal(coef_vcov, vcov_specs$vcov_id)) stop("Missing covariance coefficient tables in ", model_dir)
  rebuild_weighting_tables(dir_out = dir_out, write_csv = TRUE)
  rebuild_estimation_tables(dir_out = dir_out, write_csv = TRUE)
  if (run_descriptive) rebuild_descriptive_tables(dir_out = dir_out, write_csv = TRUE)
  invisible(NULL)
}

# 2. OLD runner: explicit independent specification tables ----
# Original classifier, subset expansion, weighting formula and model formula.
# Only the original fixed thresholds are replaced by universal quantiles.

set_cd_groups <- function(df,
                          group_col,
                          b_nm,
                          d_nm,
                          b_threshold,
                          d_threshold,
                          dummy_cols      = c("cd_f", "cd_bf", "cd_df", "cd_bdf"),
                          include_control = FALSE) {
  
  if (d_threshold < 0) {
    df_new <- df |>
      dplyr::mutate(
        "{group_col}" := dplyr::case_when(
          fire == 1 & .data[[b_nm]] <  b_threshold & .data[[d_nm]] >  d_threshold ~ "f",
          fire == 1 & .data[[b_nm]] >= b_threshold & .data[[d_nm]] >  d_threshold ~ "bf",
          fire == 1 & .data[[b_nm]] <  b_threshold & .data[[d_nm]] <= d_threshold ~ "df",
          fire == 1 & .data[[b_nm]] >= b_threshold & .data[[d_nm]] <= d_threshold ~ "bdf",
          include_control & fire == 0                                               ~ "control",
          TRUE ~ NA_character_
        )
      )
  } else {
    df_new <- df |>
      dplyr::mutate(
        "{group_col}" := dplyr::case_when(
          fire == 1 & .data[[b_nm]] <  b_threshold & .data[[d_nm]] <  d_threshold ~ "f",
          fire == 1 & .data[[b_nm]] >= b_threshold & .data[[d_nm]] <  d_threshold ~ "bf",
          fire == 1 & .data[[b_nm]] <  b_threshold & .data[[d_nm]] >= d_threshold ~ "df",
          fire == 1 & .data[[b_nm]] >= b_threshold & .data[[d_nm]] >= d_threshold ~ "bdf",
          include_control & fire == 0                                               ~ "control",
          TRUE ~ NA_character_
        )
      )
  }
  
  # f as reference level for WeightIt factor
  df_new <- df_new |>
    dplyr::mutate("{group_col}" := relevel(factor(.data[[group_col]]), ref = "f"))
  
  # binary dummies for feols; NAs become 0 (control units get 0 for all dummies)
  level_names <- c("f", "bf", "df", "bdf")
  for (i in seq_along(dummy_cols)) {
    lv <- level_names[i]
    df_new[[dummy_cols[i]]] <- tidyr::replace_na(
      as.integer(!is.na(df_new[[group_col]]) & as.character(df_new[[group_col]]) == lv),
      0L
    )
  }
  
  df_new
}

old_classifier <- set_cd_groups
nfg_subset_specs <- expand_analysis_subset_specs_by_col(
  long_data_source = dir_parquet_long, split_col = "nfg_factor_clean",
  id_prefix = "nfg", values = "lodgepole_pine",
  short_data_source = dir_parquet_short, check_all_files = TRUE,
  base_filter = base_filter
)
stopifnot(nrow(nfg_subset_specs) == 1L)
outcome_specs <- tibble::tibble(outcome = "rap_tree")
sixyr_treatment_group_specs <- make_treatment_group_spec(
  group_id = "sixyr_b90d90_global", group_col = "sixyr_b90d90_global",
  dummy_cols = dummy_cols, group_fun = set_cd_groups,
  group_args = list(b_nm = b_nm, d_nm = d_nm,
                    b_threshold = old_b_threshold, d_threshold = old_d_threshold)
)
nfg_weighting_specs <- make_weighting_spec(
  weighting_id = "glm_ato_topoclimnfgrap",
  weight_formula = ~ tt_normal_aet + srtm + tpi + tt_normal_def + gam_rap_tree_pre6_fit,
  method = "glm", estimand = "ATO"
)

sunab_formula_6yr <- paste0(
  "{outcome} ~ ",
  "sunab(FirstTreat, year, ref.p = -6, no_agg = TRUE):cd_f + ",
  "sunab(FirstTreat, year, ref.p = -6, no_agg = TRUE):cd_bf + ",
  "sunab(FirstTreat, year, ref.p = -6, no_agg = TRUE):cd_df + ",
  "sunab(FirstTreat, year, ref.p = -6, no_agg = TRUE):cd_bdf",
  " | pt_id + year"
)

sixyr_model_specs <- make_model_spec(
  model_id = "sunab_glm_ato_topoclimnfgrap_6yr",
  formula_template = sunab_formula_6yr,
  estimator_type = "sunab", term_pattern = "^year::",
  weights_col = "glm_ato_topoclimnfgrap_weights", feols_args = list(mem.clean = TRUE)
)
old_groups <- old_classifier(lodgepole_units, "cd_group", b_nm, d_nm,
                             old_b_threshold, old_d_threshold, include_control = TRUE) |>
  select(pt_id, cd_group, all_of(dummy_cols))
readr::write_csv(tibble::tibble(b_nm, d_nm, percentile,
                                b_threshold = old_b_threshold,
                                d_threshold = old_d_threshold,
                                n_reference = nrow(short_data)),
                 file.path(dir_old, "thresholds.csv"))
arrow::write_parquet(old_groups, file.path(dir_old, "cd_groups.parquet"))
old_counts <- old_groups |>
  mutate(cd_group = factor(coalesce(as.character(cd_group), "unclassified"),
                           levels = c("f", "bf", "df", "bdf", "control", "unclassified"))) |>
  count(cd_group, name = "n_units", .drop = FALSE)
readr::write_csv(old_counts, file.path(dir_old, "cd_group_count.csv"))
old_model_dir <- file.path(dir_old, "tables", "by_run", make_run_stub(
  nfg_subset_specs$subset_id, outcome_specs$outcome,
  sixyr_treatment_group_specs$group_id, sixyr_model_specs$model_id))

message("\n=== OLD RUNNER ===")
set.seed(seed)
old_start <- proc.time()[["elapsed"]]
old_weight_result <- run_weighting_experiment(
  dataset_spec = dataset_spec, analysis_subset_specs = nfg_subset_specs,
  treatment_group_specs = sixyr_treatment_group_specs,
  weighting_specs = nfg_weighting_specs, dir_out = dir_old,
  skip_existing = skip_existing, verbose_timing = TRUE, .progress = TRUE
)
check_results(old_weight_result, "Old weighting")
rebuild_weighting_tables(dir_out = dir_old, write_csv = TRUE)
old_result <- run_experiment(
  dataset_spec = dataset_spec, analysis_subset_specs = nfg_subset_specs,
  outcome_specs = outcome_specs, treatment_group_specs = sixyr_treatment_group_specs,
  model_specs = sixyr_model_specs, vcov_specs = vcov_specs, agg_specs = agg_specs,
  dir_out = dir_old, group_palette = group_palette, ci_level = ci_level,
  run_estimation = TRUE, run_descriptive = run_descriptive,
  descriptive_args = list(treated_year_var = "burn_year", control_year_var = "mock_burn_year"),
  skip_existing = skip_existing, verbose_timing = TRUE, .progress = TRUE
)
check_results(old_result, "Old estimation")
check_outputs(dir_old, old_model_dir)
old_elapsed <- proc.time()[["elapsed"]] - old_start
gc()

# 3. NEW runner: base specification -> generated specification objects ----
# Adapted directly from the latest outcome-specific weighting runner.
# Only one fit and one forest subset are selected. No additional covariance
# or independence sensitivities, as these are absent from the old runner.
base_spec <- list(
  outcome = "rap_tree", percentile = 90,
  threshold_population = "all_units", threshold_scope = "universal",
  b_nm = "biotic_relaxedforestnorm_sum_n5_to_p0",
  d_nm = "pdsi_annual_sum_n5_to_p0", tv_drought = NA_character_,
  weighted = TRUE, group_id = "sixyr_b90d90_global"
)
sensitivity_specs <- list()
fit_specs <- c(list(primary = base_spec), lapply(sensitivity_specs, function(x) {
  stopifnot(all(names(x) %in% names(base_spec)))
  utils::modifyList(base_spec, x, keep.null = TRUE)
}))

# Use distinct weighting IDs (and therefore weight columns and model IDs)
# for each outcome, so cached weights cannot be reused across outcomes.
make_outcome_weighting_spec <- function(outcome, split_col) {
  stopifnot(split_col %in% c("nfg_broad_type", "nfg_factor_clean"))
  covariates <- c("tt_normal_aet", "srtm", "tpi", "tt_normal_def",
                  if (split_col == "nfg_broad_type") "nfg_factor",
                  paste0("gam_", outcome, "_pre6_fit"))
  make_weighting_spec(
    weighting_id = paste0("glm_ato_topoclimnfg_", outcome, "_pre6"),
    weight_formula = stats::reformulate(covariates, env = globalenv()),
    method = "glm", estimand = "ATO"
  )
}

weighting_specs <- list(nfg_factor_clean = list(
  rap_tree = make_outcome_weighting_spec("rap_tree", "nfg_factor_clean")
))

make_forest_subsets <- function(split_col, values, prefix) {
  bind_rows(lapply(sort(values), function(value) {
    make_analysis_subset_spec(
      subset_id = paste0(prefix, "_", safe_path_component(value)),
      long_data_source = dir_parquet_long,
      short_data_source = dir_parquet_short,
      data_filter = combine_filters(base_filter, build_equality_filter(split_col, value))
    )
  }))
}

subset_specs <- list(nfg_factor_clean = make_forest_subsets(
  "nfg_factor_clean", "lodgepole_pine", "nfg"
))

calculate_thresholds <- function(spec, data, threshold_by = "universal",
                                 threshold_group = NA_character_,
                                 threshold_subset_id = "all") {
  stopifnot(spec$percentile > 0, spec$percentile < 100,
            spec$threshold_population %in% c("all_units", "fire_only"))
  if (spec$threshold_population == "fire_only") data <- filter(data, fire == 1)
  b <- data[[spec$b_nm]]
  d <- data[[spec$d_nm]]
  if (!is.numeric(b) || !is.numeric(d) || !any(!is.na(b)) || !any(!is.na(d)) ||
      any(is.infinite(b)) || any(is.infinite(d))) {
    stop("Invalid or empty threshold reference: ", spec$group_id, " / ",
         threshold_by, " / ", threshold_group)
  }
  p <- spec$percentile / 100
  b_threshold <- stats::quantile(b, p, na.rm = TRUE, names = FALSE)
  d_threshold <- stats::quantile(d, 1 - p, na.rm = TRUE, names = FALSE)
  tibble::tibble(
    group_id = spec$group_id,
    threshold_scope = spec$threshold_scope,
    threshold_by = threshold_by,
    threshold_group = threshold_group,
    threshold_subset_id = threshold_subset_id,
    threshold_population = spec$threshold_population,
    reference_scope = if (thresholds_use_model_filter) "eligible_units" else "full_short_data",
    percentile = spec$percentile,
    b_nm = spec$b_nm, d_nm = spec$d_nm,
    b_probability = p, d_probability = 1 - p,
    b_threshold = b_threshold, d_threshold = d_threshold,
    n_reference = nrow(data),
    n_b_valid = sum(!is.na(b)), n_d_valid = sum(!is.na(d)),
    n_b_extreme = sum(b >= b_threshold, na.rm = TRUE),
    n_d_extreme = sum(d <= d_threshold, na.rm = TRUE),
    pct_b_extreme = 100 * mean(b >= b_threshold, na.rm = TRUE),
    pct_d_extreme = 100 * mean(d <= d_threshold, na.rm = TRUE)
  )
}

threshold_table <- calculate_thresholds(base_spec, threshold_data)

set_cd_groups <- function(df, group_col, b_nm, d_nm, b_threshold, d_threshold,
                          dummy_cols = c("cd_f", "cd_bf", "cd_df", "cd_bdf"),
                          include_control = FALSE,
                          threshold_by = NULL, threshold_groups = NULL) {
  if (!is.null(threshold_by)) {
    stopifnot(threshold_by %in% names(df),
              length(threshold_groups) == length(b_threshold),
              length(threshold_groups) == length(d_threshold),
              !anyDuplicated(threshold_groups))
    # Each pipeline worker receives a single forest subset. Match once,
    # rather than joining thresholds onto millions of panel rows.
    forest <- unique(as.character(df[[threshold_by]]))
    if (length(forest) != 1L || anyNA(forest)) {
      stop("Expected one forest group in ", threshold_by)
    }
    i <- match(forest, threshold_groups)
    if (is.na(i)) stop("No precomputed threshold for ", threshold_by, " = ", forest)
    b_threshold <- b_threshold[[i]]
    d_threshold <- d_threshold[[i]]
  }
  stopifnot(length(b_threshold) == 1, is.finite(b_threshold),
            length(d_threshold) == 1, is.finite(d_threshold))
  high_b <- df[[b_nm]] >= b_threshold
  high_d <- df[[d_nm]] <= d_threshold  # Lower PDSI/SPEI = more severe drought.
  group <- dplyr::case_when(
    df$fire == 1 & !high_b & !high_d ~ "f",
    df$fire == 1 &  high_b & !high_d ~ "bf",
    df$fire == 1 & !high_b &  high_d ~ "df",
    df$fire == 1 &  high_b &  high_d ~ "bdf",
    include_control & df$fire == 0 ~ "control",
    TRUE ~ NA_character_
  )
  levels <- c("f", "bf", "df", "bdf")
  df[[group_col]] <- droplevels(factor(group, levels = c(levels, "control")))
  stopifnot(length(dummy_cols) == length(levels))
  for (i in seq_along(dummy_cols)) {
    df[[dummy_cols[i]]] <- as.integer(!is.na(group) & group == levels[i])
  }
  df
}

make_fit_specs <- function(spec, weights, split_col) {
  threshold <- filter(threshold_table, group_id == spec$group_id)
  if (spec$threshold_scope == "by_forest") {
    threshold <- filter(threshold, threshold_by == .env$split_col)
    stopifnot(nrow(threshold) == nrow(subset_specs[[split_col]]))
  } else {
    stopifnot(nrow(threshold) == 1L)
  }
  stopifnot(nrow(weights) == 1L)
  
  group_args <- list(b_nm = spec$b_nm, d_nm = spec$d_nm,
                     b_threshold = threshold$b_threshold,
                     d_threshold = threshold$d_threshold,
                     dummy_cols = dummy_cols)
  if (spec$threshold_scope == "by_forest") {
    group_args$threshold_by <- split_col
    group_args$threshold_groups <- threshold$threshold_group
  }
  treatment <- make_treatment_group_spec(
    group_id = spec$group_id, group_col = spec$group_id,
    dummy_cols = dummy_cols, group_fun = set_cd_groups,
    group_args = group_args
  )
  terms <- paste0("sunab(FirstTreat, year, ref.p = ", ref_period,
                  ", no_agg = TRUE):", dummy_cols)
  if (!is.na(spec$tv_drought)) terms <- c(terms, spec$tv_drought)
  formula <- paste0("{outcome} ~ ", paste(terms, collapse = " + "), " | pt_id + year")
  weighting_id <- if (spec$weighted) weights$weighting_id else "unweighted"
  weight_col <- if (spec$weighted) {
    make_weight_col_name(weights$weighting_id, weights$weighting_name)
  } else NA_character_
  tv_id <- if (is.na(spec$tv_drought)) "no_tv" else paste0("tv_", spec$tv_drought)
  model <- make_model_spec(
    model_id = paste("sunab", weighting_id, "6yr", tv_id, sep = "_"),
    formula_template = formula, estimator_type = "sunab", term_pattern = "^year::",
    weights_col = weight_col, feols_args = list(mem.clean = TRUE)
  )
  list(outcome = tibble::tibble(outcome = spec$outcome), treatment = treatment,
       model = model)
}

# Independently computed thresholds and classifications must agree before fit.
stopifnot(identical(old_b_threshold, threshold_table$b_threshold),
          identical(old_d_threshold, threshold_table$d_threshold))
new_groups <- set_cd_groups(lodgepole_units, "cd_group", base_spec$b_nm,
                            base_spec$d_nm, threshold_table$b_threshold,
                            threshold_table$d_threshold, include_control = TRUE) |>
  select(pt_id, cd_group, all_of(dummy_cols))
stopifnot(identical(old_groups$pt_id, new_groups$pt_id),
          identical(as.character(old_groups$cd_group), as.character(new_groups$cd_group)),
          identical(select(old_groups, all_of(dummy_cols)),
                    select(new_groups, all_of(dummy_cols))))
# Preserve each classifier's actual factor level order. WeightIt may differ
# at floating-point precision even though reference level and labels agree.
print(list(old_factor_levels = levels(old_groups$cd_group),
           new_factor_levels = levels(new_groups$cd_group)))
arrow::write_parquet(new_groups, file.path(dir_new, "cd_groups.parquet"))
metadata_dir <- file.path(dir_new, "analysis_design")
dir_ensure_local(metadata_dir)
readr::write_csv(threshold_table, file.path(metadata_dir, "thresholds.csv"))
saveRDS(threshold_table, file.path(metadata_dir, "thresholds.rds"))
# Exercise the production runner's lookup and SI count construction as well.
all_subsets <- subset_specs$nfg_factor_clean |>
  transmute(subset_id, split_col = "nfg_factor_clean", forest_group = "lodgepole_pine")
primary_vcov_id <- if (all_vcov) "conley_75km_5km" else "cluster_pt"
other_vcov <- setdiff(vcov_specs$vcov_id, primary_vcov_id)
vcov_sensitivities <- stats::setNames(other_vcov, if (length(other_vcov)) paste0("se_", other_vcov) else character())
analysis_lookup <- bind_rows(lapply(names(subset_specs), function(split) {
  bind_rows(lapply(names(fit_specs), function(fit_id) {
    spec <- fit_specs[[fit_id]]
    weights <- weighting_specs[[split]][[spec$outcome]]
    objects <- make_fit_specs(spec, weights, split)
    active_weighting_id <- if (spec$weighted) weights$weighting_id else NA_character_
    baseline_covariate <- if (spec$weighted) paste0("gam_", spec$outcome, "_pre6_fit") else NA_character_
    variants <- if (fit_id == "primary") {
      c(primary = primary_vcov_id, vcov_sensitivities)
    } else stats::setNames(primary_vcov_id, fit_id)
    bind_rows(lapply(names(variants), function(analysis_id) {
      # Resolve scalar settings before transmute() creates repeated columns.
      variant_vcov <- unname(variants[[analysis_id]])
      is_independent <- analysis_id == "independence"
      plot_vcov <- if (is_independent) primary_vcov_id else variant_vcov
      comparison <- if (is_independent) "independent_groups" else "full_covariance"
      
      subset_specs[[split]] |>
        transmute(
          subset_id, split_col = .env$split,
          analysis_id = .env$analysis_id, fit_id = .env$fit_id,
          outcome = spec$outcome, group_id = spec$group_id,
          threshold_subset_id = if (spec$threshold_scope == "by_forest") subset_id else "all",
          model_id = objects$model$model_id, vcov_id = .env$variant_vcov,
          weighted = spec$weighted, tv_drought = spec$tv_drought,
          weighting_id = .env$active_weighting_id,
          weighting_baseline_covariate = .env$baseline_covariate,
          event_study_vcov_id = .env$plot_vcov,
          cross_comparison = .env$comparison,
          ref_period = .env$ref_period,
          run_id = paste(subset_id, outcome, group_id, model_id, sep = "__")
        )
    }))
  }))
})) |> left_join(threshold_table, by = c("group_id", "threshold_subset_id"),
                 relationship = "many-to-one")
stopifnot(!anyDuplicated(analysis_lookup[c("run_id", "vcov_id")]),
          all(is.finite(analysis_lookup$b_threshold)),
          all(is.finite(analysis_lookup$d_threshold)))
readr::write_csv(analysis_lookup, file.path(metadata_dir, "analysis_lookup.csv"))
saveRDS(fit_specs, file.path(metadata_dir, "fit_specs.rds"))
# Treatment-group counts for SI ----

# Count unique units in the eligible model population, not the threshold
# reference population. The short data have already been checked for one
# row per pt_id. Use the exact subset filter and the same classifier and
# numeric thresholds used by weighting and estimation.
# These are PRE-estimation counts, before outcome/covariate missingness,
# weighting or fixed-effect sample restrictions. They are not feols N.
cd_levels <- c("f", "bf", "df", "bdf", "control", "unclassified")

# Only classify each distinct treatment definition once per forest subset.
# Outcomes, weighting and covariance-only variants share these counts.
count_specs <- analysis_lookup |>
  distinct(subset_id, split_col, group_id, b_nm, d_nm,
           b_threshold, d_threshold)

cd_counts_by_treatment <- bind_rows(lapply(seq_len(nrow(all_subsets)), function(i) {
  subset <- all_subsets[i, ]
  id <- subset$subset_id[[1]]
  split <- subset$split_col[[1]]
  subset_spec <- subset_specs[[split]] |>
    filter(subset_id == .env$id)
  stopifnot(nrow(subset_spec) == 1L)
  
  # Same eligible population as the pipeline, including unburned controls.
  units <- short_data |>
    filter(!!rlang::f_rhs(subset_spec$data_filter[[1]]))
  treatments <- count_specs |>
    filter(subset_id == .env$id)
  stopifnot(!anyDuplicated(treatments$group_id))
  
  bind_rows(lapply(seq_len(nrow(treatments)), function(j) {
    tr <- treatments[j, ]
    classified <- set_cd_groups(
      df = units, group_col = "cd_group",
      b_nm = tr$b_nm[[1]], d_nm = tr$d_nm[[1]],
      b_threshold = tr$b_threshold[[1]], d_threshold = tr$d_threshold[[1]],
      dummy_cols = dummy_cols, include_control = TRUE
    )
    
    # Keep unclassified burned units visible rather than silently dropping
    # them. Explicit levels also retain groups with zero observations.
    cd_group <- as.character(classified$cd_group)
    cd_group[is.na(cd_group)] <- "unclassified"
    n <- as.integer(table(factor(cd_group, levels = cd_levels)))
    stopifnot(sum(n) == nrow(units),
              n[cd_levels == "control"] == sum(units$fire == 0))
    
    tibble::tibble(
      subset_id = id,
      group_id = tr$group_id[[1]],
      cd_group = cd_levels,
      dummy_group = c(dummy_cols, NA_character_, NA_character_),
      n_units = n,
      n_eligible_units = nrow(units),
      n_fire_units = sum(units$fire == 1),
      pct_units = if (nrow(units) > 0) 100 * n / nrow(units) else NA_real_
    )
  }))
}))

# Expand the counts to every planned covariance variant. Forest subtype is the value of the corresponding split_col.
# Counts repeat intentionally when analyses share a treatment definition.
cd_group_count <- analysis_lookup |>
  select(analysis_id, fit_id, run_id, vcov_id, subset_id, split_col,
         outcome, group_id, model_id, percentile, threshold_population,
         threshold_scope, threshold_by, b_nm, d_nm, b_threshold, d_threshold,
         weighted, weighting_id, weighting_baseline_covariate,
         tv_drought, cross_comparison) |>
  left_join(select(all_subsets, subset_id, subtype = forest_group),
            by = "subset_id", relationship = "many-to-one") |>
  left_join(cd_counts_by_treatment, by = c("subset_id", "group_id"),
            relationship = "many-to-many") |>
  relocate(subtype, .after = split_col) |>
  relocate(cd_group, dummy_group, n_units, n_eligible_units,
           n_fire_units, pct_units, .after = subtype) |>
  arrange(split_col, subtype, match(analysis_id, unique(analysis_lookup$analysis_id)),
          match(cd_group, cd_levels))

stopifnot(
  nrow(cd_group_count) == nrow(analysis_lookup) * length(cd_levels),
  !anyNA(cd_group_count$n_units),
  !anyDuplicated(cd_group_count[c("run_id", "vcov_id", "cd_group")])
)
readr::write_csv(cd_group_count, file.path(metadata_dir, "cd_group_count.csv"))
saveRDS(cd_group_count, file.path(metadata_dir, "cd_group_count.rds"))
rm(short_data, threshold_data, lodgepole_units, old_groups, new_groups)
gc()

message("\n=== NEW RUNNER ===")
set.seed(seed)
new_start <- proc.time()[["elapsed"]]
for (fit_id in names(fit_specs)) {
  spec <- fit_specs[[fit_id]]
  for (split in names(subset_specs)) {
    subsets <- subset_specs[[split]]
    weights <- weighting_specs[[split]][[spec$outcome]]
    objects <- make_fit_specs(spec, weights, split)
    # Guard the matched model specification before fitting.
    stopifnot(identical(objects$model$formula_template, sixyr_model_specs$formula_template),
              identical(all.vars(weights$weight_formula[[1]]),
                        all.vars(nfg_weighting_specs$weight_formula[[1]])))
    new_model_dir <- file.path(dir_new, "tables", "by_run", make_run_stub(
      subsets$subset_id, spec$outcome, spec$group_id, objects$model$model_id))
    if (spec$weighted) {
      new_weight_result <- run_weighting_experiment(
        dataset_spec = dataset_spec, analysis_subset_specs = subsets,
        treatment_group_specs = objects$treatment, weighting_specs = weights,
        dir_out = dir_new, skip_existing = skip_existing,
        verbose_timing = TRUE, .progress = TRUE
      )
      check_results(new_weight_result, "New weighting")
    }
    new_result <- run_experiment(
      dataset_spec = dataset_spec, analysis_subset_specs = subsets,
      outcome_specs = objects$outcome, treatment_group_specs = objects$treatment,
      model_specs = objects$model, vcov_specs = vcov_specs, agg_specs = agg_specs,
      dir_out = dir_new, group_palette = group_palette, ci_level = ci_level,
      run_estimation = TRUE, run_descriptive = run_descriptive,
      descriptive_args = list(treated_year_var = "burn_year", control_year_var = "mock_burn_year"),
      skip_existing = skip_existing, verbose_timing = TRUE, .progress = TRUE
    )
    check_results(new_result, "New estimation")
    check_outputs(dir_new, new_model_dir)
  }
}
new_elapsed <- proc.time()[["elapsed"]] - new_start

# 4. Compare numerical results, ignoring runner-specific IDs and paths ----
# Match by semantic keys rather than assuming table/coef order is the same.
# Compare complete aggregated covariance matrices, not just marginal SEs.
compare_values <- function(label, a, b, tol = tolerance) {
  
  comparison_result <- all.equal(
    a,
    b,
    tolerance = tol,
    check.attributes = FALSE
  )
  
  passed <- isTRUE(comparison_result)
  
  tibble::tibble(
    check = label,
    pass = passed,
    detail = if (passed) {
      "OK"
    } else {
      paste(comparison_result, collapse = "; ")
    }
  )
}
compare_table <- function(label, a, b, keys, values, exact = character()) {
  a <- a |> select(all_of(c(keys, values))) |> arrange(across(all_of(keys)))
  b <- b |> select(all_of(c(keys, values))) |> arrange(across(all_of(keys)))
  stopifnot(!anyDuplicated(a[keys]), !anyDuplicated(b[keys]))
  key_check <- compare_values(paste0(label, ": keys"), as.data.frame(a[keys]),
                              as.data.frame(b[keys]), tol = 0)
  if (!key_check$pass) return(key_check)
  bind_rows(key_check, lapply(values, function(v) compare_values(
    paste0(label, ": ", v), a[[v]], b[[v]], tol = if (v %in% exact) 0 else tolerance)))
}
read_one_weights <- function(dir_out, col) {
  files <- list.files(file.path(dir_out, "weights", "by_run"),
                      pattern = "^weights\\.parquet$", recursive = TRUE, full.names = TRUE)
  stopifnot(length(files) == 1L)
  arrow::read_parquet(files[[1]]) |> transmute(pt_id, weight = .data[[col]])
}
read_pair <- function(file, keys, values, exact = character()) {
  compare_table(file, arrow::read_parquet(file.path(old_model_dir, file)),
                arrow::read_parquet(file.path(new_model_dir, file)), keys, values, exact)
}
checks <- list(
  compare_values("universal numeric thresholds", c(old_b_threshold, old_d_threshold),
                 c(threshold_table$b_threshold, threshold_table$d_threshold), tol = 0),
  tibble::tibble(check = "unit treatment assignments and dummies", pass = TRUE, detail = "Identical labels and dummies; checked before new fit"),
  compare_table("CD group counts", old_counts,
                filter(cd_group_count, analysis_id == "primary") |> mutate(cd_group = factor(cd_group, levels = levels(old_counts$cd_group))),
                "cd_group", "n_units", exact = "n_units"),
  compare_table("unit weights", read_one_weights(dir_old, sixyr_model_specs$weights_col),
                read_one_weights(dir_new, objects$model$weights_col), "pt_id", "weight"),
  read_pair("coef.parquet", c("vcov_id", "term"),
            c("estimate", "std_error", "t_value", "p_value", "ci_lower", "ci_upper")),
  read_pair("dummy_group.parquet", "dummy_group",
            c("n_treated_units", "n_treated_events", "n_control_units", "n_total_units", "n_rows_model_data"),
            exact = c("n_treated_units", "n_treated_events", "n_control_units", "n_total_units", "n_rows_model_data")),
  read_pair("support.parquet", c("dummy_group", "event_time"),
            c("n_ptids", "n_fireids", "n_rows_treated"),
            exact = c("n_ptids", "n_fireids", "n_rows_treated"))
)
for (a in agg_specs) {
  for (v in vcov_specs$vcov_id) {
    filename <- paste0("agg_", a$id, "__", v, ".rds")
    x <- readRDS(file.path(old_model_dir, filename))
    y <- readRDS(file.path(new_model_dir, filename))
    stopifnot(!anyDuplicated(x$groups$key), !anyDuplicated(y$groups$key))
    key_ok <- setequal(x$groups$key, y$groups$key)
    checks <- c(checks, list(tibble::tibble(check = paste0(filename, ": keys"),
                                            pass = key_ok, detail = if (key_ok) "OK" else "Different aggregation keys")))
    if (!key_ok) next
    j <- match(x$groups$key, y$groups$key)
    checks <- c(checks, list(
      compare_values(paste0(filename, ": coefficients"), x$coef, y$coef[j]),
      compare_values(paste0(filename, ": full covariance"), x$vcov, y$vcov[j, j, drop = FALSE])
    ))
  }
}
if (run_descriptive) {
  old_desc <- file.path(dir_old, "descriptive", "by_run", basename(old_model_dir), "event_time_trajectory.parquet")
  new_desc <- file.path(dir_new, "descriptive", "by_run", basename(new_model_dir), "event_time_trajectory.parquet")
  checks <- c(checks, list(compare_table("descriptive trajectories", arrow::read_parquet(old_desc),
                                         arrow::read_parquet(new_desc), c("dummy_group", "series", "event_time"),
                                         c("mean_outcome", "sd_outcome", "n_rows", "n_ptids", "n_fireids"),
                                         exact = c("n_rows", "n_ptids", "n_fireids"))))
}
comparison <- bind_rows(checks)
readr::write_csv(comparison, file.path(dir_test, "comparison.csv"))
readr::write_csv(tibble::tibble(runner = c("old", "new"),
                                elapsed_seconds = c(old_elapsed, new_elapsed)), file.path(dir_test, "timing.csv"))
print(comparison, n = Inf, width = Inf)
if (!all(comparison$pass)) stop("Some equivalence checks failed; see comparison.csv.")
message("All matched numerical checks passed. Results: ", dir_test)














# assess impact of removing early data ----
# earlier models maxed ram at about 85gb; -15 looks like rolling at 75?

min_event_times <- c(-15L, -10L)

# Use the same specifications as the unrestricted new runner
spec <- fit_specs[["primary"]]
split <- "nfg_factor_clean"

subsets <- subset_specs[[split]]
weights <- weighting_specs[[split]][[spec$outcome]]
objects <- make_fit_specs(spec, weights, split)

truncated_results <- list()
truncated_model_dirs <- list()
truncated_timing <- list()

for (min_event_time in min_event_times) {
  
  message("\n=== MINIMUM EVENT TIME: ", min_event_time, " ===")
  
  set.seed(seed)
  gc()
  
  # Restrict early observations for treated units only.
  # Retain the full time series for never-treated controls.
  event_time_filter <- rlang::new_formula(
    NULL,
    rlang::expr(
      fire == 0 |
        (fire == 1 & year - FirstTreat >= !!min_event_time)
    )
  )
  
  # Combine with existing forest type and analysis population filters
  truncated_subsets <- subsets |>
    mutate(
      data_filter = lapply(
        data_filter,
        function(f) combine_filters(f, event_time_filter)
      )
    )
  
  # Give each model a unique ID while retaining the same
  # subset_id, group_id, and weights_col to reuse existing weights.
  truncated_model <- objects$model |>
    mutate(
      model_id = paste0(model_id, "_min", abs(min_event_time))
    )
  
  run_label <- paste0("min", abs(min_event_time))
  
  truncated_model_dirs[[run_label]] <- file.path(
    dir_new,
    "tables",
    "by_run",
    make_run_stub(
      subsets$subset_id,
      spec$outcome,
      spec$group_id,
      truncated_model$model_id
    )
  )
  
  # Run estimation using existing weights
  start_time <- proc.time()[["elapsed"]]
  
  truncated_results[[run_label]] <- run_experiment(
    dataset_spec          = dataset_spec,
    analysis_subset_specs = truncated_subsets,
    outcome_specs         = objects$outcome,
    treatment_group_specs = objects$treatment,
    model_specs           = truncated_model,
    vcov_specs            = vcov_specs,
    agg_specs             = agg_specs,
    dir_out               = dir_new,
    group_palette         = group_palette,
    ci_level              = ci_level,
    run_estimation        = TRUE,
    run_descriptive       = run_descriptive,
    descriptive_args      = list(
      treated_year_var = "burn_year",
      control_year_var = "mock_burn_year"
    ),
    skip_existing         = FALSE,
    verbose_timing        = TRUE,
    .progress             = TRUE
  )
  
  elapsed <- proc.time()[["elapsed"]] - start_time
  
  check_results(
    truncated_results[[run_label]],
    paste("Truncated estimation:", min_event_time)
  )
  
  truncated_timing[[run_label]] <- tibble::tibble(
    min_event_time = min_event_time,
    model_id = truncated_model$model_id,
    elapsed_seconds = elapsed,
    elapsed_minutes = elapsed / 60
  )
  
  gc()
}

# Rebuild consolidated output tables
rebuild_estimation_tables(dir_out = dir_new, write_csv = TRUE)

if (run_descriptive) {
  rebuild_descriptive_tables(dir_out = dir_new, write_csv = TRUE)
}

# Save estimation timings
truncated_timing <- bind_rows(truncated_timing)

readr::write_csv(
  truncated_timing,
  file.path(dir_test, "truncated_timing.csv")
)

print(truncated_timing)




# Compare model sizes ----

model_dirs <- c(
  list(unrestricted = new_model_dir),
  truncated_model_dirs
)

model_size_comparison <- purrr::imap_dfr(
  model_dirs,
  function(path, model_label) {
    
    coefs <- arrow::read_parquet(
      file.path(path, "coef.parquet")
    )
    
    groups <- arrow::read_parquet(
      file.path(path, "dummy_group.parquet")
    )
    
    n_coef <- n_distinct(coefs$term)
    
    tibble::tibble(
      model = model_label,
      n_rows = max(groups$n_rows_model_data),
      n_coefficients = n_coef,
      n_vcov_elements = as.double(n_coef)^2
    )
  }
) |>
  mutate(
    pct_rows_removed = 100 * (
      1 - n_rows / first(n_rows)
    ),
    pct_coef_removed = 100 * (
      1 - n_coefficients / first(n_coefficients)
    ),
    pct_vcov_reduction = 100 * (
      1 - n_vcov_elements / first(n_vcov_elements)
    )
  )

print(model_size_comparison, width = Inf)

readr::write_csv(
  model_size_comparison,
  file.path(dir_test, "truncated_model_size_comparison.csv")
)




# Compare aggregated event-study estimates ----

truncation_comparison <- purrr::imap_dfr(
  model_dirs,
  function(path, model_label) {
    
    arrow::read_parquet(
      file.path(path, "agg_event_study.parquet")
    ) |>
      mutate(
        temporal_spec = model_label
      )
  }
) |>
  mutate(
    temporal_spec = factor(
      temporal_spec,
      levels = c("unrestricted", "min15", "min10"),
      labels = c("Unrestricted", "Minimum -15", "Minimum -10")
    )
  )

ggplot(
  truncation_comparison |>
    filter(vcov_id == "cluster_pt"),
  aes(
    x = event_time,
    y = estimate,
    color = temporal_spec
  )
) +
  geom_hline(yintercept = 0, color = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_line() +
  geom_point(size = 1.5) +
  facet_wrap(~ dummy_group) +
  scale_color_manual(
    values = c("black", "#0072B2", "#D55E00")
  ) +
  labs(
    x = "Years relative to fire",
    y = "Estimated treatment effect",
    color = "Temporal restriction",
    title = "Lodgepole pine group"
  ) +
  theme_bw() +
  theme(legend.position = "bottom")

ggsave(file.path(dir_test, "truncated_model_result_comparison.png"),
       units = "px",
       width = 2000,
       height = 2000)


# Compare coefficients and standard errors across temporal specifications ----

vcov_to_compare <- "cluster_pt"

coef_comparison <- purrr::imap_dfr(
  model_dirs,
  function(path, model_label) {
    
    obj <- readRDS(
      file.path(
        path,
        paste0("agg_event_study__", vcov_to_compare, ".rds")
      )
    )
    
    obj$groups |>
      transmute(
        dummy_group,
        event_time,
        model = model_label,
        estimate = as.numeric(obj$coef),
        se = sqrt(diag(obj$vcov))
      )
  }
) |>
  tidyr::pivot_wider(
    id_cols = c(dummy_group, event_time),
    names_from = model,
    values_from = c(estimate, se),
    names_glue = "{model}_{.value}",
    names_vary = "slowest"
  ) |>
  arrange(dummy_group, event_time)

print(coef_comparison, n = Inf, width = Inf)

View(coef_comparison)


coef_comparison_summary <- coef_comparison |>
  filter(event_time >= 0) |>
  mutate(
    # Differences in coefficient estimates
    min15_coef_diff = min15_estimate - unrestricted_estimate,
    min10_coef_diff = min10_estimate - unrestricted_estimate,
    
    # Percentage changes in standard errors
    min15_se_pct_change = 100 * (min15_se / unrestricted_se - 1),
    min10_se_pct_change = 100 * (min10_se / unrestricted_se - 1)
  ) |>
  group_by(dummy_group) |>
  summarise(
    # Mean absolute change in coefficients
    min15_mean_abs_diff = mean(abs(min15_coef_diff), na.rm = TRUE),
    min10_mean_abs_diff = mean(abs(min10_coef_diff), na.rm = TRUE),
    
    # Maximum absolute change in coefficients
    min15_max_abs_diff = max(abs(min15_coef_diff), na.rm = TRUE),
    min10_max_abs_diff = max(abs(min10_coef_diff), na.rm = TRUE),
    
    # Mean percentage change in standard errors
    min15_mean_se_pct = mean(min15_se_pct_change, na.rm = TRUE),
    min10_mean_se_pct = mean(min10_se_pct_change, na.rm = TRUE),
    
    min15_mean_abs_se_diff = mean(
      abs(min15_se - unrestricted_se), na.rm = TRUE
    ),
    min10_mean_abs_se_diff = mean(
      abs(min10_se - unrestricted_se), na.rm = TRUE
    ),
    
    .groups = "drop"
  )

print(coef_comparison_summary, n = Inf, width = Inf)

readr::write_csv(
  coef_comparison_summary,
  file.path(dir_test, "truncated_model_coef_comparison.csv")
)








