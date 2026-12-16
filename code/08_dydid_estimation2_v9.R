# 08_dydid_estimation2_v9.R
# Primary compound-disturbance DiD analysis and targeted sensitivities.
# Uses the existing weighting, estimation, aggregation and inference pipeline.
# The two forest classifications are separate estimation populations. Thresholds
# are precomputed from the short data, either universally or within each forest
# group of the corresponding analysis split. No panel-based quantiles are used.
# No extended (non-fire) treatment definitions are included.

# started 3:17 12/14 on 250gb machine; 'small'; 1:20 analysis set

# 1. Setup and run settings ----

required_pkgs <- c(
  "here", "dplyr", "tidyr", "purrr", "tibble", "stringr", "readr",
  "arrow", "fixest", "WeightIt", "cobalt", "ggplot2", "glue", "rlang",
  "jsonlite"
)
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace,
                                      logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop("Install missing packages before running: ", paste(missing_pkgs, collapse = ", "))
}
library(dplyr)
library(fixest)
library(here)

source(here::here("code", "sunab_aggregate_vcov.R"))
source(here::here("code", "weight_dydid_pipeline_v9.R"))

set.seed(1234)
fixest::setFixest_nthreads(48)

run_name <- "GEE_resilience_v9_operational_ss500_ts50000"
version <- "v9"
cyverse  <- FALSE

if (cyverse) {
  dir_base <- file.path("~/data-store/data/iplant/home/shared/earthlab/macrosystems/tlm", run_name)
  dir_data <- file.path(dir_base, "data", "derived")
  dir_results <- file.path(dir_base, "results", version)
} else {
  dir_data <- here::here("data", "derived", run_name)
  dir_results <- here::here("results-exo", version)
}
dir_parquet_short <- file.path(dir_data, "parquet_short")
dir_parquet_long  <- file.path(dir_data, "parquet_long")
stopifnot(dir.exists(dir_parquet_short), dir.exists(dir_parquet_long))
dir_ensure_local(dir_results)

# Execution controls (do not change the scientific design).
# "all" = both forest classifications; "small" = ordinary detailed groups;
# "large" = large detailed groups + broad types; "broad" / "detailed" also valid.
subset_batch <- "small"
fit_ids_to_run <- NULL      # NULL = all fits; e.g. c("primary", "p80")
subset_ids_to_run <- NULL   # NULL = all subsets in the selected batch
preview_only <- TRUE       # TRUE writes design, thresholds and group counts; no fits
skip_existing <- TRUE
run_descriptive_primary <- TRUE
run_descriptive_sensitivity <- FALSE
rebuild_merged_tables <- FALSE

# Keep the model population filter from the supplied runner.
analysis_portion <- 1:20
min_event_time <- -13L #we find that values of -15 to -10 do not change test results, while reducing computation needs significantly
                        # this selection gives us 7 years of pre-CD time to use for parallel trends, about 1/3 the post-event trend time we analyze
min_nfg_units <- 10000L
large_nfg <- c("fir_spruce_mountain_hemlock", "douglas_fir")
# FALSE: reference population = all units in the full short dataset.
# TRUE: restrict the reference population to the eligible model population
# (before splitting by forest type). Fire-only then means eligible burned units.
thresholds_use_model_filter <- FALSE

# 2. Scientific design ----

# BASE MODEL SPECIFICATION
base_spec <- list(
  outcome = "scitcc_tree",
  percentile = 90,
  threshold_population = "all_units",
  threshold_scope = "universal",  # or "by_forest"
  b_nm = "biotic_normscitcc_sum_n5_to_n1",
  d_nm = "spei1y_annual_sum_n5_to_n1",
  tv_drought = "spei1y_annual",
  weighted = TRUE,
  group_id = "sixyr_spei1y_p90_all"
)

# Only changes from the primary specification are listed here.
# Change group_id whenever the treatment definition/reference population changes.
# Keep it unchanged for alternative outcomes, weights or TV drought inclusion.
# The five covariance/independence variants are defined separately below.
sensitivity_specs <- list(
  outcome_vcf = list(outcome = "vcf_tree"),
  outcome_rap = list(outcome = "rap_tree"),
  p80 = list(percentile = 80, group_id = "sixyr_spei1y_p80_all"),
  #p95 = list(percentile = 95, group_id = "sixyr_spei1y_p95_all"),

  # For each percentile, compare universal vs forest-specific thresholds.
  # Grouping follows the model split: broad forest type or detailed forest type.
  p90_by_forest = list(
    threshold_scope = "by_forest", group_id = "sixyr_spei1y_p90_all_by_forest"
  ),
  p80_by_forest = list(
    percentile = 80, threshold_scope = "by_forest",
    group_id = "sixyr_spei1y_p80_all_by_forest"
  ),
  # p95_by_forest = list(
  #   percentile = 95, threshold_scope = "by_forest",
  #   group_id = "sixyr_spei1y_p95_all_by_forest"
  # ),

  fire_only_thresholds = list(
    threshold_population = "fire_only", group_id = "sixyr_spei1y_p90_fire"
  ),
  unweighted = list(weighted = FALSE),
  drought_spei90d = list(
    d_nm = "spei90d_annual_sum_n5_to_n1", tv_drought = "spei90d_annual",
    group_id = "sixyr_spei90d_p90_all"
  ),
  drought_pdsi = list(
    d_nm = "pdsi_annual_sum_n5_to_n1", tv_drought = "pdsi_annual",
    group_id = "sixyr_pdsi_p90_all"
  ),
  no_tv_drought = list(tv_drought = NA_character_),
  
  #rap-versions
  rap_unweighted = list(outcome = "rap_tree", weighted = FALSE),
  rap_drought_pdsi = list(outcome = "rap_tree", d_nm = "pdsi_annual_sum_n5_to_n1", tv_drought = "pdsi_annual",
                          group_id = "sixyr_pdsi_p90_all"),
  rap_no_tv_drought = list(outcome = "rap_tree", tv_drought = NA_character_),
  rap_p90_by_forest = list(outcome = "rap_tree", threshold_scope = "by_forest", group_id = "sixyr_spei1y_p90_all_by_forest")
  
)

fit_specs <- c(list(primary = base_spec), lapply(sensitivity_specs, function(x) {
  stopifnot(all(names(x) %in% names(base_spec)))
  utils::modifyList(base_spec, x, keep.null = TRUE)
}))

# All treatment definitions use the same four mutually exclusive fire groups.
dummy_cols <- c("cd_f", "cd_bf", "cd_df", "cd_bdf")
group_palette <- c(cd_f = "#E69F00", cd_bf = "#56B4E9",
                   cd_df = "#009E73", cd_bdf = "#CC79A7")
ref_period <- -6L
ci_level <- 0.95

dataset_spec <- make_dataset_spec(
  unit_id = "pt_id", time_var = "year", trt_col = "fire",
  cohort_var = "FirstTreat", event_id = "fireid"
)

# Balance on the pre-disturbance trajectory of the outcome being modeled.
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

# One weighting specification per forest classification and outcome.
weighting_outcomes <- unique(vapply(fit_specs, function(s) s$outcome, character(1)))
weighting_splits <- c("nfg_broad_type", "nfg_factor_clean")
weighting_specs <- stats::setNames(lapply(weighting_splits, function(split) {
  stats::setNames(lapply(weighting_outcomes, function(outcome) {
    make_outcome_weighting_spec(outcome, split)
  }), weighting_outcomes)
}), weighting_splits)

# The primary fit computes all five genuine covariance estimates in one feols
# call. All other fits use only the primary (75 km) covariance estimator.
conley <- function(km) {
  fixest::vcov_conley(lat = "lat", lon = "long", cutoff = km,
                     pixel = 2, distance = "triangular")
}
primary_vcov_id <- "conley_75km_2km"
independent_vcov_id <- "conley_75km_2km_independent_groups"
vcov_specs <- tibble::tibble(
  vcov_id = c(primary_vcov_id, "cluster_h3", "conley_50km_2km",
              "conley_100km_2km", "conley_25km_2km"),
  vcov_label = c("Conley 75 km, 2 km pixel", "Clustered SEs: h3jsr_5",
                 "Conley 50 km, 2 km pixel", "Conley 100 km, 2 km pixel",
                 "Conley 25 km, 2 km pixel"),
  vcov = list(conley(75), stats::as.formula("~ h3jsr_5"), conley(50),
              conley(100), conley(25)),
  vcov_vars = list(c("lat", "long"), "h3jsr_5", c("lat", "long"),
                   c("lat", "long"), c("lat", "long"))
)

# Preserve aggregation IDs, group columns and cohort bins for Script 09.
agg_specs <- list(
  make_agg_spec(
    id = "event_study",
    agg = "(year::-?[0-9]+):cohort::[0-9]+:(cd_.*)",
    group_fun = function(x) {
      x |>
        mutate(event_time = as.integer(stringr::str_extract(group_1, "-?[0-9]+")),
               dummy_group = group_2) |>
        select(term, event_time, dummy_group)
    },
    label = "Cohort-averaged event study by dummy group"
  ),
  make_agg_spec(
    id = "cohort_early_late",
    agg = "(year::-?[0-9]+):cohort::([0-9]+):(cd_.*)",
    group_fun = function(x) {
      x |>
        mutate(event_time = as.integer(stringr::str_extract(group_1, "-?[0-9]+")),
               cohort = as.integer(group_2), dummy_group = group_3,
               cohort_bin = case_when(
                 cohort >= 2002 & cohort <= 2013 ~ "early",
                 cohort >= 2014 & cohort <= 2025 ~ "late",
                 TRUE ~ NA_character_
               )) |>
        filter(!is.na(cohort_bin)) |>
        select(term, event_time, cohort_bin, dummy_group)
    },
    label = "Event study by cohort bin (early 2002-2013 / late 2014-2025)"
  )
)

# 3. Load unit-level threshold reference data ----

# Only load the unit-level columns needed for thresholds and subset discovery.
stressor_cols <- unique(unlist(lapply(fit_specs, function(s) c(s$b_nm, s$d_nm))))
short_cols <- unique(c("pt_id", "fire", "analysis_subset", "nfg_broad_type",
                       "nfg_factor_clean", stressor_cols))
short_data <- arrow::open_dataset(dir_parquet_short) |>
  select(all_of(short_cols)) |>
  collect()
stopifnot(nrow(short_data) > 0, !anyNA(short_data$pt_id),
          !anyDuplicated(short_data$pt_id), all(short_data$fire %in% c(0, 1)))

# Bake the selection values into the formula so Arrow can evaluate it even
# inside the existing worker's environment.
base_filter <- rlang::new_formula(NULL, rlang::expr(
  fire == 0 | (fire == 1 & analysis_subset %in% !!analysis_portion)
))
threshold_data <- if (thresholds_use_model_filter) {
  short_data |> filter(!!rlang::f_rhs(base_filter))
} else short_data

# 4. Forest-specific model populations ----

# The original minimum size rule applies to detailed forest groups, using
# the full short data (one row per unit). Broad types have no minimum here.
nfg_values <- short_data |>
  filter(!is.na(nfg_factor_clean)) |>
  count(nfg_factor_clean, name = "n_units") |>
  filter(n_units >= min_nfg_units) |>
  pull(nfg_factor_clean) |> as.character()
broad_values <- sort(unique(as.character(stats::na.omit(short_data$nfg_broad_type))))
stopifnot(length(nfg_values) > 0, length(broad_values) > 0)

# Build both sets once, rather than rescanning the entire long dataset for
# every sensitivity. The short dataset is the source of forest group values.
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
forest_values <- list(
  nfg_broad_type = sort(broad_values),
  nfg_factor_clean = sort(nfg_values)
)
subset_specs <- list(
  nfg_broad_type = make_forest_subsets("nfg_broad_type", forest_values$nfg_broad_type, "broad"),
  nfg_factor_clean = make_forest_subsets("nfg_factor_clean", forest_values$nfg_factor_clean, "nfg")
)
large_ids <- paste0("nfg_", safe_path_component(large_nfg))
all_subsets <- bind_rows(lapply(names(subset_specs), function(split) {
  subset_specs[[split]] |> transmute(subset_id, split_col = split,
                                     forest_group = forest_values[[split]])
}))
stopifnot(!anyDuplicated(all_subsets$subset_id))

# 5. Precompute universal and forest-specific thresholds ----

# One row per universal definition, or one row per modeled forest group
# for a forest-specific definition. Keep sample sizes and realized tail
# proportions (ties at a threshold are included) for SI reporting.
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

# Check that a reused treatment ID really refers to the same definition.
treatment_fields <- c("group_id", "percentile", "threshold_population",
                      "threshold_scope", "b_nm", "d_nm")
treatment_specs <- lapply(fit_specs, function(s) s[treatment_fields])
for (s in treatment_specs) {
  same_id <- Filter(function(x) x$group_id == s$group_id, treatment_specs)
  stopifnot(all(vapply(same_id, function(x) identical(x, s), logical(1))))
}
unique_treatments <- treatment_specs[!duplicated(vapply(treatment_specs, `[[`, "", "group_id"))]
# Universal thresholds use the entire chosen reference population. Grouped
# thresholds use that SAME population, restricted to the matching forest type.
# Do not calculate universal thresholds from a forest-specific model subset.
threshold_table <- bind_rows(lapply(unique_treatments, function(spec) {
  if (spec$threshold_scope == "universal") {
    return(calculate_thresholds(spec, threshold_data))
  }
  stopifnot(spec$threshold_scope == "by_forest")
  bind_rows(lapply(seq_len(nrow(all_subsets)), function(i) {
    split <- all_subsets$split_col[[i]]
    forest <- all_subsets$forest_group[[i]]
    reference <- threshold_data |>
      filter(as.character(.data[[split]]) == forest)
    calculate_thresholds(
      spec, reference, threshold_by = split, threshold_group = forest,
      threshold_subset_id = all_subsets$subset_id[[i]]
    )
  }))
}))
stopifnot(!anyDuplicated(threshold_table[c("group_id", "threshold_subset_id")]))

# 6. Translate scientific specifications to the existing pipeline interface ----

# Fixed numeric thresholds are passed to all three workers. For a grouped
# definition, select the precomputed thresholds for the worker's forest subset.
# No quantiles are recalculated on the long panel.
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

# 7. Analysis lookup and reproducibility records ----

# Thirteen fitted models per forest subset; five additional inference variants.
# These IDs map directly to the existing output tables, including vcov_id.
vcov_sensitivities <- c(
  independence = independent_vcov_id,
  se_h3 = "cluster_h3", se_conley50 = "conley_50km_2km",
  se_conley100 = "conley_100km_2km", se_conley25 = "conley_25km_2km"
)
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

# Prevent accidental reuse of results with changed specifications under the
# same IDs. This lightweight check is not a data/code fingerprint: change
# version if the data, helpers or scientific design change.
metadata_dir <- file.path(dir_results, "analysis_design")
dir_ensure_local(metadata_dir)
design <- list(
  run_name = run_name,
  analysis_portion = analysis_portion,
  min_event_time = min_event_time,
  min_nfg_units = min_nfg_units,
  fit_specs = fit_specs,
  lookup = analysis_lookup,
  ci_level = ci_level,
  weighting_formulas = lapply(weighting_specs, function(by_outcome) {
    lapply(by_outcome, function(x) {
      list(
        id = x$weighting_id,
        method = x$method,
        estimand = x$estimand,
        formula = paste(deparse(x$weight_formula[[1]]), collapse = " ")
      )
    })
  })
)



# Protect existing analyses while permitting additive changes ----

design_file <- file.path(metadata_dir, "analysis_design.rds")


# Check that all existing named specifications are unchanged.
# New named specifications are allowed.

check_additive_list <- function(old, new, label) {
  
  removed <- setdiff(names(old), names(new))
  
  if (length(removed) > 0) {
    stop(
      label, ": existing specifications removed: ",
      paste(removed, collapse = ", ")
    )
  }
  
  for (nm in names(old)) {
    if (!identical(old[[nm]], new[[nm]])) {
      stop(
        label, ": existing specification changed: ", nm,
        ". Use a new results version."
      )
    }
  }
  
  invisible(TRUE)
}


# Compare previous and proposed analysis designs.

check_additive_design <- function(old, new) {
  
  # These components are allowed to grow.
  extensible_fields <- c(
    "fit_specs",
    "lookup",
    "weighting_formulas"
  )
  
  # Require the same overall metadata structure.
  if (!setequal(names(old), names(new))) {
    stop("Analysis design metadata structure changed.")
  }
  
  # All other design settings must remain identical.
  fixed_fields <- setdiff(names(old), extensible_fields)
  
  for (nm in fixed_fields) {
    if (!identical(old[[nm]], new[[nm]])) {
      stop(
        "Existing design setting changed: ", nm,
        ". Use a new results version."
      )
    }
  }
  
  
  # 1. Existing scientific fit specifications must be unchanged.
  
  check_additive_list(
    old = old$fit_specs,
    new = new$fit_specs,
    label = "Fit specifications"
  )
  
  
  # 2. Existing weighting specifications must be unchanged.
  # New outcome-specific weighting specifications are allowed.
  
  removed_splits <- setdiff(
    names(old$weighting_formulas),
    names(new$weighting_formulas)
  )
  
  if (length(removed_splits) > 0) {
    stop("Existing weighting splits removed.")
  }
  
  for (split in names(old$weighting_formulas)) {
    
    check_additive_list(
      old = old$weighting_formulas[[split]],
      new = new$weighting_formulas[[split]],
      label = paste("Weighting specifications:", split)
    )
    
  }
  
  
  # 3. Existing analysis lookup rows must be unchanged.
  # Match by run_id and vcov_id rather than row position.
  
  old_lookup <- old$lookup
  new_lookup <- new$lookup
  
  if (!identical(names(old_lookup), names(new_lookup))) {
    stop("Analysis lookup columns changed.")
  }
  
  old_keys <- paste(
    old_lookup$run_id,
    old_lookup$vcov_id,
    sep = "__"
  )
  
  new_keys <- paste(
    new_lookup$run_id,
    new_lookup$vcov_id,
    sep = "__"
  )
  
  if (anyDuplicated(old_keys) || anyDuplicated(new_keys)) {
    stop("Duplicated analysis lookup keys.")
  }
  
  matched_rows <- match(old_keys, new_keys)
  
  if (anyNA(matched_rows)) {
    stop(
      "Existing analyses removed: ",
      paste(old_keys[is.na(matched_rows)], collapse = ", ")
    )
  }
  
  # Align the new lookup to the original lookup order.
  # This permits new rows to be inserted anywhere.
  
  new_existing <- new_lookup[matched_rows, , drop = FALSE]
  
  if (!identical(as.list(old_lookup), as.list(new_existing))) {
    
    changed_cols <- names(old_lookup)[
      !vapply(
        names(old_lookup),
        function(nm) {
          identical(
            old_lookup[[nm]],
            new_existing[[nm]]
          )
        },
        logical(1)
      )
    ]
    
    stop(
      "Existing analysis lookup values changed in: ",
      paste(changed_cols, collapse = ", "),
      ". Use a new results version."
    )
  }
  
  
  # 4. Identify newly added analyses.
  
  added_lookup <- new_lookup[
    !new_keys %in% old_keys, ,
    drop = FALSE
  ]
  
  # Prevent adding new covariance estimators to existing model IDs.
  # These require special handling because cached model runs
  # would otherwise be skipped.
  
  reused_run_ids <- intersect(
    added_lookup$run_id,
    old_lookup$run_id
  )
  
  if (length(reused_run_ids) > 0) {
    stop(
      "New analyses reuse existing model run IDs. ",
      "Adding covariance estimators to cached models ",
      "requires a separate refit strategy."
    )
  }
  
  
  # 5. Report additive changes.
  
  added_fits <- setdiff(
    names(new$fit_specs),
    names(old$fit_specs)
  )
  
  message("Existing analysis design is compatible.")
  message("New fit specifications: ", length(added_fits))
  message("New model runs: ", n_distinct(added_lookup$run_id))
  message("New analysis variants: ", nrow(added_lookup))
  
  if (length(added_fits) > 0) {
    message(
      "Added fit IDs: ",
      paste(added_fits, collapse = ", ")
    )
  }
  
  invisible(TRUE)
}


# Check against saved analysis design ----

if (file.exists(design_file)) {
  
  old_design <- readRDS(design_file)
  
  if (identical(old_design, design)) {
    
    message("Analysis design unchanged.")
    
  } else {
    
    # Stop if any previous specification has changed.
    check_additive_design(old_design, design)
    
    # Archive the previous design before updating it.
    archive_dir <- file.path(metadata_dir, "design_history")
    dir_ensure_local(archive_dir)
    
    archive_file <- tempfile(
      pattern = paste0(
        "analysis_design_",
        format(Sys.time(), "%Y%m%d_%H%M%S"),
        "_"
      ),
      tmpdir = archive_dir,
      fileext = ".rds"
    )
    
    if (!file.copy(design_file, archive_file)) {
      stop("Could not archive previous analysis design.")
    }
    
    # Write and replace the design record.
    tmp_design_file <- tempfile(
      pattern = "analysis_design_",
      tmpdir = metadata_dir,
      fileext = ".rds"
    )
    
    saveRDS(design, tmp_design_file)
    
    if (!file.rename(tmp_design_file, design_file)) {
      stop(
        "Could not replace analysis design. ",
        "Previous design archived at: ", archive_file
      )
    }
    
    message("Expanded analysis design saved.")
    message("Previous design archived at: ", archive_file)
    
  }
  
} else {
  
  # Retain protection against undocumented existing results.
  if (any(dir.exists(file.path(
    dir_results,
    c("weights/by_run", "tables/by_run")
  )))) {
    stop(
      "Existing pipeline outputs without a matching design record. ",
      "Use a fresh results version."
    )
  }
  
  saveRDS(design, design_file)
  
}


readr::write_csv(threshold_table, file.path(metadata_dir, "thresholds.csv"))
saveRDS(threshold_table, file.path(metadata_dir, "thresholds.rds"))
readr::write_csv(analysis_lookup, file.path(metadata_dir, "analysis_lookup.csv"))
saveRDS(fit_specs, file.path(metadata_dir, "fit_specs.rds"))
print(threshold_table |> select(group_id, threshold_by, threshold_group,
                                percentile, b_threshold, d_threshold, n_reference),
      n = 30, width = Inf)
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

# Expand the counts to EVERY planned analysis, including the five inference-
# only variants. Forest subtype is the value of the corresponding split_col.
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
message("Saved pre-estimation CD group counts: ", nrow(cd_group_count), " rows")

rm(short_data, threshold_data)
gc()

# 8. Select and preview runs ----

stopifnot(subset_batch %in% c("all", "small", "large", "broad", "detailed"))
selected_subsets <- all_subsets |>
  filter(switch(subset_batch,
    all = TRUE,
    small = split_col == "nfg_factor_clean" & !subset_id %in% large_ids,
    large = split_col == "nfg_broad_type" | subset_id %in% large_ids,
    broad = split_col == "nfg_broad_type",
    detailed = split_col == "nfg_factor_clean"
  ))
if (!is.null(subset_ids_to_run)) {
  stopifnot(all(subset_ids_to_run %in% selected_subsets$subset_id))
  selected_subsets <- filter(selected_subsets, subset_id %in% subset_ids_to_run)
}
if (is.null(fit_ids_to_run)) fit_ids_to_run <- names(fit_specs)
stopifnot(all(fit_ids_to_run %in% names(fit_specs)),
          !anyDuplicated(fit_ids_to_run), nrow(selected_subsets) > 0,
          length(fit_ids_to_run) > 0)
planned <- analysis_lookup |>
  filter(fit_id %in% fit_ids_to_run, subset_id %in% selected_subsets$subset_id)
message("Planned model fits (including any cached fits): ", n_distinct(planned$run_id))
message("Planned analysis/covariance variants: ", nrow(planned))
print(planned |> distinct(fit_id, subset_id, outcome, group_id, model_id,
                          threshold_by, b_threshold, d_threshold), n = Inf)

# Confirm that all required columns exist before launching expensive models.
short_names <- names(arrow::open_dataset(dir_parquet_short))
long_names <- names(arrow::open_dataset(dir_parquet_long))
for (split in unique(selected_subsets$split_col)) {
  for (fit_id in fit_ids_to_run) {
    spec <- fit_specs[[fit_id]]
    weights <- weighting_specs[[split]][[spec$outcome]]
    required_short <- c(short_cols,
                        if (spec$weighted) all.vars(weights$weight_formula[[1]]))
    required_long <- c("pt_id", "year", "FirstTreat", "fire", "fireid", "analysis_subset",
                       split, spec$outcome, spec$b_nm, spec$d_nm,
                       if (!is.na(spec$tv_drought)) spec$tv_drought,
                       "lat", "long", if (fit_id == "primary") "h3jsr_5",
                       if (run_descriptive_primary && fit_id == "primary" ||
                           run_descriptive_sensitivity && fit_id != "primary") c("burn_year", "mock_burn_year"))
    missing_short <- setdiff(required_short, short_names)
    missing_long <- setdiff(required_long, long_names)
    if (length(missing_short)) {
      stop(fit_id, " / ", split, ": missing short-data columns: ",
           paste(missing_short, collapse = ", "))
    }
    if (length(missing_long)) {
      stop(fit_id, " / ", split, ": missing long-data columns: ",
           paste(missing_long, collapse = ", "))
    }
  }
}

# 9. Independence sensitivity (post-estimation; no refit) ----

# Make a block-diagonal covariance matrix: assume DIFFERENT treatment groups
# are independent, but retain all within-group covariance across event years.
# Save an additional inference-only vcov ID and register it in run_spec.rds.
# Script 09 will discover it and run exactly its existing inference functions.
# No marginal coefficient/SE tables are duplicated; use the 75 km primary
# vcov_id when plotting event studies for this sensitivity.
add_independence_sensitivity <- function(run_dir) {
  spec_file <- file.path(run_dir, "run_spec.rds")
  run_spec <- readRDS(spec_file)
  for (agg in run_spec$agg_specs) {
    source_file <- file.path(run_dir, paste0("agg_", agg$id, "__", primary_vcov_id, ".rds"))
    obj <- readRDS(source_file)
    group <- obj$groups$dummy_group
    stopifnot(length(group) == length(obj$coef), !anyNA(group),
              identical(dim(obj$vcov), c(length(group), length(group))))
    obj$vcov[outer(group, group, FUN = "!=")] <- 0
    saveRDS(obj, file.path(run_dir, paste0("agg_", agg$id, "__", independent_vcov_id, ".rds")))
  }
  alias <- run_spec$vcov_specs |> filter(vcov_id == primary_vcov_id)
  stopifnot(nrow(alias) == 1)
  alias$vcov_id <- independent_vcov_id
  alias$vcov_label <- "Conley 75 km, 2 km pixel; cross-group independence (inference only)"
  # This is NOT another fixest covariance estimator; NULL marks derived inference.
  alias$vcov <- list(NULL)
  run_spec$vcov_specs <- bind_rows(
    filter(run_spec$vcov_specs, vcov_id != independent_vcov_id), alias
  )
  # Replace the completion sentinel only after writing both derived objects.
  tmp <- tempfile("run_spec_", tmpdir = run_dir)
  saveRDS(run_spec, tmp)
  if (!file.rename(tmp, spec_file)) {
    unlink(tmp)
    stop("Could not update inference metadata: ", spec_file)
  }
}

# The original pipeline may write its completion sentinel after a failed
# covariance/aggregation. Check expected outputs, without changing the worker.
missing_run_outputs <- function(run_dir, active_vcov) {
  expected <- c("run_spec.rds", "coef.parquet", "registry.parquet",
                "dummy_group.parquet", "support.parquet")
  for (agg in agg_specs) {
    expected <- c(expected, paste0("agg_", agg$id, ".parquet"),
                  paste0("agg_", agg$id, "__", active_vcov$vcov_id, ".rds"))
  }
  expected[!file.exists(file.path(run_dir, expected))]
}

# 10. Execute with the existing pipeline ----

if (!preview_only) {
  for (fit_id in fit_ids_to_run) {
    spec <- fit_specs[[fit_id]]
    for (split in names(subset_specs)) {
      subsets <- subset_specs[[split]] |>
        filter(subset_id %in% selected_subsets$subset_id)
      if (nrow(subsets) == 0) next
      message("\n--- ", fit_id, " | ", split, " ---")
      weights <- weighting_specs[[split]][[spec$outcome]]
      objects <- make_fit_specs(spec, weights, split)
      active_vcov <- if (fit_id == "primary") vcov_specs else {
        filter(vcov_specs, vcov_id == primary_vcov_id)
      }

      run_dirs <- file.path(dir_results, "tables", "by_run", vapply(
        subsets$subset_id, function(id) make_run_stub(
          id, spec$outcome, spec$group_id, objects$model$model_id), character(1)
      ))
      if (skip_existing) {
        for (run_dir in run_dirs) {
          if (file.exists(file.path(run_dir, "run_spec.rds")) &&
              length(missing_run_outputs(run_dir, active_vcov))) {
            stop("Incomplete cached run: ", run_dir,
                 ". Archive that run directory and rerun the affected subset/fit.")
          }
        }
      }

      if (spec$weighted) {
        weighting_result <- run_weighting_experiment(
          dataset_spec = dataset_spec,
          analysis_subset_specs = subsets,
          treatment_group_specs = objects$treatment,
          weighting_specs = weights,
          dir_out = dir_results, skip_existing = skip_existing,
          verbose_timing = TRUE, .progress = TRUE
        )
        if (any(vapply(weighting_result$run_results, function(x) !is.null(x$error), logical(1)))) {
          stop("Weighting failed for ", fit_id, " / ", split, ". See pipeline messages; rerun after fixing.")
        }
      }
      
      # Restrict the long dataset to the desired event-time window.
      # Retain the complete time series for never-treated controls.
      event_time_filter <- rlang::new_formula(
        NULL,
        rlang::expr(
          fire == 0 |
            (fire == 1 & year - FirstTreat >= !!min_event_time)
        )
      )
      
      estimation_subsets <- subsets |>
        mutate(
          data_filter = lapply(
            data_filter,
            function(f) combine_filters(f, event_time_filter)
          )
        )

      result <- run_experiment(
        dataset_spec = dataset_spec,
        analysis_subset_specs = estimation_subsets,
        outcome_specs = objects$outcome,
        treatment_group_specs = objects$treatment,
        model_specs = objects$model,
        vcov_specs = active_vcov, agg_specs = agg_specs,
        dir_out = dir_results, group_palette = group_palette, ci_level = ci_level,
        run_estimation = TRUE,
        run_descriptive = if (fit_id == "primary") run_descriptive_primary else run_descriptive_sensitivity,
        descriptive_args = list(treated_year_var = "burn_year", control_year_var = "mock_burn_year"),
        skip_existing = skip_existing, verbose_timing = TRUE, .progress = TRUE
      )
      # Keep successful runs usable and identify incomplete runs immediately.
      for (run_dir in run_dirs) {
        missing <- missing_run_outputs(run_dir, active_vcov)
        if (length(missing)) {
          warning("Incomplete run: ", run_dir, "; missing: ", paste(missing, collapse = ", "))
          next
        }
        if (fit_id == "primary") add_independence_sensitivity(run_dir)
      }
      rm(result)
      gc()
    }
  }

  if (rebuild_merged_tables) {
    # 11. Rebuild the usual merged tables ----
    if (length(list.files(file.path(dir_results, "weights", "by_run"),
                          "^registry\\.parquet$", recursive = TRUE))) {
      rebuild_weighting_tables(dir_out = dir_results, write_csv = TRUE)
    }
    if (length(list.files(file.path(dir_results, "tables", "by_run"),
                          "^run_spec\\.rds$", recursive = TRUE))) {
      rebuild_estimation_tables(dir_out = dir_results, write_csv = TRUE)
    }
    if (length(list.files(file.path(dir_results, "descriptive", "by_run"),
                          "^registry\\.parquet$", recursive = TRUE))) {
      rebuild_descriptive_tables(dir_out = dir_results, write_csv = TRUE)
    }
    # Do not rewrite registry paths while more fits are pending. If needed,
    # call relativize_result_paths() only when preparing a copy for transfer.
    message("Finished selected runs. Review pipeline warnings before inference.")
    message("Next: point Script 09 at ", dir_results,
            " and source weight_dydid_pipeline_v9.R; inference methods are unchanged.")
  }
}




