# This script performs the analysis on the simulation output
library(tidyverse)
# analysis helper function ----
get_performance <- function(
  results,
  aspect_var = NULL
) {
  # custom regex for this simulation study (indicates structure of the variable
  # names in the results data frame)
  custom_regex <- paste0(
    "^",
    "(phi|zeta)",
    "\\d{1,2}_",
    "k\\d{1}",
    "_",
    "(est|pop|se)"
  )

  ## reorganize results data frame ----
  long_results <- results |>
    # bring results in long format: 1 row per parameter (e.g., phi11), group,
    # and stat (est(imate), pop(ulation) value, or se (standard error))
    pivot_longer(
      cols = matches(custom_regex),
      names_to = c("parameter", "cluster", "stat"),
      names_sep = "_"
    ) |>
    # and then back into wide format with est, pop, and se in different columns
    pivot_wider(names_from = stat, values_from = value) |>
    mutate(param_id = paste(parameter, cluster, sep = "_"))

  ## compute bias per parameter ----
  # Compute bias, its Monte Carlo standard error, and a 99% CI
  bias <- long_results |>
    filter(!is.na(est), !is.na(pop)) |>
    mutate(difference = est - pop) |>
    group_by(across(all_of(aspect_var)), param_id) |>
    summarize(
      n_iterations = n(),
      bias_estimate = mean(difference),
      sd_difference = sd(difference),
      .groups = "drop"
    ) |>
    mutate(
      bias_MCSE = sd_difference / sqrt(n_iterations),
      bias_ci_lower = bias_estimate -
        qt(0.995, df = pmax(n_iterations - 1L, 1L)) * bias_MCSE,
      bias_ci_upper = bias_estimate +
        qt(0.995, df = pmax(n_iterations - 1L, 1L)) * bias_MCSE
    ) |>
    select(-sd_difference, -n_iterations) |>
    pivot_wider(
      names_from = param_id,
      values_from = c(bias_estimate, bias_MCSE, bias_ci_lower, bias_ci_upper),
      names_glue = "{.value}_{param_id}"
    )

  ## compute Relative % error in ModSE per parameter ----
  # following Morris et al. (2019), Table 6
  se_recovery <- long_results |>
    filter(!is.na(est), !is.na(se)) |>
    group_by(across(all_of(aspect_var)), param_id) |>
    summarize(
      n_iterations = n(),
      EmpSE = sd(est),
      ModSE = sqrt(mean(se^2)),
      var_of_var = var(se^2),
      .groups = "drop"
    ) |>
    mutate(
      relpcte_estimate = 100 * (ModSE / EmpSE - 1),
      relpcte_MCSE = 100 *
        (ModSE / EmpSE) *
        sqrt(
          var_of_var /
            (4 * n_iterations * ModSE^4) +
            1 / (2 * (n_iterations - 1))
        ),
      relpcte_ci_lower = relpcte_estimate -
        qt(0.995, df = pmax(n_iterations - 1L, 1L)) * relpcte_MCSE,
      relpcte_ci_upper = relpcte_estimate +
        qt(0.995, df = pmax(n_iterations - 1L, 1L)) * relpcte_MCSE
    ) |>
    select(-n_iterations, -EmpSE, -ModSE, -var_of_var) |>
    pivot_wider(
      names_from = param_id,
      values_from = c(
        relpcte_estimate,
        relpcte_MCSE,
        relpcte_ci_lower,
        relpcte_ci_upper
      ),
      names_glue = "{.value}_{param_id}"
    )

  ## compute ARI,  and computation time ----
  outcomes <- results |>
    group_by(across(all_of(aspect_var))) |>
    summarize(
      mean_ARI = mean(ARI),
      mean_comptime = mean(duration / 3600),
      .groups = "drop"
    )

  # combine
  if (is.null(aspect_var)) {
    outcomes <- bind_cols(bias, se_recovery, outcomes)
  } else {
    outcomes <- bias |>
      full_join(se_recovery, by = aspect_var) |>
      full_join(outcomes, by = aspect_var)
  }

  # add "aspect" and "level" columns
  if (is.null(aspect_var)) {
    outcomes <- outcomes |>
      mutate(aspect = "overall", level = NA_character_, .before = everything())
  } else {
    outcomes <- outcomes |>
      mutate(
        # paste the variable names together, e.g. "n_factors:n_obs"
        aspect = paste(aspect_var, collapse = ":"),
        # paste the corresponding values together, e.g. "2:56"
        level = paste(!!!syms(aspect_var), sep = ":"),
        .before = everything()
      ) |>
      # drop the original individual aspect columns (now redundant)
      select(-all_of(aspect_var)) |>
      mutate(level = as.character(level))
  }

  # reorder columns: group all metrics per parameter together
  # get all param_ids from the column names (using bias_ prefix as reference)
  param_ids <- unique(long_results$param_id)

  param_col_order <- purrr::map(param_ids, function(pid) {
    c(
      paste0("bias_estimate_", pid),
      paste0("bias_MCSE_", pid),
      paste0("bias_ci_lower_", pid),
      paste0("bias_ci_upper_", pid),
      paste0("relpcte_estimate_", pid),
      paste0("relpcte_MCSE_", pid),
      paste0("relpcte_ci_lower_", pid),
      paste0("relpcte_ci_upper_", pid)
    )
  }) |>
    purrr::list_c()

  # reorder: bookkeeping columns first, then parameter columns, then other
  # outcomes
  outcomes <- outcomes |>
    select(
      any_of(c("aspect", "level")),
      # bookkeeping
      any_of(param_col_order),
      # parameter metrics, grouped by param_id
      everything()
      # remaining cols (mean_ARI etc.)
    )
  return(outcomes)
}

# Three-Step Estimation ----
##  read data and sort by iteration ----
results_threestep <- read_csv("output_sim_threestep.csv") |>
  arrange(iteration)

# names of the condition columns
cond_cols <- c("n_factors", "n_clusters", "n_obs")

## errors and warnings ----
# display number of warnings and errors in each step
results_threestep |>
  summarize(across(step1_warning:step3_error, ~ sum(.x)))
# 661 warnings/errors in step3
unique(results_threestep$step3_warning_text)
# --> warnings refer to non-zero status codes.
# These may have occured during the EM Algorithm, not in the final model.
# Below, we check how many final models have non-zero status codes.

## estimation problems ----
# check status codes of the final model:
table(results_threestep$status_k1)
table(results_threestep$status_k2)
table(results_threestep$status_k3)
table(results_threestep$status_k4)
# some status codes 6 and 10 status code 6: "The model does not satisfy the
# first-order optimality conditions to the required accuracy, and no improved
# point for the merit function could be found during the final linesearch"
# status code 10: Starting values were infeasible. Modify the start values for
# one or more parameters. For instance, set means to their measured value, or
# set variances and covariances to plausible values see ?OpenMx::as.statusCode

# flag data sets with estimation issues
# --> non-zero status codes, missing parameters, or unusually large standard errors
results_threestep <- results_threestep |>
  mutate(
    bad_status = if_any(
      c(status_k1, status_k2),
      ~ !is.na(.x) & .x != 0
    ) |
      (n_clusters == 4 &
        if_any(
          c(status_k3, status_k4),
          ~ !is.na(.x) & .x != 0
        )),

    missing_est = !(if_all(
      matches("^(phi|zeta)[12][12]_k[12]_est$"),
      ~ !is.na(.x)
    ) &
      (n_clusters == 2 |
        if_all(
          matches("^(phi|zeta)[12][12]_k[34]_est$"),
          ~ !is.na(.x)
        )) &
      (n_factors == 2 |
        if_all(
          matches("^(phi|zeta)([34][1-4]|[1-4][34])_k[12]_est$"),
          ~ !is.na(.x)
        )) &
      (n_factors == 2 |
        n_clusters == 2 |
        if_all(
          matches("^(phi|zeta)([34][1-4]|[1-4][34])_k[34]_est$"),
          ~ !is.na(.x)
        ))),

    missing_se = !(if_all(
      matches("^(phi|zeta)[12][12]_k[12]_se$"),
      ~ !is.na(.x)
    ) &
      (n_clusters == 2 |
        if_all(
          matches("^(phi|zeta)[12][12]_k[34]_se$"),
          ~ !is.na(.x)
        )) &
      (n_factors == 2 |
        if_all(
          matches("^(phi|zeta)([34][1-4]|[1-4][34])_k[12]_se$"),
          ~ !is.na(.x)
        )) &
      (n_factors == 2 |
        n_clusters == 2 |
        if_all(
          matches("^(phi|zeta)([34][1-4]|[1-4][34])_k[34]_se$"),
          ~ !is.na(.x)
        ))),

    large_se = if_any(
      matches("^(phi|zeta)\\d{1,2}_k\\d{1}_se$"),
      ~ !is.na(.x) & .x > 100 * median(.x, na.rm = TRUE)
    )
  )


table(results_threestep$nonconvergences)

# check how many data sets are flagged for which reason, or retained
results_threestep |>
  group_by(across(all_of(cond_cols))) |>
  summarise(
    n_total = n(),
    n_bad_status = sum(bad_status),
    n_missing_est = sum(missing_est),
    n_missing_se = sum(missing_se),
    n_large_se = sum(large_se),
    n_removed = sum(bad_status | missing_est | missing_se | large_se),
    n_retained = sum(!(bad_status | missing_est | missing_se | large_se)),
    .groups = "drop"
  )

results_threestep_clean <- results_threestep |>
  filter(!(bad_status | missing_est | missing_se | large_se)) |>
  select(-bad_status, -missing_est, -missing_se, -large_se)


## Duration and Cluster Recovery ----
# compute duration based on full data
mean(results_threestep$duration / 3600)
get_performance(results_threestep, aspect_var = cond_cols) |>
  select(aspect, level, mean_comptime) |>
  mutate(across(where(is.numeric), ~ round(.x, 2)))

# marginal ARI/duration of clean data:
performance_overall <- map(
  c(list(NULL), as.list(cond_cols)),
  ~ get_performance(results_threestep_clean, aspect_var = .x)
) |>
  list_rbind()
performance_overall |>
  select(aspect, level, mean_ARI, mean_comptime) |>
  mutate(across(where(is.numeric), ~ round(.x, 2)))

# ARI/duration for each specific condition in clean data:
performance_threestep <- get_performance(
  results_threestep_clean,
  aspect_var = cond_cols
)
performance_threestep |>
  select(aspect, level, mean_ARI, mean_comptime) |>
  mutate(across(where(is.numeric), ~ round(.x, 2)))

## Parameter and Standard Error ----
# obtain performance metrics for each of the four data frames, and summarize
# them:

# minimum and maximum bias
# number of 95% CIs of the biases that are entirely below 0, include 0, or are
# entirely above 0

# minimum and maximum relative % error in ModSE
# number of 95% CIs of the relative % error in ModSE that are entirely below 0,
# include 0, or are entirely above 0
summary_threestep <- performance_threestep |>
  # select only the columns of interest for the summary table
  select(
    aspect,
    level,
    matches("^(bias|relpcte)_(estimate|MCSE|ci_lower|ci_upper)_(phi|zeta)")
  ) |>
  # separate the level column into multiple columns corresponding to the
  # manipulated aspects:
  separate_wider_delim(level, delim = ":", names = cond_cols) |>
  select(-aspect) |>
  mutate(across(all_of(cond_cols), as.numeric)) |>
  # reshape the data frame to long format
  pivot_longer(
    cols = -all_of(cond_cols),
    names_to = c(".value", "family", "parameter"),
    names_pattern = paste0(
      "^(bias_estimate|bias_MCSE|bias_ci_lower|bias_ci_upper|",
      "relpcte_estimate|relpcte_MCSE|relpcte_ci_lower|relpcte_ci_upper)",
      "_(phi|zeta)(\\d{1,2}_k\\d+)$"
    )
  ) |>
  group_by(across(all_of(cond_cols)), family) |>
  # compute summary statistics:
  summarise(
    across(
      c(bias_estimate, bias_MCSE, relpcte_estimate, relpcte_MCSE),
      list(
        min = ~ min(.x, na.rm = TRUE),
        max = ~ max(.x, na.rm = TRUE)
      ),
      .names = "{.col}_{.fn}"
    ),
    bias_n_CI_negative = sum(bias_ci_upper < 0, na.rm = TRUE),
    bias_n_CI_zero = sum(
      bias_ci_lower <= 0 & bias_ci_upper >= 0,
      na.rm = TRUE
    ),
    bias_n_CI_positive = sum(bias_ci_lower > 0, na.rm = TRUE),

    relpcte_n_CI_negative = sum(relpcte_ci_upper < 0, na.rm = TRUE),
    relpcte_n_CI_zero = sum(
      relpcte_ci_lower <= 0 & relpcte_ci_upper >= 0,
      na.rm = TRUE
    ),
    relpcte_n_CI_positive = sum(relpcte_ci_lower > 0, na.rm = TRUE),
    .groups = "drop"
  ) |>
  # reshape into wide format, with separate columns for phi and zeta metrics
  pivot_wider(
    names_from = family,
    values_from = -c(all_of(cond_cols), family),
    names_glue = "{family}_{.value}"
  ) |>
  select(
    all_of(cond_cols),
    starts_with("phi_bias_"),
    starts_with("zeta_bias_"),
    starts_with("phi_relpcte_"),
    starts_with("zeta_relpcte_")
  )


# One-Step Estimation ----
## read data and sort by iteration ----
results_onestep <- read_csv("output_sim_onestep.csv") |>
  arrange(iteration)

# names of the condition columns
cond_cols <- c("n_obs", "n_clusters", "n_factors")

## errors and warnings ----
# display number of warnings and errors in each step
results_onestep |>
  summarize(across(SSMM_warning:SSMM_error, ~ sum(.x)))
# no warnings/errors

## estimation failures ----
# check status codes:
table(results_onestep$status_code)
# 9x status code 6 (see https://rdrr.io/cran/OpenMx/man/as.statusCode.html)
# ?OpenMx::as.statusCode

results_onestep <- results_onestep |>
  mutate(
    bad_status = ifelse(
      !is.na(status_code) & status_code != 0,
      TRUE,
      FALSE
    ),

    missing_est = !(if_all(
      matches("^(phi|zeta)[12][12]_k[12]_est$"),
      ~ !is.na(.x)
    ) &
      (n_clusters == 2 |
        if_all(
          matches("^(phi|zeta)[12][12]_k[34]_est$"),
          ~ !is.na(.x)
        )) &
      (n_factors == 2 |
        if_all(
          matches("^(phi|zeta)([34][1-4]|[1-4][34])_k[12]_est$"),
          ~ !is.na(.x)
        )) &
      (n_factors == 2 |
        n_clusters == 2 |
        if_all(
          matches("^(phi|zeta)([34][1-4]|[1-4][34])_k[34]_est$"),
          ~ !is.na(.x)
        ))),

    missing_se = !(if_all(
      matches("^(phi|zeta)[12][12]_k[12]_se$"),
      ~ !is.na(.x)
    ) &
      (n_clusters == 2 |
        if_all(
          matches("^(phi|zeta)[12][12]_k[34]_se$"),
          ~ !is.na(.x)
        )) &
      (n_factors == 2 |
        if_all(
          matches("^(phi|zeta)([34][1-4]|[1-4][34])_k[12]_se$"),
          ~ !is.na(.x)
        )) &
      (n_factors == 2 |
        n_clusters == 2 |
        if_all(
          matches("^(phi|zeta)([34][1-4]|[1-4][34])_k[34]_se$"),
          ~ !is.na(.x)
        ))),

    large_se = if_any(
      matches("^(phi|zeta)\\d{1,2}_k\\d{1}_se$"),
      ~ !is.na(.x) & .x > 100 * median(.x, na.rm = TRUE)
    )
  )

# check how many data sets are flagged for which reason, or retained
results_onestep |>
  group_by(across(all_of(cond_cols))) |>
  summarise(
    n_total = n(),
    n_bad_status = sum(bad_status),
    n_missing_est = sum(missing_est),
    n_missing_se = sum(missing_se),
    n_large_se = sum(large_se),
    n_removed = sum(bad_status | missing_est | missing_se | large_se),
    n_retained = sum(!(bad_status | missing_est | missing_se | large_se)),
    .groups = "drop"
  )

results_onestep_clean <- results_onestep |>
  filter(!(bad_status | missing_est | missing_se | large_se)) |>
  select(-bad_status, -missing_est, -missing_se, -large_se)

## duration and ARI (detailed in unique conditions) ----
# duration and ARI on full data:
get_performance(results_onestep, aspect_var = cond_cols) |>
  select(aspect, level, mean_ARI, mean_comptime) |>
  mutate(across(where(is.numeric), ~ round(.x, 2)))

# duration and ARI on cleaned data:
get_performance(results_onestep_clean, aspect_var = cond_cols) |>
  select(aspect, level, mean_ARI, mean_comptime) |>
  mutate(across(where(is.numeric), ~ round(.x, 2)))
