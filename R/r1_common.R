# Shared helpers for the analyses added in revision 1 (Clinical Trials
# manuscript CT-26-0420). Nothing here changes the published pipeline: the
# functions below wrap or extend the existing simulator so that the new
# analyses reuse the same cohort simulation, the same individual posterior rule
# and the same adjusted population analysis.
#
# Scripts that source this file:
#   analysis_r1_objectives.R             individual- versus population-level
#                                        operating characteristics, including
#                                        8- to 12-week designs
#   analysis_r1_borrowing.R              borrowing information across
#                                        participants; prevalence estimation
#   analysis_r1_carryover_covariate.R    oracle versus feasible carryover
#                                        covariate
#   analysis_r1_component_sensitivity.R  one-at-a-time changes to components of
#                                        the mechanistic and measurement models
#   analysis_r1_worked_example.R         one hypothetical participant followed
#                                        through simulation and analysis

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(lhs)
  library(deSolve)
})

for (f in c(
  "parameters", "qsp_model", "mechanistic_effects", "virtual_population",
  "trial_designs", "cohort_simulation", "adjusted_analysis",
  "trial_evaluation", "optimization_sensitivity"
)) {
  source(file.path("R", paste0(f, ".R")))
}

# Seed used by run_pipeline.R. Reused so that the selected configuration
# can be replayed exactly and the extended metrics are
# computed on the very same simulated trials as the published table.
PIPELINE_SEED <- 20260725
R1_SEED <- 20261207

r1_design <- function(id, name, conditions = 3, periods = 6, treatment_days,
                      assessment_days = treatment_days, baseline_days = 0,
                      washout_days = 0) {
  data.frame(
    design_id = id, design_name = name,
    treatment_days = treatment_days,
    assessment_days = assessment_days,
    washout_days = washout_days, periods = periods,
    baseline_days = baseline_days,
    adaptive = FALSE, parallel = FALSE, no_tablet = conditions == 3,
    sequence_type = if (conditions == 3) "strategic3" else "perm2",
    conditions = conditions,
    stringsAsFactors = FALSE
  )
}

# Identifier of the configuration the pipeline selected. Read from the result
# file rather than written into the scripts, so a rerun that changes the
# selection changes these analyses with it.
r1_selected_id <- function() {
  read_csv("outputs/optimized_design.csv", show_col_types = FALSE)$design_id[[1]]
}

# A design exactly as it stands in the design catalog.
r1_catalog_design <- function(id = r1_selected_id()) {
  d <- all_trial_designs()
  d <- d[d$design_id == id, , drop = FALSE]
  d$sequence_type <- NA_character_
  d$conditions <- ifelse(d$no_tablet, 3, 2)
  d
}

# The adjusted population analysis lives in R/adjusted_analysis.R. The alias is
# kept so the revision scripts read naturally; `centering = "published"`
# reproduces the submitted behaviour so the correction can be measured.
adjusted_treatment_effect_r1 <- adjusted_treatment_effect

# Replay the random-number stream of evaluate_design_fresh() and return the
# simulated cohort for one sample size, with the participant rows it was drawn
# from. evaluate_design_fresh() consumes random numbers only in sample() and
# simulate_cohort(), so this reproduces its cohort exactly.
r1_replay_cohort <- function(v, design, sample_sizes, n_replicates, seed,
                             keep_n) {
  set.seed(seed)
  for (n in sample_sizes) {
    idx <- sample(seq_len(nrow(v)), n * n_replicates, replace = TRUE)
    cohort <- simulate_cohort(v[idx, , drop = FALSE], design)
    if (n == keep_n) {
      return(list(cohort = cohort, patients = v[idx, , drop = FALSE]))
    }
  }
  stop("keep_n is not one of sample_sizes")
}

# Mean pharmacological effect over a period window, starting from no injury.
r1_window_effect <- function(patients, treatment_days, assessment_days) {
  transition_injury_vec(
    injury_start = 0,
    asymptotic_effect = patients$asymptotic_effect,
    onset_half_days = patients$onset_half_scenario,
    repair_half_days = patients$repair_half_scenario,
    condition = rep("S", nrow(patients)),
    treatment_days = treatment_days,
    assessment_days = assessment_days,
    adherence = patients$adherence_scenario
  )$mean_state
}

# Time-averaged effect over the first `horizon_days` of continuous use.
r1_horizon_effect <- function(patients, horizon_days) {
  r1_window_effect(patients, horizon_days, horizon_days)
}

# Carryover covariate that a real trial could compute: the residual effect
# predicted from the randomized sequence alone, for a reference participant
# with unit plateau effect and population-typical onset and repair half-lives.
# It is identical for every participant who shares a sequence. The published
# analysis instead uses each simulated participant's own latent injury state,
# which no trial observes.
r1_feasible_carryover <- function(condition, design,
                                  onset_half_days = 10, repair_half_days = 12) {
  n <- nrow(condition)
  n_per <- ncol(condition)
  state <- rep(0, n)
  out <- matrix(0, n, n_per)
  for (j in seq_len(n_per)) {
    tr <- transition_injury_vec(
      injury_start = state, asymptotic_effect = rep(1, n),
      onset_half_days = rep(onset_half_days, n),
      repair_half_days = rep(repair_half_days, n),
      condition = condition[, j],
      treatment_days = design$treatment_days,
      assessment_days = design$assessment_days,
      adherence = rep(1, n)
    )
    out[, j] <- state * tr$carry_weight
    state <- tr$end_state
    if (design$washout_days > 0 && j < n_per) {
      state <- state * washout_residual(design$washout_days, repair_half_days)
    }
  }
  out
}

# Population-level operating characteristics of the adjusted analysis for one
# simulated cohort laid out as n_replicates trials of n participants.
r1_population_metrics <- function(
    cohort, patients, design, n, n_replicates,
    carryover_mode = c("oracle", "offset", "feasible", "none"),
    centering = "correct",
    alpha_one_sided = ALPHA_ONE_SIDED) {
  carryover_mode <- match.arg(carryover_mode)
  pr <- attr(cohort, "periods")
  # Four ways of handling carryover, all on the same simulated trials.
  #   oracle    the prespecified regression: the participant's own latent
  #             carryover enters as a covariate with an estimated coefficient
  #   offset    the same covariate subtracted from the score with its
  #             coefficient fixed at its true value of 1. Because the covariate
  #             is proportional to each participant's own effect, the estimated
  #             coefficient in "oracle" is confounded with effect
  #             heterogeneity; the offset is the true best case
  #   feasible  a covariate computed from the randomized sequence alone
  #   none      period adjustment only
  carry <- switch(
    carryover_mode,
    oracle = pr$carryover,
    offset = pr$carryover,
    feasible = r1_feasible_carryover(pr$condition, design),
    none = pr$carryover
  )
  outcome <- if (carryover_mode == "offset") {
    pr$outcome - pr$carryover
  } else {
    pr$outcome
  }
  terms <- if (carryover_mode %in% c("none", "offset")) {
    "period"
  } else {
    c("period", "carryover", "prev_statin")
  }

  est <- se <- df <- rep(NA_real_, n_replicates)
  for (r in seq_len(n_replicates)) {
    rows <- ((r - 1) * n + 1):(r * n)
    fit <- adjusted_treatment_effect_r1(
      outcome[rows, , drop = FALSE], pr$condition[rows, , drop = FALSE],
      pr$observed[rows, , drop = FALSE], carry[rows, , drop = FALSE],
      nuisance_terms = terms, centering = centering
    )
    est[r] <- fit$estimate
    se[r] <- fit$se
    df[r] <- fit$df
  }
  t_crit <- ifelse(is.finite(df), qt(1 - alpha_one_sided, df),
                   qnorm(1 - alpha_one_sided))
  low <- est - t_crit * se
  high <- est + t_crit * se

  m <- function(x) colMeans(matrix(x, nrow = n, ncol = n_replicates))
  truth <- list(
    window = m(r1_window_effect(
      patients, design$treatment_days, design$assessment_days
    )),
    day28 = m(cohort$true_estimand),
    sustained = m(cohort$true_estimand_sustained),
    year10 = m(r1_horizon_effect(patients, 3652))
  )
  cover <- function(t) mean(low <= t & high >= t, na.rm = TRUE)
  bias <- function(t) mean(est - t, na.rm = TRUE)

  data.frame(
    carryover_mode = carryover_mode,
    estimable = mean(is.finite(est)),
    rejection_rate = mean(low > 0, na.rm = TRUE),
    mean_estimate = mean(est, na.rm = TRUE),
    empirical_se = stats::sd(est, na.rm = TRUE),
    mean_model_se = mean(se, na.rm = TRUE),
    ci_half_width = mean(t_crit * se, na.rm = TRUE),
    truth_window = mean(truth$window),
    truth_day28 = mean(truth$day28),
    truth_sustained = mean(truth$sustained),
    truth_year10 = mean(truth$year10),
    bias_window = bias(truth$window),
    bias_day28 = bias(truth$day28),
    bias_sustained = bias(truth$sustained),
    coverage_window = cover(truth$window),
    coverage_day28 = cover(truth$day28),
    coverage_sustained = cover(truth$sustained),
    coverage_year10 = cover(truth$year10),
    stringsAsFactors = FALSE
  )
}

# Individual-level operating characteristics. These are properties of one
# participant's own data and do not depend on how many participants are
# enrolled, so they are pooled over every simulated participant.
#
# `probability` is the posterior probability a declaration requires. A
# participant is "ruled in" when P(effect >= threshold) exceeds it and "ruled
# out" when P(|effect| < threshold) exceeds it; everyone else, including
# participants without both an atorvastatin and a placebo period, is
# inconclusive.
r1_individual_metrics <- function(
    cohort, probabilities = c(0.50, 0.80, 0.90, 0.95), threshold = 1) {
  pm <- cohort$posterior_mean
  ps <- cohort$posterior_sd
  ok <- is.finite(pm) & is.finite(ps)
  p_in <- ifelse(ok, 1 - pnorm(threshold, pm, ps), NA_real_)
  p_out <- ifelse(
    ok, pnorm(threshold, pm, ps) - pnorm(-threshold, pm, ps), NA_real_
  )
  resp <- as.logical(cohort$true_responder)
  resp[is.na(resp)] <- FALSE
  large <- cohort$true_estimand_sustained >= 2

  rows <- lapply(probabilities, function(pr) {
    rule_in <- ok & p_in > pr
    rule_out <- ok & p_out > pr & !rule_in
    ratio <- function(a, b) if (sum(b) > 0) sum(a & b) / sum(b) else NA_real_
    data.frame(
      probability = pr,
      sensitivity = ratio(rule_in, resp),
      sensitivity_effect_ge2 = ratio(rule_in, large),
      false_reassurance = ratio(rule_out, resp),
      rule_out_rate = ratio(rule_out, !resp),
      false_positive = ratio(rule_in, !resp),
      conclusive = mean(rule_in | rule_out),
      ppv = ratio(resp, rule_in),
      npv = ratio(!resp, rule_out),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out$true_responder_fraction <- mean(resp)
  out$analyzable <- mean(ok)
  out$median_contrast_se <- stats::median(cohort$delta_se[ok])
  out$median_posterior_sd <- stats::median(ps[ok])
  out$dropout <- mean(cohort$dropped)
  # Every period observed. This is stricter than completing the trial, which
  # is 1 - dropout, because 6% of periods are missing at random.
  out$all_periods_observed <- mean(
    cohort$periods_observed == attr(cohort, "periods")$n_periods
  )
  out$mean_duration_days <- mean(cohort$duration_days)
  # Area under the curve of the individual contrast for true responder status,
  # among analyzable participants (Mann-Whitney form).
  if (any(resp & ok) && any(!resp & ok)) {
    rk <- rank(cohort$delta_hat[ok])
    n1 <- sum(resp[ok])
    n0 <- sum(!resp[ok])
    out$auc <- (sum(rk[resp[ok]]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  } else {
    out$auc <- NA_real_
  }
  out
}

r1_scenario_population <- function(vpop, scenario_name, pars = default_parameters(),
                                   dose_mg = 20) {
  sc <- scenario_table()
  si <- match(scenario_name, sc$scenario)
  apply_scenario(
    vpop, sc[si, , drop = FALSE],
    seed = PIPELINE_SEED + 100 * si, pars = pars, dose_mg = dose_mg
  )
}

r1_read_vpop <- function() {
  read_csv("outputs/virtual_population.csv", show_col_types = FALSE)
}

# Designs compared in the objective-specific analysis: trials of 8 to 48 weeks,
# with two conditions (atorvastatin and placebo) or three (plus no tablet).
# Shared by the scripts that must simulate identical cohorts.
r1_objective_designs <- function() {
  designs <- bind_rows(
    r1_design("W08_2x28", "8 weeks: 2 x 28 d, atorvastatin and placebo",
              conditions = 2, periods = 2, treatment_days = 28),
    r1_design("W08_4x14", "8 weeks: 4 x 14 d, atorvastatin and placebo",
              conditions = 2, periods = 4, treatment_days = 14),
    r1_design("W12_4x21", "12 weeks: 4 x 21 d, atorvastatin and placebo",
              conditions = 2, periods = 4, treatment_days = 21),
    r1_design("W12_6x14", "12 weeks: 6 x 14 d, atorvastatin and placebo",
              conditions = 2, periods = 6, treatment_days = 14),
    r1_design("W12_3x28_3c", "12 weeks: 3 x 28 d, three conditions",
              conditions = 3, periods = 3, treatment_days = 28),
    r1_design("W12_6x14_3c", "12 weeks: 6 x 14 d, three conditions",
              conditions = 3, periods = 6, treatment_days = 14),
    r1_design("W24_6x28", "24 weeks: 6 x 28 d, atorvastatin and placebo",
              conditions = 2, periods = 6, treatment_days = 28),
    r1_design("W24_6x28_3c", "24 weeks: 6 x 28 d, three conditions",
              conditions = 3, periods = 6, treatment_days = 28),
    r1_design("W36_6x42_3c", "36 weeks: 6 x 42 d, three conditions",
              conditions = 3, periods = 6, treatment_days = 42),
    r1_design("W48_6x56", "48 weeks: 6 x 56 d, atorvastatin and placebo",
              conditions = 2, periods = 6, treatment_days = 56),
    r1_design("W48_6x56_3c",
              "48 weeks: 6 x 56 d, three conditions, whole period",
              conditions = 3, periods = 6, treatment_days = 56),
    r1_design("W48_6x56_3c_late",
              "48 weeks: 6 x 56 d, three conditions, days 29-56",
              conditions = 3, periods = 6, treatment_days = 56,
              assessment_days = 28)
  )
  selected <- r1_catalog_design()
  selected$design_name <- sprintf(
    "Selected configuration (catalog design %s)", selected$design_id
  )
  designs <- bind_rows(designs, selected)
  designs$trial_weeks <- (designs$periods * designs$treatment_days +
                            designs$baseline_days) / 7
  designs$fraction_off_atorvastatin <- ifelse(
    designs$conditions == 3, 2 / 3, 1 / 2
  )
  designs
}

# Seed and sample sizes under which a design is simulated in the objective
# analysis. The selected configuration replays the pipeline's own stream.
r1_objective_seed <- function(design_id, scenario_index, design_index) {
  catalog_index <- match(design_id, all_trial_designs()$design_id)
  if (!is.na(catalog_index)) {
    # A catalog design is simulated in the pipeline's own loop position.
    list(seed = PIPELINE_SEED + 10000 * scenario_index + 100 * catalog_index,
         sizes = design_sample_sizes(design_id))
  } else {
    list(seed = R1_SEED + 10000 * scenario_index + 100 * design_index,
         sizes = 150)
  }
}
