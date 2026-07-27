options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

source("R/parameters.R")
source("R/qsp_model.R")
source("R/mechanistic_effects.R")
source("R/virtual_population.R")
source("R/trial_designs.R")
source("R/cohort_simulation.R")
source("R/adjusted_analysis.R")
source("R/trial_evaluation.R")
source("R/optimization_sensitivity.R")

dir.create("outputs", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("data", showWarnings = FALSE, recursive = TRUE)

seed <- 20260725
trial_reps <- as.integer(Sys.getenv("QSP_TRIAL_REPS", "1000"))
# QSP_POOL_SIZE is gone: there is no subject pool any more. The shipped v1
# results were produced with an undocumented pool size of 2000 rather than the
# 5000 default, which alone made them unreproducible from the recorded settings.
candidate_size <- as.integer(Sys.getenv("QSP_CANDIDATES", "50000"))
vpop_size <- as.integer(Sys.getenv("QSP_VPOP_SIZE", "5000"))

cat("1/6 Simulating and checking the mechanistic PK-QSP model\n")
qsp_reference <- simulate_qsp(
  on_days = 56,
  off_days = 112,
  dose_mg = 20,
  susceptibility = 1,
  delta = 0.01
)
write_csv(qsp_reference, "outputs/qsp_reference_timecourse.csv")
solver_checks <- state_bounds_check(qsp_reference)
write_csv(solver_checks, "outputs/solver_validation.csv")
pk_predictions <- estimate_pk_qualification(qsp_reference)

cat("2/6 Generating and qualifying the virtual population\n")
# Emitted here because the scripts that used to write them are deprecated.
write_csv(parameter_table(), "outputs/parameter_table.csv")
write_csv(scenario_table(), "outputs/scenario_definitions.csv")
vpop <- generate_vpop(
  n_candidates = candidate_size,
  n_vpop = vpop_size,
  seed = seed
)
write_csv(vpop, "outputs/virtual_population.csv")
vpop_checks <- vpop_qualification(vpop)
vpop_checks$passed <- abs(vpop_checks$predicted - vpop_checks$target) <=
  vpop_checks$tolerance
write_csv(vpop_checks, "outputs/virtual_population_qualification.csv")

washout <- washout_analysis(vpop)
write_csv(washout, "outputs/washout_analysis.csv")
model_washout_90 <- select_model_derived_washout(washout, 0.90)
model_washout_95 <- select_model_derived_washout(washout, 0.95)

cat("3/6 Running global parameter sensitivity analysis\n")
sensitivity <- global_sensitivity_analysis(n = 3000, seed = seed + 1)
write_csv(
  sensitivity$indices,
  "outputs/global_sensitivity_indices.csv"
)
write_csv(
  sensitivity$samples,
  "outputs/global_sensitivity_samples.csv"
)

cat("4/6 Simulating candidate trial designs\n")
scenarios <- scenario_table()
designs <- all_trial_designs()
all_trials <- list()
z <- 1

for (si in seq_len(nrow(scenarios))) {
  scenario_row <- scenarios[si, , drop = FALSE]
  scenario_name <- scenario_row$scenario[[1]]
  scenario_vpop <- apply_scenario(
    vpop,
    scenario_row,
    seed = seed + 100 * si
  )
  for (di in seq_len(nrow(designs))) {
    design <- designs[di, , drop = FALSE]
    cat(
      sprintf(
        "  Scenario %-21s design %s\n",
        scenario_name,
        design$design_id
      )
    )
    # Independent cohorts per replicate. The previous code simulated one pool
    # per scenario-design and bootstrapped every replicate from it, which made
    # bias a frozen offset and the null rejection rate a function of N.
    all_trials[[z]] <- evaluate_design_fresh(
      scenario_vpop,
      design,
      scenario_name,
      sample_sizes = design_sample_sizes(design$design_id),
      n_replicates = trial_reps,
      seed = seed + 10000 * si + 100 * di
    )
    z <- z + 1
  }
}

trial_replicates <- bind_rows(all_trials)
saveRDS(
  trial_replicates,
  file = "outputs/trial_replicates.rds",
  compress = "xz"
)
performance <- summarize_trial_performance(trial_replicates)
write_csv(performance, "outputs/design_performance_all.csv")
write_csv(designs, "outputs/candidate_designs_all.csv")

cat("5/6 Scoring and optimizing designs\n")
utility <- add_design_utility(performance, designs)
write_csv(utility, "outputs/design_utility_all.csv")
ranking <- rank_designs_robustly(utility)
write_csv(ranking, "outputs/design_ranking_all.csv")
write_csv(ranking[1, , drop = FALSE], "outputs/unconstrained_utility_optimum.csv")
eligible <- ranking[
  ranking$design_id %in% c("D", "E", "G", "H", "I", "J") &
    ranking$sample_size >= 150,
  ,
  drop = FALSE
]
optimized <- eligible[1, , drop = FALSE]
optimized$selection_basis <- paste(
  "No-tablet condition required for the nocebo estimand;",
  "N >=150 targets approximately +/-5 percentage-point precision for a",
  "10% responder prevalence. No-tablet periods estimate background and",
  "tablet-associated nocebo symptoms and provide partial recovery, but are",
  "not assumed to be complete pharmacological washouts."
)
write_csv(optimized, "outputs/optimized_design.csv")

# Operating characteristics of the selected configuration across all scenarios.
# In v1 this file was emitted by refine_strategic_28.R, so it went stale
# whenever the selection changed without that script being re-run.
optimized_oc <- performance[
  performance$design_id == optimized$design_id[[1]] &
    performance$sample_size == optimized$sample_size[[1]], ,
  drop = FALSE
]
write_csv(
  optimized_oc,
  "outputs/optimized_design_operating_characteristics.csv"
)

# Clinical qualification uses the 5% responder calibration population because
# the aggregate randomized evidence constrains the mean pharmacological effect
# to be small while allowing a susceptible minority.
calibration_vpop <- apply_scenario(
  vpop,
  scenarios[scenarios$scenario == "susceptible_05", , drop = FALSE],
  seed = seed + 777
)
d28 <- designs[designs$design_id == "D", , drop = FALSE]
d56 <- designs[designs$design_id == "A", , drop = FALSE]
d49 <- d56
d49$treatment_days <- 49
d49$assessment_days <- 7

effect28 <- vapply(
  seq_len(nrow(calibration_vpop)),
  function(i) fresh_period_estimand(calibration_vpop[i, , drop = FALSE], d28),
  numeric(1)
)
effect56 <- vapply(
  seq_len(nrow(calibration_vpop)),
  function(i) fresh_period_estimand(calibration_vpop[i, , drop = FALSE], d56),
  numeric(1)
)
# The MUSE 40 mg prediction now comes from the mechanistic model at 40 mg.
# v1 multiplied the 20 mg result by a hard-coded 1.55, a dose effect asserted
# outside the model and contradicting it: the v1 ODE moved symptoms by 0.7%
# between 20 and 40 mg. The multiplier was also never needed to qualify, since
# the acceptance criterion is the published confidence interval.
calibration_vpop_40mg <- apply_scenario(
  vpop,
  scenarios[scenarios$scenario == "susceptible_05", , drop = FALSE],
  seed = seed + 777,
  dose_mg = 40
)
effect49_40mg <- vapply(
  seq_len(nrow(calibration_vpop_40mg)),
  function(i) {
    fresh_period_estimand(calibration_vpop_40mg[i, , drop = FALSE], d49)
  },
  numeric(1)
)

samson_no_tablet <- mean(calibration_vpop$baseline_symptom)
samson_placebo <- mean(
  calibration_vpop$baseline_symptom + calibration_vpop$nocebo_effect
)
samson_statin <- mean(
  calibration_vpop$baseline_symptom +
    calibration_vpop$nocebo_effect +
    effect28
)
samson_nocebo_ratio <- (samson_placebo - samson_no_tablet) /
  (samson_statin - samson_no_tablet)

# Retention targets are read off a directly simulated StatinWISE-design cohort
# under the calibration scenario, replacing the frozen pool the earlier code
# reused for this purpose.
set.seed(seed + 777)
cohort_a <- simulate_cohort(
  calibration_vpop[
    sample(seq_len(nrow(calibration_vpop)), 20000, replace = TRUE), ,
    drop = FALSE
  ],
  designs[designs$design_id == "A", , drop = FALSE]
)

clinical_predictions <- data.frame(
  target_id = c(
    "SAMSON_NO_TABLET",
    "SAMSON_PLACEBO",
    "SAMSON_STATIN",
    "SAMSON_NOCEBO_RATIO",
    "STATINWISE_DIFFERENCE",
    "MUSE_DIFFERENCE_40MG",
    "STATINWISE_ANALYZABLE",
    "STATINWISE_COMPLETE"
  ),
  predicted = c(
    samson_no_tablet,
    samson_placebo,
    samson_statin,
    samson_nocebo_ratio,
    mean(effect56),
    mean(effect49_40mg),
    mean(cohort_a$analyzable),
    mean(!cohort_a$dropped)
  )
)

qualification <- calibration_targets() %>%
  left_join(
    bind_rows(
      pk_predictions %>% rename(target_id = metric),
      clinical_predictions
    ),
    by = "target_id"
  ) %>%
  mutate(
    passed = is.finite(predicted) & predicted >= lower & predicted <= upper,
    standardized_deviation = ifelse(
      is.finite(predicted),
      (predicted - observed) / pmax((upper - lower) / 2, 1e-6),
      NA_real_
    )
  )
write_csv(qualification, "outputs/model_qualification.csv")

cat("6/6 Writing machine-readable project summary\n")
best <- optimized
summary_lines <- c(
  "QSP Statin Myopathy Trial Design Optimization",
  paste("Completed:", format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
  paste("Virtual population:", nrow(vpop)),
  paste("Candidate parameter sets:", candidate_size),
  paste("Replicated virtual trials per configuration:", trial_reps),
  paste("Scenarios:", nrow(scenarios)),
  paste("Candidate designs:", nrow(designs)),
  paste("Best robust design:", best$design_name),
  paste("Best sample size:", best$sample_size),
  paste("Robust utility:", round(best$robust_utility, 4)),
  paste("Model-derived washout for 90% below 5% residual:", model_washout_90, "days"),
  paste("Model-derived washout for 95% below 5% residual:", model_washout_95, "days"),
  paste("Solver checks passed:", all(solver_checks$passed)),
  paste("VPop checks passed:", sum(vpop_checks$passed), "of", nrow(vpop_checks)),
  paste("Qualification targets passed:", sum(qualification$passed), "of", nrow(qualification)),
  "",
  "Interpretation:",
  "This is a literature-calibrated, fit-for-purpose design-optimization model.",
  "It is not a regulatory-qualified full PBPK model and does not replace",
  "prospective clinical qualification or patient-level data calibration."
)
writeLines(summary_lines, "outputs/simulation_summary.txt")

cat("Pipeline complete\n")

