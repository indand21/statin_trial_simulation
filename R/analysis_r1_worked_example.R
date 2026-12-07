# Revision 1, analysis E: one hypothetical participant followed through the
# simulation and the analysis.
#
# Reviewer 1 asked for a simplified worked example. The participant is a
# typical pharmacological responder: median exposure and metabolite handling,
# a 14-day injury repair half-life, and the responder susceptibility level, so
# that the mechanistic model gives a plateau effect of about 1.65 points. They
# are followed through the selected configuration (14-day baseline, six 56-day
# periods, symptoms analyzed over days 29-56 of each period) in the sequence
# atorvastatin, no tablet, placebo, placebo, atorvastatin, no tablet.
#
# The script writes
#   r1_worked_example_mechanism.csv  the chain from dose to symptom effect
#   r1_worked_example_daily.csv      expected daily score and its components
#   r1_worked_example_periods.csv    one simulated set of six period means
#   r1_worked_example_summary.csv    the individual analysis of that set, the
#                                    participant's contribution to a cohort
#                                    analysis, and long-run probabilities over
#                                    20,000 repetitions of the same person
#
# Usage: Rscript R/analysis_r1_worked_example.R   (after run_pipeline.R)

source("R/r1_common.R")

pars <- default_parameters()
design <- r1_catalog_design()
short <- r1_design("W12_6x14", "12 weeks: 6 x 14 d, atorvastatin and placebo",
                   conditions = 2, periods = 6, treatment_days = 14)
sequence <- c("S", "N", "P", "P", "S", "N")
n_long_run <- 20000

make_person <- function(susceptibility, id) {
  repair <- 14
  ss <- mechanistic_steady_state(20, susceptibility, repair, 1, 2.5, pars)
  onset <- mechanistic_onset_half(20, susceptibility, repair, 1, 2.5, pars)
  data.frame(
    patient_id = id, scenario = "worked_example",
    susceptibility = susceptibility,
    pk_multiplier = 1, lactone_ratio = 2.5,
    baseline_symptom = 0.80, nocebo_effect = 0.74,
    daily_symptom_sd = 0.95, symptom_rho = 0.65,
    repair_half_scenario = repair, onset_half_scenario = onset,
    adherence_scenario = 1, dropout_scenario = 1,
    asymptotic_effect = ss$effect, mechanistic_injury = ss$injury,
    true_responder = ss$effect >= 1,
    stringsAsFactors = FALSE
  )
}
person <- make_person(SUSCEPTIBILITY_RESPONDER, "EXAMPLE-R")
twin <- make_person(SUSCEPTIBILITY_NONRESPONDER, "EXAMPLE-N")

# 1. Mechanistic chain at steady state ---------------------------------------
ex <- mechanistic_exposure(20, 1, 2.5, pars)
ss <- mechanistic_steady_state(20, person$susceptibility, 14, 1, 2.5, pars)
mechanism <- data.frame(
  step = c(
    "Unbound muscle exposure index",
    "Unbound muscle lactone contribution to stress",
    "Enzyme inhibition (fraction)",
    "Prenylation fraction remaining",
    "Metabolic reserve remaining",
    "Pathway stress",
    "Steady-state injury (fraction)",
    "Plateau symptom effect (points, 0-10 scale)",
    "Onset half-life (days)",
    "Repair half-life (days)",
    "Non-responder twin: plateau symptom effect (points)",
    "Non-responder twin: onset half-life (days)"
  ),
  value = c(
    ex$unbound,
    pars$w_lactone * pars$fraction_unbound * ex$muscle_lactone,
    ss$hmgcr_inhibition, ss$mevalonate, ss$reserve, ss$pathway_stress,
    ss$injury, ss$effect, person$onset_half_scenario,
    person$repair_half_scenario, twin$asymptotic_effect,
    twin$onset_half_scenario
  )
)
write_csv(mechanism, "outputs/r1_worked_example_mechanism.csv")

# 2. Expected daily trajectory and period-level quantities -------------------
k_on <- log(2) / person$onset_half_scenario
k_off <- log(2) / person$repair_half_scenario
target <- person$asymptotic_effect * person$adherence_scenario
td <- design$treatment_days
ad <- design$assessment_days

daily <- list()
periods <- list()
state <- 0
day0 <- design$baseline_days
daily[[1]] <- data.frame(
  day = seq_len(design$baseline_days), period = 0, condition = "Baseline",
  background = person$baseline_symptom, nocebo = 0, pharmacological = 0,
  in_window = FALSE
)
for (j in seq_along(sequence)) {
  cond <- sequence[j]
  t <- seq_len(td)
  pharm <- if (cond == "S") {
    target + (state - target) * exp(-k_on * t)
  } else {
    state * exp(-k_off * t)
  }
  tablet <- as.numeric(cond %in% c("S", "P"))
  daily[[j + 1]] <- data.frame(
    day = day0 + t, period = j, condition = cond,
    background = person$baseline_symptom,
    nocebo = tablet * person$nocebo_effect,
    pharmacological = pharm, in_window = t > (td - ad)
  )
  tr <- transition_injury_vec(
    state, person$asymptotic_effect, person$onset_half_scenario,
    person$repair_half_scenario, cond, td, ad, person$adherence_scenario
  )
  periods[[j]] <- data.frame(
    period = j, condition = cond,
    start_day = day0 + 1, end_day = day0 + td,
    effect_at_start = state,
    carryover_covariate = state * tr$carry_weight,
    mean_pharmacological_in_window = tr$mean_state,
    expected_score = person$baseline_symptom +
      tablet * person$nocebo_effect + tr$mean_state
  )
  state <- tr$end_state
  day0 <- day0 + td
}
daily <- bind_rows(daily)
daily$expected_score <- daily$background + daily$nocebo + daily$pharmacological
periods <- bind_rows(periods)

# 3. One simulated realization, all six periods observed ---------------------
period_se <- period_mean_sd(person$daily_symptom_sd, person$symptom_rho, ad)
set.seed(R1_SEED)
periods$observed_score <- pmin(pmax(
  rnorm(nrow(periods), periods$expected_score, period_se), 0
), 10)
periods$score_se <- period_se
write_csv(daily, "outputs/r1_worked_example_daily.csv")
write_csv(periods, "outputs/r1_worked_example_periods.csv")

fit <- classify_individual(data.frame(
  condition = periods$condition, outcome = periods$observed_score,
  outcome_se = periods$score_se
))
nocebo_hat <- mean(periods$observed_score[periods$condition == "P"]) -
  mean(periods$observed_score[periods$condition == "N"])

# 4. The same participant inside a cohort of 150 ------------------------------
vpop <- r1_read_vpop()
v <- r1_scenario_population(vpop, "susceptible_10")
set.seed(R1_SEED + 1)
others <- simulate_cohort(v[sample(nrow(v), 149, replace = TRUE), ], design)
pr <- attr(others, "periods")
outcome <- rbind(periods$observed_score, pr$outcome)
condition <- rbind(sequence, pr$condition)
observed <- rbind(rep(TRUE, 6), pr$observed)
carry <- rbind(periods$carryover_covariate, pr$carryover)
cohort_fit <- adjusted_treatment_effect_r1(outcome, condition, observed, carry)
t_crit <- qt(1 - ALPHA_ONE_SIDED, cohort_fit$df)

# 5. Long-run behaviour of the same person ------------------------------------
long_run <- function(p, d, seed) {
  set.seed(seed)
  co <- simulate_cohort(p[rep(1, n_long_run), , drop = FALSE], d)
  m <- r1_individual_metrics(co, probabilities = c(0.80, 0.95))
  ok <- is.finite(co$posterior_mean)
  p_in <- 1 - pnorm(1, co$posterior_mean[ok], co$posterior_sd[ok])
  p_out <- pnorm(1, co$posterior_mean[ok], co$posterior_sd[ok]) -
    pnorm(-1, co$posterior_mean[ok], co$posterior_sd[ok])
  rate <- function(x, pr) sum(x > pr) / n_long_run
  c(
    rule_in_95 = rate(p_in, 0.95), rule_out_95 = rate(p_out, 0.95),
    rule_in_80 = rate(p_in, 0.80), rule_out_80 = rate(p_out, 0.80),
    mean_contrast = mean(co$delta_hat[ok]),
    contrast_se = stats::median(co$delta_se[ok]),
    dropout = mean(co$dropped), analyzable = mean(ok)
  )
}
lr <- rbind(
  data.frame(person = "responder", design = "selected",
             t(long_run(person, design, R1_SEED + 11))),
  data.frame(person = "responder", design = "12-week",
             t(long_run(person, short, R1_SEED + 12))),
  data.frame(person = "non-responder", design = "selected",
             t(long_run(twin, design, R1_SEED + 13))),
  data.frame(person = "non-responder", design = "12-week",
             t(long_run(twin, short, R1_SEED + 14)))
)
write_csv(lr, "outputs/r1_worked_example_long_run.csv")

summary_rows <- data.frame(
  quantity = c(
    "Plateau effect (points)", "Onset half-life (days)",
    "Share of plateau reached by day 28", "Share of plateau reached by day 56",
    "Mean share of plateau over days 29-56, first exposure",
    "Standard error of one period mean (points)",
    "Mean observed score, atorvastatin periods",
    "Mean observed score, placebo periods",
    "Mean observed score, no-tablet periods",
    "Individual contrast, atorvastatin minus placebo",
    "Standard error of the contrast",
    "Posterior mean", "Posterior standard deviation",
    "Posterior probability effect >= 1 point",
    "Posterior probability |effect| < 1 point",
    "Nocebo contrast, placebo minus no tablet",
    "Cohort: period coefficient (points per period)",
    "Cohort: carryover coefficient",
    "Cohort: adjusted contrast for this participant",
    "Cohort: estimated mean effect", "Cohort: standard error",
    "Cohort: lower 95% limit", "Cohort: upper 95% limit",
    "Cohort: participants analyzed"
  ),
  value = c(
    person$asymptotic_effect, person$onset_half_scenario,
    1 - exp(-k_on * 28), 1 - exp(-k_on * 56),
    periods$mean_pharmacological_in_window[1] / target,
    period_se,
    mean(periods$observed_score[periods$condition == "S"]),
    mean(periods$observed_score[periods$condition == "P"]),
    mean(periods$observed_score[periods$condition == "N"]),
    fit$delta_hat, fit$delta_se, fit$posterior_mean, fit$posterior_sd,
    fit$prob_responder, fit$prob_equivalent, nocebo_hat,
    unname(cohort_fit$coef["period"]), unname(cohort_fit$coef["carryover"]),
    cohort_fit$delta_i[match(1, cohort_fit$subject)],
    cohort_fit$estimate, cohort_fit$se,
    cohort_fit$estimate - t_crit * cohort_fit$se,
    cohort_fit$estimate + t_crit * cohort_fit$se,
    length(cohort_fit$delta_i)
  )
)
summary_rows$classification <- c(rep("", 13), fit$class, rep("", 10))
write_csv(summary_rows, "outputs/r1_worked_example_summary.csv")

print(mechanism, row.names = FALSE, digits = 4)
print(as.data.frame(lapply(periods, function(x) {
  if (is.numeric(x)) round(x, 3) else x
})), row.names = FALSE)
print(summary_rows, row.names = FALSE, digits = 4)
print(as.data.frame(lapply(lr, function(x) {
  if (is.numeric(x)) round(x, 3) else x
})), row.names = FALSE)
