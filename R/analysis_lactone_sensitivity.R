# Reviewer analysis: sensitivity of the 40 mg dose-escalation finding to the
# muscle-lactone pathway weight (nominal w_lactone = 14.975). Reports the 40 vs
# 20 mg mean-effect ratio and the 40 mg power (susceptible_10, N=150) as a
# function of the lactone weight, showing the dose result is conditional on it.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({ library(readr); library(dplyr); library(deSolve) })
source("R/parameters.R"); source("R/qsp_model.R"); source("R/mechanistic_effects.R")
source("R/virtual_population.R"); source("R/trial_designs.R"); source("R/cohort_simulation.R")
source("R/adjusted_analysis.R"); source("R/trial_evaluation.R"); source("R/optimization_sensitivity.R")

seed <- 20260726
reps <- as.integer(Sys.getenv("QSP_SEARCH_REPS", "400"))
n_fixed <- 150
vpop <- read_csv("outputs/virtual_population.csv", show_col_types = FALSE)
scenarios <- scenario_table()
srow <- scenarios[scenarios$scenario == "susceptible_10", , drop = FALSE]

make_design <- function(id, name, treatment_days, periods = 6, washout_days = 0,
                        assessment_fraction = 1, baseline_days = 0)
  data.frame(design_id = id, design_name = name, treatment_days = treatment_days,
    assessment_days = max(1, round(treatment_days * assessment_fraction)),
    washout_days = washout_days, periods = periods, baseline_days = baseline_days,
    adaptive = FALSE, parallel = FALSE, no_tablet = TRUE,
    sequence_type = "strategic3", stringsAsFactors = FALSE)
REF <- make_design("REF", "Reference 42-day strategic", 42)

power_of <- function(v, sd) {
  tr <- evaluate_design_fresh(v, REF, "susceptible_10",
                              sample_sizes = n_fixed, n_replicates = reps, seed = sd)
  summarize_trial_performance(tr)$adjusted_power_or_type1[[1]]
}

pars0 <- default_parameters()
nominal <- pars0$w_lactone
weights <- sort(unique(c(0, 5, 10, nominal, 20, 30)))
res <- data.frame()
for (w in weights) {
  pars <- pars0; pars$w_lactone <- w
  v20 <- apply_scenario(vpop, srow, seed = seed + 100, pars = pars, dose_mg = 20)
  v40 <- apply_scenario(vpop, srow, seed = seed + 100, pars = pars, dose_mg = 40)
  ratio <- mean(v40$asymptotic_effect) / mean(v20$asymptotic_effect)
  p20 <- power_of(v20, seed + 20)
  p40 <- power_of(v40, seed + 40)
  res <- rbind(res, data.frame(w_lactone = w, dose_ratio_40_20 = ratio,
                               power_20mg = p20, power_40mg = p40))
  cat(sprintf("  w_lactone=%6.3f  ratio=%.3f  power20=%.3f  power40=%.3f%s\n",
              w, ratio, p20, p40, if (abs(w - nominal) < 1e-6) "  <- nominal" else ""))
}
cat("\n=== Lactone-weight sensitivity (susceptible_10, N=150, reps=", reps, ") ===\n", sep = "")
print(res, row.names = FALSE)
write.csv(res, "outputs/analysis_lactone_sensitivity.csv", row.names = FALSE)
cat("\nwrote outputs/analysis_lactone_sensitivity.csv\n")
