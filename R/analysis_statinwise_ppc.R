# Reviewer analysis (2.3): operating-characteristic posterior-predictive check
# against StatinWISE. Simulates many N=200 trials under the Original-StatinWISE
# design (design A: six 56-day periods, three atorvastatin 20 mg and three
# placebo, final-7-day scoring) on the calibration population, and compares the
# full predictive distribution of (i) the mean atorvastatin-placebo difference,
# (ii) the analyzable fraction, and (iii) the completion fraction to the values
# StatinWISE actually observed.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({ library(readr); library(dplyr); library(deSolve) })
source("R/parameters.R"); source("R/qsp_model.R"); source("R/mechanistic_effects.R")
source("R/virtual_population.R"); source("R/trial_designs.R"); source("R/cohort_simulation.R")
source("R/adjusted_analysis.R"); source("R/trial_evaluation.R"); source("R/optimization_sensitivity.R")

seed <- 20260726
reps <- as.integer(Sys.getenv("QSP_PPC_REPS", "1000"))
N <- 200                                   # StatinWISE randomized 200
vpop <- read_csv("outputs/virtual_population.csv", show_col_types = FALSE)
scenarios <- scenario_table()

# Match the pipeline's StatinWISE calibration exactly.
calibration_vpop <- apply_scenario(
  vpop, scenarios[scenarios$scenario == "susceptible_05", , drop = FALSE],
  seed = seed + 777)
d_sw <- all_trial_designs()[all_trial_designs()$design_id == "A", , drop = FALSE]

diff <- numeric(reps); anlz <- numeric(reps); comp <- numeric(reps)
for (r in seq_len(reps)) {
  set.seed(seed + r)
  idx <- sample(nrow(calibration_vpop), N, replace = TRUE)
  coh <- simulate_cohort(calibration_vpop[idx, , drop = FALSE], d_sw)
  diff[r] <- mean(coh$delta_hat[coh$analyzable], na.rm = TRUE)
  anlz[r] <- mean(coh$analyzable)
  comp[r] <- mean(!coh$dropped)
}

obs <- c(difference = -0.11, analyzable = 0.755, complete = 0.57)
report <- function(x, name, observed) {
  q <- quantile(x, c(0.025, 0.5, 0.975), na.rm = TRUE)
  pct <- mean(x <= observed, na.rm = TRUE)
  inside <- observed >= q[1] & observed <= q[3]
  cat(sprintf("%-12s model predictive: median %.3f [%.3f, %.3f]; observed %.3f -> percentile %.0f%%, %s 95%% PI\n",
              name, q[2], q[1], q[3], observed, 100 * pct,
              if (inside) "within" else "OUTSIDE"))
  data.frame(quantity = name, model_median = q[2], model_lo = q[1],
             model_hi = q[3], observed = observed, obs_percentile = pct,
             within_95pi = inside)
}
cat("\n=== StatinWISE posterior-predictive check (design A, N=200, reps=", reps, ") ===\n", sep = "")
res <- rbind(
  report(diff, "difference", obs["difference"]),
  report(anlz, "analyzable", obs["analyzable"]),
  report(comp, "complete",   obs["complete"]))
write.csv(res, "outputs/analysis_statinwise_ppc.csv", row.names = FALSE)
cat("\nwrote outputs/analysis_statinwise_ppc.csv\n")
