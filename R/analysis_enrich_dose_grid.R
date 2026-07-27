# Reviewer analysis: enrichment x dose 2x2 factorial (susceptible_10 scenario).
# Answers whether enrichment and dose interact, which the one-factor-at-a-time
# search could not. Reuses the design-search machinery.
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(deSolve)
})
source("R/parameters.R"); source("R/qsp_model.R"); source("R/mechanistic_effects.R")
source("R/virtual_population.R"); source("R/trial_designs.R"); source("R/cohort_simulation.R")
source("R/adjusted_analysis.R"); source("R/trial_evaluation.R"); source("R/optimization_sensitivity.R")

seed <- 20260726
reps <- as.integer(Sys.getenv("QSP_SEARCH_REPS", "400"))
n_fixed <- 150
vpop <- read_csv("outputs/virtual_population.csv", show_col_types = FALSE)
scenarios <- scenario_table()
stopifnot("susceptible_10" %in% scenarios$scenario)
srow <- scenarios[scenarios$scenario == "susceptible_10", , drop = FALSE]

make_design <- function(id, name, treatment_days, periods = 6, washout_days = 0,
                        assessment_fraction = 1, baseline_days = 0) {
  data.frame(design_id = id, design_name = name, treatment_days = treatment_days,
    assessment_days = max(1, round(treatment_days * assessment_fraction)),
    washout_days = washout_days, periods = periods, baseline_days = baseline_days,
    adaptive = FALSE, parallel = FALSE, no_tablet = TRUE,
    sequence_type = "strategic3", stringsAsFactors = FALSE)
}
REF <- make_design("REF", "Reference 42-day strategic", 42)

enrich_population <- function(v, marker_rho, keep_fraction, rng_seed) {
  set.seed(rng_seed)
  z <- qnorm(pmin(pmax(rank(v$susceptibility) / (nrow(v) + 1), 1e-6), 1 - 1e-6))
  marker <- marker_rho * z + sqrt(1 - marker_rho^2) * rnorm(nrow(v))
  keep <- marker >= quantile(marker, 1 - keep_fraction)
  v[keep, , drop = FALSE]
}

power_of <- function(v, sd) {
  tr <- evaluate_design_fresh(v, REF, "susceptible_10",
                              sample_sizes = n_fixed, n_replicates = reps, seed = sd)
  perf <- summarize_trial_performance(tr)
  list(power = perf$adjusted_power_or_type1[[1]],
       pmonths = perf$participant_months[[1]])
}

res <- data.frame()
for (dose in c(20, 40)) {
  v <- apply_scenario(vpop, srow, seed = seed + 100, dose_mg = dose)
  un <- power_of(v, seed + dose)
  ve <- enrich_population(v, 0.50, 0.50, seed + 5000 + dose)
  en <- power_of(ve, seed + dose + 1)
  res <- rbind(res, data.frame(dose_mg = dose,
    power_unenriched = un$power, power_enriched = en$power,
    pmonths_unenriched = un$pmonths, pmonths_enriched = en$pmonths))
}
cat("\n=== Enrichment x dose 2x2 (susceptible_10, N=150, reps=", reps, ") ===\n", sep = "")
print(res, row.names = FALSE)
# interaction on the power scale
inter <- (res$power_enriched[res$dose_mg==40] - res$power_unenriched[res$dose_mg==40]) -
         (res$power_enriched[res$dose_mg==20] - res$power_unenriched[res$dose_mg==20])
cat(sprintf("\nEnrichment effect at 20 mg: %.3f -> %.3f (delta %.3f)\n",
            res$power_unenriched[res$dose_mg==20], res$power_enriched[res$dose_mg==20],
            res$power_enriched[res$dose_mg==20]-res$power_unenriched[res$dose_mg==20]))
cat(sprintf("Enrichment effect at 40 mg: %.3f -> %.3f (delta %.3f)\n",
            res$power_unenriched[res$dose_mg==40], res$power_enriched[res$dose_mg==40],
            res$power_enriched[res$dose_mg==40]-res$power_unenriched[res$dose_mg==40]))
cat(sprintf("Interaction (difference of deltas, power scale): %.3f\n", inter))
write.csv(res, "outputs/analysis_enrich_dose_grid.csv", row.names = FALSE)
cat("\nwrote outputs/analysis_enrich_dose_grid.csv\n")
