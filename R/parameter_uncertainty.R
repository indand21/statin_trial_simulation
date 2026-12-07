# Propagation of mechanistic parameter uncertainty into the design ranking.
#
# v1 reported a single ranking with no uncertainty of any kind, and separated
# adjacent designs by as little as 0.008 utility units. Monte Carlo error was
# addressed in Stage 0 by re-running under independent seeds; this script
# addresses the larger and previously untouched source, which is uncertainty in
# the mechanistic parameters themselves.
#
# The varied parameters are those the parameter table marks low confidence and
# that materially affect symptom generation. Each draw regenerates every
# participant's effect size and onset kinetics from the ODE, so the whole
# downstream chain moves together rather than being perturbed independently.
#
# Draws that fail the clinical qualification are rejected, so the reported
# spread reflects parameter sets that remain consistent with StatinWISE, SAMSON,
# and MUSE rather than arbitrary perturbations.

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(lhs)
  library(deSolve)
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

seed <- 20260726
n_draws <- as.integer(Sys.getenv("QSP_UNCERTAINTY_DRAWS", "40"))
reps <- as.integer(Sys.getenv("QSP_UNCERTAINTY_REPS", "200"))

vpop <- read_csv("outputs/virtual_population.csv", show_col_types = FALSE)
scenarios <- scenario_table()

# Contenders: the leading designs from the search, spanning the trade-off.
contenders <- bind_rows(
  data.frame(design_id = "P42", design_name = "42-day strategic, 6 periods",
             treatment_days = 42, assessment_days = 42, washout_days = 0,
             periods = 6, baseline_days = 0, adaptive = FALSE, parallel = FALSE,
             no_tablet = TRUE, sequence_type = "strategic3"),
  data.frame(design_id = "P56", design_name = "56-day strategic, 6 periods",
             treatment_days = 56, assessment_days = 56, washout_days = 0,
             periods = 6, baseline_days = 0, adaptive = FALSE, parallel = FALSE,
             no_tablet = TRUE, sequence_type = "strategic3"),
  data.frame(design_id = "P28", design_name = "28-day strategic, 6 periods",
             treatment_days = 28, assessment_days = 28, washout_days = 0,
             periods = 6, baseline_days = 0, adaptive = FALSE, parallel = FALSE,
             no_tablet = TRUE, sequence_type = "strategic3"),
  data.frame(design_id = "P42x9", design_name = "42-day strategic, 9 periods",
             treatment_days = 42, assessment_days = 42, washout_days = 0,
             periods = 9, baseline_days = 0, adaptive = FALSE, parallel = FALSE,
             no_tablet = TRUE, sequence_type = "strategic3")
)

# Low-confidence mechanistic parameters, varied on the log scale.
VARY <- list(
  exposure_ec50 = 0.35,
  injury_formation_rate_day = 0.30,
  symptom_injury_emax = 0.20,
  symptom_injury_ed50 = 0.30,
  w_lactone = 0.35,
  mevalonate_depletion_rate_day = 0.25,
  reserve_damage_rate_day = 0.30
)

qualifies <- function(pars) {
  # StatinWISE mean difference must remain inside the published interval.
  v <- apply_scenario(
    vpop, scenarios[scenarios$scenario == "susceptible_05", , drop = FALSE],
    seed = seed + 777, pars = pars
  )
  d56 <- data.frame(treatment_days = 56, assessment_days = 7)
  eff <- transition_injury_vec(
    injury_start = 0, asymptotic_effect = v$asymptotic_effect,
    onset_half_days = v$onset_half_scenario,
    repair_half_days = v$repair_half_scenario, condition = rep("S", nrow(v)),
    treatment_days = 56, assessment_days = 7,
    adherence = v$adherence_scenario
  )$mean_state
  m <- mean(eff)
  list(ok = is.finite(m) && m >= -0.36 && m <= 0.14, value = m)
}

# All perturbations are drawn before the loop. Corrected in revision 1: the
# submitted script drew them inside the loop with rnorm(), but qualifies() and
# evaluate_design_fresh() both call set.seed(). After every rejected attempt the
# generator was therefore in the same state, and the next attempt repeated one
# parameter set. Of the 24 qualifying draws in the submitted results, 11 were
# that same set, leaving 14 distinct ones.
max_attempts <- n_draws * 6
set.seed(seed)
perturbation <- matrix(
  rnorm(max_attempts * length(VARY)), nrow = max_attempts,
  dimnames = list(NULL, names(VARY))
)
results <- list()
z <- 1
accepted <- 0
attempt <- 0
while (accepted < n_draws && attempt < max_attempts) {
  attempt <- attempt + 1
  pars <- default_parameters()
  for (nm in names(VARY)) {
    pars[[nm]] <- pars[[nm]] * exp(perturbation[attempt, nm] * VARY[[nm]])
  }
  q <- qualifies(pars)
  if (!q$ok) next
  accepted <- accepted + 1
  cat(sprintf("draw %2d/%d (attempt %d) StatinWISE %.4f\n",
              accepted, n_draws, attempt, q$value))

  rows <- list()
  y <- 1
  for (si in seq_len(nrow(scenarios))) {
    srow <- scenarios[si, , drop = FALSE]
    v <- apply_scenario(vpop, srow, seed = seed + 100 * si, pars = pars)
    for (di in seq_len(nrow(contenders))) {
      rows[[y]] <- evaluate_design_fresh(
        v, contenders[di, , drop = FALSE], srow$scenario[[1]],
        sample_sizes = 150, n_replicates = reps,
        seed = seed + 1000 * accepted + 10 * si + di
      )
      y <- y + 1
    }
  }
  perf <- summarize_trial_performance(bind_rows(rows))
  rk <- rank_designs_robustly(
    add_design_utility(perf, contenders, analysis = "adjusted")
  )
  rk$draw <- accepted
  rk$attempt <- attempt
  rk$statinwise <- q$value
  results[[z]] <- rk
  z <- z + 1
  # Checkpoint after every draw. These runs take tens of minutes and an
  # interrupted run previously lost all completed work.
  write_csv(bind_rows(results), "outputs/parameter_uncertainty_ranking.csv")
}

out <- bind_rows(results)
write_csv(out, "outputs/parameter_uncertainty_ranking.csv")

cat(sprintf("\nAccepted %d of %d attempted draws\n", accepted, attempt))
cat("\nRobust utility across qualifying parameter sets:\n")
cat(sprintf("  %-8s %9s %9s %9s %9s %9s\n",
            "design", "median", "p10", "p90", "wins", "mean rank"))
for (d in unique(out$design_id)) {
  s <- out[out$design_id == d, ]
  wins <- mean(vapply(split(out, out$draw), function(g) {
    g$design_id[which.max(g$robust_utility)] == d
  }, logical(1)))
  cat(sprintf("  %-8s %9.4f %9.4f %9.4f %8.1f%% %9.2f\n",
              d, median(s$robust_utility),
              quantile(s$robust_utility, 0.10),
              quantile(s$robust_utility, 0.90),
              100 * wins, mean(s$rank)))
}
