# Revision 1, analysis C: how much does the adjusted analysis depend on a
# carryover covariate that no real trial could observe?
#
# The published analysis adjusts for "model-predicted carryover". In the
# simulation that covariate is each participant's own latent residual injury,
# weighted by how much of it is expressed during the assessment window. It is
# an oracle: a trial would have to predict it. Reviewer 1 asked how carryover
# is estimated and adjusted for, so this script compares four analyses on the
# same simulated trials:
#
#   oracle    the published covariate (participant's own latent state), with
#             an estimated coefficient, as prespecified
#   offset    the same covariate with its coefficient fixed at its true value
#             of 1; the true best case, since the estimated coefficient is
#             confounded with effect heterogeneity
#   feasible  a covariate computed from the randomized sequence alone, for a
#             reference participant with population-typical onset and repair
#             half-lives; identical for everyone who shares a sequence
#   none      period adjustment only, no carryover or previous-treatment term
#
# It runs on the designs and seeds of analysis_r1_objectives.R, so the three
# analyses are compared on exactly the trials that script reports.
#
# Usage: Rscript R/analysis_r1_carryover_covariate.R   (after run_pipeline.R)

source("R/r1_common.R")

reps <- as.integer(Sys.getenv("QSP_R1_REPS", "1000"))
n_fixed <- 150
vpop <- r1_read_vpop()
scenarios <- scenario_table()
designs <- r1_objective_designs()

rows <- list()
z <- 1
for (si in seq_len(nrow(scenarios))) {
  sname <- scenarios$scenario[[si]]
  v <- r1_scenario_population(vpop, sname)
  for (di in seq_len(nrow(designs))) {
    d <- designs[di, , drop = FALSE]
    run <- r1_objective_seed(d$design_id[[1]], si, di)
    cat(sprintf("  %-20s %s\n", sname, d$design_id[[1]]))
    sim <- r1_replay_cohort(v, d, run$sizes, reps, run$seed, n_fixed)
    for (mode in c("oracle", "offset", "feasible", "none")) {
      rows[[z]] <- cbind(
        data.frame(scenario = sname, design_id = d$design_id[[1]]),
        r1_population_metrics(
          sim$cohort, sim$patients, d, n_fixed, reps, carryover_mode = mode
        )
      )
      z <- z + 1
    }
  }
}

out <- bind_rows(rows)
write_csv(out, "outputs/r1_carryover_covariate.csv")

cat("\nSelected configuration, by carryover covariate:\n")
h <- out[out$design_id == r1_selected_id(), ]
print(data.frame(
  scenario = h$scenario, mode = h$carryover_mode,
  reject = round(h$rejection_rate, 3),
  bias_window = round(h$bias_window, 3),
  cover_window = round(h$coverage_window, 3),
  cover_sustained = round(h$coverage_sustained, 3)
), row.names = FALSE)
