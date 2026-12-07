# Revision 1, analysis A: individual-level and population-level objectives
# evaluated separately, across trials lasting 8 to 48 weeks.
#
# Reviewer 1 asked for the two objectives to be distinguished and for the
# selected configuration to be compared with substantially shorter trials of
# 8 to 12 weeks. For every design below this script reports, in each of the
# twelve scenarios:
#
#   population level (150 participants, adjusted analysis)
#     rejection rate, bias and interval coverage against three estimands (the
#     effect over the design's own assessment window, the 28-day exposure
#     effect, and the long-term-use effect), interval half-width, and the
#     robust utility on the published scale;
#
#   individual level (independent of the number enrolled)
#     standard error of one participant's atorvastatin-minus-placebo contrast,
#     and the probability of a rule-in or rule-out declaration at posterior
#     probabilities of 0.50, 0.80, 0.90 and 0.95.
#
# The selected configuration is replayed with the pipeline's own seed, so its
# row reproduces the pipeline's operating characteristics exactly and the
# extended metrics describe the same simulated trials.
#
# Usage: Rscript R/analysis_r1_objectives.R        (after run_pipeline.R)

source("R/r1_common.R")

reps <- as.integer(Sys.getenv("QSP_R1_REPS", "1000"))
n_fixed <- 150
vpop <- r1_read_vpop()
scenarios <- scenario_table()

designs <- r1_objective_designs()

pop_rows <- list()
ind_rows <- list()
std_rows <- list()
z <- 1
for (si in seq_len(nrow(scenarios))) {
  sname <- scenarios$scenario[[si]]
  v <- r1_scenario_population(vpop, sname)
  for (di in seq_len(nrow(designs))) {
    d <- designs[di, , drop = FALSE]
    run <- r1_objective_seed(d$design_id[[1]], si, di)
    sizes <- run$sizes
    seed <- run$seed
    cat(sprintf("  %-20s %s\n", sname, d$design_id[[1]]))

    sim <- r1_replay_cohort(v, d, sizes, reps, seed, n_fixed)
    pop <- r1_population_metrics(sim$cohort, sim$patients, d, n_fixed, reps)
    ind <- r1_individual_metrics(sim$cohort)
    key <- data.frame(scenario = sname, design_id = d$design_id[[1]])
    pop_rows[[z]] <- cbind(key, pop)
    ind_rows[[z]] <- cbind(key, ind)

    # Standard replicate table, so the new designs are scored on the published
    # utility scale by the published functions.
    std <- evaluate_design_fresh(
      v, d, sname, sample_sizes = sizes, n_replicates = reps, seed = seed
    )
    std_rows[[z]] <- std[std$sample_size == n_fixed, , drop = FALSE]
    z <- z + 1
  }
}

population <- bind_rows(pop_rows)
individual <- bind_rows(ind_rows)
performance <- summarize_trial_performance(bind_rows(std_rows))
# Self-check: the replayed cohort must reproduce what evaluate_design_fresh()
# reports, otherwise the extended metrics would describe different trials. The
# comparison is restricted to designs where the published solver is well
# conditioned (three conditions, six periods); a tolerance of two replicates in
# a thousand allows for a borderline rejection flipping between solvers.
chk <- merge(
  population[, c("scenario", "design_id", "rejection_rate", "coverage_day28",
                 "coverage_sustained")],
  performance[, c("scenario", "design_id", "adjusted_power_or_type1")],
  by = c("scenario", "design_id")
)
three <- chk$design_id %in% designs$design_id[designs$conditions == 3 &
                                                designs$periods > 3]
stopifnot(
  "replayed cohorts do not reproduce evaluate_design_fresh()" =
    max(abs(chk$rejection_rate[three] -
              chk$adjusted_power_or_type1[three])) <= 2 / reps + 1e-12
)

# Score every design from the numerically robust solver. For the six-period
# three-condition designs this is the same result; for two-condition and
# two- or three-period designs the published solver inverts an aliased matrix.
ix <- match(
  paste(performance$scenario, performance$design_id),
  paste(population$scenario, population$design_id)
)
performance$adjusted_power_or_type1 <- population$rejection_rate[ix]
performance$adjusted_coverage <- population$coverage_day28[ix]
performance$adjusted_coverage_sustained <- population$coverage_sustained[ix]
utility <- add_design_utility(performance, designs, analysis = "adjusted")
ranking <- rank_designs_robustly(utility)

write_csv(designs, "outputs/r1_objectives_designs.csv")
write_csv(population, "outputs/r1_objectives_population.csv")
write_csv(individual, "outputs/r1_objectives_individual.csv")
write_csv(performance, "outputs/r1_objectives_performance.csv")
write_csv(ranking, "outputs/r1_objectives_ranking.csv")

cat("\nPopulation level, 10% susceptible scenario (N = 150):\n")
p10 <- population[population$scenario == "susceptible_10", ]
print(data.frame(
  design = p10$design_id, power = round(p10$rejection_rate, 3),
  cover_window = round(p10$coverage_window, 3),
  cover_sustained = round(p10$coverage_sustained, 3),
  half_width = round(p10$ci_half_width, 3)
), row.names = FALSE)
cat("\nIndividual level, 10% susceptible scenario, posterior probability 0.95:\n")
i10 <- individual[individual$scenario == "susceptible_10" &
                    individual$probability == 0.95, ]
print(data.frame(
  design = i10$design_id, se = round(i10$median_contrast_se, 3),
  sens = round(i10$sensitivity, 3), rule_out = round(i10$rule_out_rate, 3),
  false_pos = round(i10$false_positive, 4), dropout = round(i10$dropout, 3)
), row.names = FALSE)
cat("\nRobust utility:\n")
print(ranking[, c("design_id", "robust_utility", "mean_participant_months")],
      row.names = FALSE)
