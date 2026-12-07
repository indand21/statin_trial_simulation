# Revision 1, analysis D: does altering a component of the model change the
# results?
#
# Reviewer 1 asked whether altering components of the mechanistic model leads
# to substantial changes in the results. The published uncertainty analysis
# varies seven low-confidence parameters jointly and keeps only draws
# consistent with StatinWISE, which shows the ranking is stable but not which
# component it depends on. This script changes one component at a time, by a
# large factor, and re-derives every participant's effect and onset from the
# mechanistic model. Components of the measurement and retention models are
# changed the same way.
#
# For each change it reports
#   * the model-predicted StatinWISE difference, and whether it stays inside
#     the published 95% interval (-0.36 to 0.14), so that changes the data
#     already exclude can be told apart from those they allow;
#   * the robust utility and rank of six candidate designs (period lengths 14,
#     28, 42 and 56 days, nine 42-day periods, and the selected configuration);
#   * the operating characteristics of the selected configuration.
#
# The work can be split across processes with QSP_R1_CHUNK="k/n".
#
# Usage: Rscript R/analysis_r1_component_sensitivity.R   (after run_pipeline.R)

source("R/r1_common.R")

reps <- as.integer(Sys.getenv("QSP_R1_SENS_REPS", "300"))
chunk <- Sys.getenv("QSP_R1_CHUNK", "1/1")
n_fixed <- 150
vpop <- r1_read_vpop()
scenarios <- scenario_table()

whole <- function(id, name, days, periods = 6) {
  r1_design(id, name, conditions = 3, periods = periods, treatment_days = days)
}
contenders <- bind_rows(
  whole("P14", "6 x 14 d (12 weeks)", 14),
  whole("P28", "6 x 28 d (24 weeks)", 28),
  whole("P42", "6 x 42 d (36 weeks)", 42),
  whole("P56", "6 x 56 d (48 weeks)", 56),
  whole("P42x9", "9 x 42 d (54 weeks)", 42, periods = 9),
  r1_catalog_design()
)
selected_id <- r1_selected_id()

scale_par <- function(name, factor) {
  force(name); force(factor)
  list(pars = function(p) { p[[name]] <- p[[name]] * factor; p })
}
scale_vpop <- function(name, factor, lower = -Inf, upper = Inf) {
  force(name); force(factor)
  list(vpop = function(v) {
    v[[name]] <- pmin(upper, pmax(lower, v[[name]] * factor)); v
  })
}
shift_vpop <- function(name, delta, lower, upper) {
  force(name); force(delta)
  list(vpop = function(v) {
    v[[name]] <- pmin(upper, pmax(lower, v[[name]] + delta)); v
  })
}
scale_onset <- function(factor) {
  force(factor)
  list(post = function(x) {
    x$onset_half_scenario <- clamp(x$onset_half_scenario * factor, 1, 120); x
  })
}

perturbations <- list(
  list(id = "base", group = "Reference", label = "Published model", spec = list()),
  # Mechanistic components -------------------------------------------------
  list(id = "lactone_x0.5", group = "Mechanistic", label = "Muscle-lactone stress weight x 0.5", spec = scale_par("w_lactone", 0.5)),
  list(id = "lactone_x2", group = "Mechanistic", label = "Muscle-lactone stress weight x 2", spec = scale_par("w_lactone", 2)),
  list(id = "mevalonate_off", group = "Mechanistic", label = "Prenylation-deficit stress term removed", spec = scale_par("w_mevalonate", 0)),
  list(id = "mevalonate_x2", group = "Mechanistic", label = "Prenylation-deficit stress weight x 2", spec = scale_par("w_mevalonate", 2)),
  list(id = "reserve_off", group = "Mechanistic", label = "Metabolic-reserve stress term removed", spec = scale_par("w_reserve", 0)),
  list(id = "reserve_x2", group = "Mechanistic", label = "Metabolic-reserve stress weight x 2", spec = scale_par("w_reserve", 2)),
  list(id = "formation_x0.5", group = "Mechanistic", label = "Injury formation rate x 0.5", spec = scale_par("injury_formation_rate_day", 0.5)),
  list(id = "formation_x2", group = "Mechanistic", label = "Injury formation rate x 2", spec = scale_par("injury_formation_rate_day", 2)),
  list(id = "emax_x0.75", group = "Mechanistic", label = "Maximum symptom effect of injury x 0.75", spec = scale_par("symptom_injury_emax", 0.75)),
  list(id = "emax_x1.25", group = "Mechanistic", label = "Maximum symptom effect of injury x 1.25", spec = scale_par("symptom_injury_emax", 1.25)),
  list(id = "ed50_x0.5", group = "Mechanistic", label = "Injury giving half-maximal symptoms x 0.5", spec = scale_par("symptom_injury_ed50", 0.5)),
  list(id = "ed50_x2", group = "Mechanistic", label = "Injury giving half-maximal symptoms x 2", spec = scale_par("symptom_injury_ed50", 2)),
  list(id = "ec50_x0.5", group = "Mechanistic", label = "Exposure giving half-maximal enzyme inhibition x 0.5", spec = scale_par("exposure_ec50", 0.5)),
  list(id = "ec50_x2", group = "Mechanistic", label = "Exposure giving half-maximal enzyme inhibition x 2", spec = scale_par("exposure_ec50", 2)),
  list(id = "reserve_damage_x0.5", group = "Mechanistic", label = "Metabolic-reserve damage rate x 0.5", spec = scale_par("reserve_damage_rate_day", 0.5)),
  list(id = "reserve_damage_x2", group = "Mechanistic", label = "Metabolic-reserve damage rate x 2", spec = scale_par("reserve_damage_rate_day", 2)),
  list(id = "reserve_recovery_x0.5", group = "Mechanistic", label = "Metabolic-reserve recovery half-life x 0.5", spec = scale_par("reserve_recovery_half_life_day", 0.5)),
  list(id = "reserve_recovery_x2", group = "Mechanistic", label = "Metabolic-reserve recovery half-life x 2", spec = scale_par("reserve_recovery_half_life_day", 2)),
  list(id = "partition_x0.5", group = "Mechanistic", label = "Muscle lactone partition coefficient x 0.5", spec = scale_par("kp_muscle_lactone", 0.5)),
  list(id = "partition_x2", group = "Mechanistic", label = "Muscle lactone partition coefficient x 2", spec = scale_par("kp_muscle_lactone", 2)),
  # Kinetics ---------------------------------------------------------------
  list(id = "repair_x0.5", group = "Kinetics", label = "Injury repair half-life x 0.5", spec = scale_vpop("repair_half_days", 0.5, 3, 90)),
  list(id = "repair_x2", group = "Kinetics", label = "Injury repair half-life x 2", spec = scale_vpop("repair_half_days", 2, 3, 90)),
  list(id = "onset_x0.5", group = "Kinetics", label = "Symptom onset half-life x 0.5", spec = scale_onset(0.5)),
  list(id = "onset_x2", group = "Kinetics", label = "Symptom onset half-life x 2", spec = scale_onset(2)),
  # Measurement and retention ----------------------------------------------
  list(id = "noise_x0.75", group = "Measurement", label = "Day-to-day symptom variability x 0.75", spec = scale_vpop("daily_symptom_sd", 0.75, 0.2, 4)),
  list(id = "noise_x1.5", group = "Measurement", label = "Day-to-day symptom variability x 1.5", spec = scale_vpop("daily_symptom_sd", 1.5, 0.2, 4)),
  list(id = "autocorr_minus", group = "Measurement", label = "Serial correlation of daily scores - 0.20", spec = shift_vpop("symptom_rho", -0.20, 0.05, 0.95)),
  list(id = "autocorr_plus", group = "Measurement", label = "Serial correlation of daily scores + 0.20", spec = shift_vpop("symptom_rho", 0.20, 0.05, 0.95)),
  list(id = "nocebo_x0.5", group = "Measurement", label = "Nocebo effect x 0.5", spec = scale_vpop("nocebo_effect", 0.5, 0, 3)),
  list(id = "nocebo_x1.5", group = "Measurement", label = "Nocebo effect x 1.5", spec = scale_vpop("nocebo_effect", 1.5, 0, 4)),
  list(id = "dropout_x0.5", group = "Retention", label = "Dropout hazard x 0.5", spec = scale_vpop("dropout_multiplier", 0.5)),
  list(id = "dropout_x2", group = "Retention", label = "Dropout hazard x 2", spec = scale_vpop("dropout_multiplier", 2))
)

parts <- as.integer(strsplit(chunk, "/")[[1]])
mine <- which((seq_along(perturbations) - 1) %% parts[2] == parts[1] - 1)

statinwise_prediction <- function(vp, pars, post) {
  v <- apply_scenario(
    vp, scenarios[scenarios$scenario == "susceptible_05", , drop = FALSE],
    seed = PIPELINE_SEED + 777, pars = pars
  )
  if (!is.null(post)) v <- post(v)
  mean(transition_injury_vec(
    injury_start = 0, asymptotic_effect = v$asymptotic_effect,
    onset_half_days = v$onset_half_scenario,
    repair_half_days = v$repair_half_scenario, condition = rep("S", nrow(v)),
    treatment_days = 56, assessment_days = 7, adherence = v$adherence_scenario
  )$mean_state)
}

rank_rows <- list()
sel_rows <- list()
for (pi in mine) {
  pt <- perturbations[[pi]]
  cat(sprintf("[%d/%d] %s\n", pi, length(perturbations), pt$label))
  pars <- default_parameters()
  if (!is.null(pt$spec$pars)) pars <- pt$spec$pars(pars)
  vp <- vpop
  if (!is.null(pt$spec$vpop)) vp <- pt$spec$vpop(vp)
  post <- pt$spec$post

  sw <- statinwise_prediction(vp, pars, post)
  std <- list()
  sel <- list()
  y <- 1
  for (si in seq_len(nrow(scenarios))) {
    sname <- scenarios$scenario[[si]]
    v <- apply_scenario(
      vp, scenarios[si, , drop = FALSE],
      seed = PIPELINE_SEED + 100 * si, pars = pars
    )
    if (!is.null(post)) v <- post(v)
    for (di in seq_len(nrow(contenders))) {
      d <- contenders[di, , drop = FALSE]
      seed <- R1_SEED + 700000 + 10000 * si + 100 * di
      std[[y]] <- evaluate_design_fresh(
        v, d, sname, sample_sizes = n_fixed, n_replicates = reps, seed = seed
      )
      y <- y + 1
      if (d$design_id[[1]] == selected_id) {
        sim <- r1_replay_cohort(v, d, n_fixed, reps, seed, n_fixed)
        pop <- r1_population_metrics(sim$cohort, sim$patients, d, n_fixed, reps)
        ind <- r1_individual_metrics(sim$cohort, probabilities = 0.95)
        resp <- v$true_responder
        sel[[length(sel) + 1]] <- data.frame(
          perturbation = pt$id, scenario = sname,
          rejection_rate = pop$rejection_rate,
          coverage_window = pop$coverage_window,
          coverage_sustained = pop$coverage_sustained,
          bias_window = pop$bias_window,
          truth_window = pop$truth_window,
          truth_sustained = pop$truth_sustained,
          sensitivity = ind$sensitivity,
          rule_out_rate = ind$rule_out_rate,
          false_positive = ind$false_positive,
          dropout = ind$dropout,
          responder_fraction = mean(resp),
          responder_mean_effect = if (any(resp)) {
            mean(v$asymptotic_effect[resp])
          } else {
            NA_real_
          },
          responder_median_onset = if (any(resp)) {
            stats::median(v$onset_half_scenario[resp])
          } else {
            NA_real_
          },
          stringsAsFactors = FALSE
        )
      }
    }
  }
  perf <- summarize_trial_performance(bind_rows(std))
  rk <- rank_designs_robustly(
    add_design_utility(perf, contenders, analysis = "adjusted")
  )
  rk$perturbation <- pt$id
  rk$group <- pt$group
  rk$label <- pt$label
  rk$statinwise_difference <- sw
  rk$within_statinwise_interval <- sw >= -0.36 && sw <= 0.14
  rank_rows[[length(rank_rows) + 1]] <- rk
  s <- bind_rows(sel)
  s$group <- pt$group
  s$label <- pt$label
  s$statinwise_difference <- sw
  sel_rows[[length(sel_rows) + 1]] <- s

  tag <- gsub("/", "of", chunk)
  write_csv(bind_rows(rank_rows),
            sprintf("outputs/r1_logs/component_ranking_%s.csv", tag))
  write_csv(bind_rows(sel_rows),
            sprintf("outputs/r1_logs/component_selected_%s.csv", tag))
}
cat("chunk", chunk, "complete\n")
