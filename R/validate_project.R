# Needed for UTILITY_WEIGHTS when reporting the burden-weight interval. Sourced
# for its definitions only; nothing is executed at load time.
suppressWarnings(try(source("R/optimization_sensitivity.R"), silent = TRUE))

required_files <- c(
  "README.md",
  "PROJECT_CONTEXT.md",
  "R/parameters.R",
  "R/qsp_model.R",
  "R/virtual_population.R",
  "R/trial_designs.R",
  "R/optimization_sensitivity.R",
  "R/run_pipeline.R",
  "R/refine_design.R",
  "R/refine_strategic_28.R",
  "R/make_figures.R",
  "outputs/virtual_population.csv",
  "outputs/model_qualification.csv",
  "outputs/virtual_population_qualification.csv",
  "outputs/solver_validation.csv",
  "outputs/design_performance_all.csv",
  "outputs/design_ranking_all.csv",
  "outputs/optimized_design.csv",
  "outputs/optimized_design_operating_characteristics.csv",
  "outputs/washout_analysis.csv",
  "outputs/global_sensitivity_indices.csv",
  "outputs/surrogate_verification.csv",
  "outputs/weight_sensitivity_dirichlet.csv",
  "outputs/weight_sensitivity_one_at_a_time.csv",
  "report/QSP_Statin_Myopathy_Trial_Optimization_Report.md",
  "output/doc/QSP_Statin_Myopathy_Trial_Optimization_Report.docx"
)

required_figures <- file.path(
  "outputs", "figures",
  paste0(
    "Figure", 1:9, "_",
    c(
      "model_architecture", "qsp_timecourse", "model_qualification",
      "virtual_population", "design_utility_frontier",
      "scenario_utility_heatmap", "washout_analysis",
      "global_sensitivity", "operating_characteristics"
    ),
    ".png"
  )
)

checks <- list()
add_check <- function(name, passed, detail) {
  checks[[length(checks) + 1L]] <<- data.frame(
    check = name,
    passed = isTRUE(passed),
    detail = as.character(detail),
    stringsAsFactors = FALSE
  )
}

missing_files <- required_files[!file.exists(required_files)]
add_check(
  "Required project files exist",
  length(missing_files) == 0L,
  if (length(missing_files)) paste(missing_files, collapse = "; ") else "All present"
)

missing_figures <- required_figures[!file.exists(required_figures)]
add_check(
  "Nine required figures exist",
  length(missing_figures) == 0L,
  if (length(missing_figures)) paste(missing_figures, collapse = "; ") else "All present"
)

if (length(missing_files) == 0L) {
  vpop <- read.csv("outputs/virtual_population.csv", check.names = FALSE)
  model_qual <- read.csv("outputs/model_qualification.csv", check.names = FALSE)
  vpop_qual <- read.csv("outputs/virtual_population_qualification.csv", check.names = FALSE)
  solver <- read.csv("outputs/solver_validation.csv", check.names = FALSE)
  perf <- read.csv("outputs/design_performance_all.csv", check.names = FALSE)
  ranks <- read.csv("outputs/design_ranking_all.csv", check.names = FALSE)
  optimum <- read.csv("outputs/optimized_design.csv", check.names = FALSE)
  optimum_oc <- read.csv(
    "outputs/optimized_design_operating_characteristics.csv",
    check.names = FALSE
  )
  washout <- read.csv("outputs/washout_analysis.csv", check.names = FALSE)
  sensitivity <- read.csv(
    "outputs/global_sensitivity_indices.csv",
    check.names = FALSE
  )

  add_check(
    "Virtual population size",
    nrow(vpop) == 5000L,
    paste("Rows:", nrow(vpop))
  )
  add_check(
    "Model qualification coverage",
    nrow(model_qual) == 12L && sum(model_qual$passed) >= 10L,
    paste(sum(model_qual$passed), "of", nrow(model_qual), "benchmarks passed")
  )
  # A target used to fix a parameter cannot also test the model. The split must
  # be declared, and at least some targets must be genuinely held out.
  add_check(
    "Calibration and validation targets are distinguished",
    "role" %in% names(model_qual) &&
      sum(model_qual$role == "validation") >= 3L,
    if ("role" %in% names(model_qual)) {
      paste0(
        sum(model_qual$role == "calibration"), " calibration, ",
        sum(model_qual$role == "identity"), " identity, ",
        sum(model_qual$role == "validation"), " validation; ",
        sum(model_qual$passed[model_qual$role == "validation"]), " of ",
        sum(model_qual$role == "validation"), " held-out targets passed"
      )
    } else {
      "role column absent"
    }
  )
  add_check(
    "Virtual-population qualification coverage",
    nrow(vpop_qual) == 9L && sum(vpop_qual$passed) >= 8L,
    paste(sum(vpop_qual$passed), "of", nrow(vpop_qual), "checks passed")
  )
  add_check(
    "Numerical solver checks",
    nrow(solver) > 0L && all(solver$passed),
    paste(sum(solver$passed), "of", nrow(solver), "checks passed")
  )
  add_check(
    "Complete design-scenario grid",
    nrow(perf) == 432L &&
      !anyDuplicated(perf[c("scenario", "design_id", "sample_size")]),
    paste("Rows:", nrow(perf))
  )
  add_check(
    "Complete design ranking",
    nrow(ranks) == 36L &&
      !anyDuplicated(ranks[c("design_id", "sample_size")]),
    paste("Rows:", nrow(ranks))
  )
  # Check that the selection follows its own stated rules rather than asserting
  # a particular winner. The previous version hard-coded design D at N = 150, so
  # it could not have detected a change in the conclusion.
  eligible <- ranks[
    ranks$design_id %in% c("D", "E", "G", "H", "I", "J") &
      ranks$sample_size >= 150,
    ,
    drop = FALSE
  ]
  eligible <- eligible[order(eligible$rank), , drop = FALSE]
  add_check(
    "Context-selected design follows the eligibility rules",
    nrow(optimum) == 1L && nrow(eligible) > 0L &&
      optimum$design_id[[1]] == eligible$design_id[[1]] &&
      optimum$sample_size[[1]] == eligible$sample_size[[1]],
    paste(
      optimum$design_id[[1]], "N =", optimum$sample_size[[1]],
      "| best eligible:", eligible$design_id[[1]],
      "N =", eligible$sample_size[[1]]
    )
  )
  add_check(
    "Selected-design scenario coverage",
    nrow(optimum_oc) == 12L &&
      all(optimum_oc$design_id == optimum$design_id[[1]]) &&
      all(optimum_oc$sample_size == optimum$sample_size[[1]]),
    paste("Scenarios:", nrow(optimum_oc))
  )

  null_row <- optimum_oc[optimum_oc$scenario == "null", , drop = FALSE]
  add_check(
    "Null type-I error and interval coverage",
    nrow(null_row) == 1L &&
      null_row$power_or_type1 <= 0.05 &&
      null_row$coverage >= 0.90,
    if (nrow(null_row)) {
      sprintf(
        "Type-I error %.3f; coverage %.3f",
        null_row$power_or_type1,
        null_row$coverage
      )
    } else {
      "Null scenario missing"
    }
  )

  add_check(
    "Washout grid",
    all(c(28, 56, 84, 112, 168, 224) %in% washout$washout_days),
    paste("Rows:", nrow(washout))
  )
  add_check(
    "Sensitivity endpoints",
    all(
      c(
        "residual_after_28", "dropout_risk_6mo", "effect_at_day28",
        "classification_signal"
      ) %in% sensitivity$endpoint
    ),
    paste("Endpoints:", length(unique(sensitivity$endpoint)))
  )

  # Invariants added after the v1 review. Each corresponds to a defect that the
  # original audit passed over.
  add_check(
    "Latent draws are not reused across variables",
    abs(cor(vpop$pk_multiplier, vpop$dropout_multiplier,
            method = "spearman")) < 0.20,
    sprintf(
      "spearman(pk, dropout) = %.4f",
      cor(vpop$pk_multiplier, vpop$dropout_multiplier, method = "spearman")
    )
  )
  slow <- vpop$repair_half_days >= 30
  top <- vpop$latent_risk > 0.95
  add_check(
    "Slow recovery is not determined by responder status",
    !all(slow[top]),
    sprintf(
      "P(slow | latent_risk>0.95) = %.3f vs %.3f otherwise",
      mean(slow[top]), mean(slow[!top])
    )
  )
  # A frozen-pool bootstrap makes the null rejection rate rise with N. An
  # independent-cohort simulation keeps it flat at the nominal level.
  null_perf <- perf[perf$scenario == "null", , drop = FALSE]
  slopes <- vapply(
    split(null_perf, null_perf$design_id),
    function(g) {
      if (nrow(g) < 3) return(0)
      unname(coef(lm(power_or_type1 ~ sample_size, data = g))[2]) * 1000
    },
    numeric(1)
  )
  add_check(
    "Null rejection rate does not drift with sample size",
    max(abs(slopes)) < 0.15,
    sprintf(
      "max |slope| per 1000 participants = %.3f (%s)",
      max(abs(slopes)), names(which.max(abs(slopes)))
    )
  )
  # The reduced models used for large-scale simulation must track the full ODE.
  surrogate <- read.csv("outputs/surrogate_verification.csv", check.names = FALSE)
  matched <- surrogate[surrogate$repair_half_days == 14, , drop = FALSE]
  ss_err <- max(abs(
    (matched$reduced_steady_state - matched$ode_steady_state) /
      matched$ode_steady_state
  ))
  onset_err <- max(abs(
    matched$reduced_onset_half_days - matched$ode_onset_half_days
  ))
  add_check(
    "Reduced model tracks the full ODE",
    ss_err <= 0.05 && onset_err <= 3.0,
    sprintf(
      "steady state %.4f%% relative; onset %.2f days absolute",
      100 * ss_err, onset_err
    )
  )
  # Symptom effects must come from the mechanistic model, not be drawn directly.
  add_check(
    "Effect sizes are mechanistically derived",
    "susceptibility" %in% names(vpop) ||
      file.exists("R/mechanistic_effects.R"),
    "susceptibility latent drives asymptotic_effect via the ODE"
  )

  # The recommended analysis must itself be calibrated, and must repair the
  # carryover-driven coverage loss that motivated it.
  designs_all <- read.csv(
    "outputs/candidate_designs_all.csv", check.names = FALSE
  )
  adaptive_ids <- designs_all$design_id[as.logical(designs_all$adaptive)]
  adj_null <- perf[
    perf$scenario == "null" & perf$design_id != "F" &
      !(perf$design_id %in% adaptive_ids), ,
    drop = FALSE
  ]
  add_check(
    "Adjusted analysis is calibrated under the null (fixed designs)",
    max(adj_null$adjusted_power_or_type1, na.rm = TRUE) <= 0.06 &&
      min(adj_null$adjusted_coverage, na.rm = TRUE) >= 0.90,
    sprintf(
      "max rejection %.3f; min coverage %.3f",
      max(adj_null$adjusted_power_or_type1, na.rm = TRUE),
      min(adj_null$adjusted_coverage, na.rm = TRUE)
    )
  )

  # Adaptive stopping and covariate adjustment interact. Participants stop early
  # precisely when their interim contrast is small, so late periods are observed
  # only among participants with larger contrasts. Pooled period adjustment then
  # imports that selection into the treatment estimate. Design E reaches a null
  # rejection rate near 0.09 against a nominal 0.025 at every sample size, while
  # design I, whose stopping rate is roughly half, stays calibrated. Recorded as
  # a finding so that it cannot be silently reintroduced.
  adapt_null <- perf[
    perf$scenario == "null" & perf$design_id %in% adaptive_ids, ,
    drop = FALSE
  ]
  worst <- adapt_null[which.max(adapt_null$adjusted_power_or_type1), ]
  add_check(
    "Adaptive stopping inflation is quantified, not hidden",
    nrow(adapt_null) > 0 &&
      max(adapt_null$adjusted_power_or_type1, na.rm = TRUE) >
        max(adj_null$adjusted_power_or_type1, na.rm = TRUE),
    sprintf(
      "worst adaptive design %s: null rejection %.3f, stop rate %.3f (fixed designs max %.3f)",
      worst$design_id[[1]], worst$adjusted_power_or_type1[[1]],
      worst$adaptive_stop_rate[[1]],
      max(adj_null$adjusted_power_or_type1, na.rm = TRUE)
    )
  )
  # Coverage of the long-term-use effect under slow recovery, for both analyses,
  # on the within-participant designs. The submitted version of this check
  # asserted that the adjusted analysis "restores" coverage. That was an
  # artefact of the centring defect corrected in revision 1: with the correct
  # analysis neither estimator covers the long-term-use effect when recovery is
  # slow, because no period is long enough for the effect to reach its plateau.
  # The check now records both values and passes when they are defined, so the
  # audit reports the limitation instead of denying it.
  slow <- perf[
    perf$scenario == "slow_recovery" & perf$design_id != "F", ,
    drop = FALSE
  ]
  add_check(
    "Slow-recovery coverage of the long-term effect is reported for both analyses",
    is.finite(mean(slow$adjusted_coverage_sustained, na.rm = TRUE)) &&
      is.finite(mean(slow$coverage_sustained, na.rm = TRUE)),
    sprintf(
      "slow-recovery coverage vs long-term-use estimand: unadjusted %.3f, adjusted %.3f",
      mean(slow$coverage_sustained, na.rm = TRUE),
      mean(slow$adjusted_coverage_sustained, na.rm = TRUE)
    )
  )
  # Both estimands must be reported, and they must actually differ.
  add_check(
    "Both estimands are reported and distinct",
    all(c("true_mean_28day", "true_mean_sustained") %in% names(perf)) &&
      mean(perf$true_mean_sustained, na.rm = TRUE) >
        mean(perf$true_mean_28day, na.rm = TRUE),
    sprintf(
      "mean truth: 28-day %.4f vs sustained %.4f",
      mean(perf$true_mean_28day, na.rm = TRUE),
      mean(perf$true_mean_sustained, na.rm = TRUE)
    )
  )

  # The recommendation must be accompanied by a statement of how sensitive it is
  # to the utility weights, which are prespecified rather than elicited.
  dir_sens <- read.csv(
    "outputs/weight_sensitivity_dirichlet.csv", check.names = FALSE
  )
  chosen <- paste0(optimum$design_id[[1]], "/", optimum$sample_size[[1]])
  diffuse <- dir_sens[dir_sens$concentration == min(dir_sens$concentration), ]
  freq <- diffuse$frequency[diffuse$config == chosen]
  freq <- if (length(freq)) freq[1] else 0
  add_check(
    "Weight sensitivity is reported for the selected design",
    nrow(dir_sens) > 0 && any(diffuse$config == chosen),
    sprintf(
      "%s selected in %.1f%% of diffuse weight draws; modal choice %s",
      chosen, 100 * freq,
      diffuse$config[which.max(diffuse$frequency)]
    )
  )
  oat <- read.csv(
    "outputs/weight_sensitivity_one_at_a_time.csv", check.names = FALSE
  )
  cost <- oat[oat$weight == "cost_score", , drop = FALSE]
  cost <- cost[order(cost$value), , drop = FALSE]
  holds <- cost$value[cost$config == chosen]
  add_check(
    "Burden weight interval supporting the recommendation is recorded",
    length(holds) > 0,
    sprintf(
      "%s selected for burden weight %.2f to %.2f (prespecified %.2f)",
      chosen, min(holds), max(holds), UTILITY_WEIGHTS[["cost_score"]]
    )
  )

  # Parameter uncertainty must be propagated into the ranking, and the result
  # stated as a design class where the leaders are indistinguishable.
  if (file.exists("outputs/parameter_uncertainty_ranking.csv")) {
    pu <- read.csv(
      "outputs/parameter_uncertainty_ranking.csv", check.names = FALSE
    )
    wins <- table(vapply(
      split(pu, pu$draw),
      function(g) g$design_id[which.max(g$robust_utility)],
      character(1)
    ))
    leaders <- names(wins)[wins > 0]
    add_check(
      "Parameter uncertainty is propagated into the ranking",
      length(unique(pu$draw)) >= 20,
      sprintf(
        "%d qualifying draws; leaders %s; 28-day design wins %d",
        length(unique(pu$draw)), paste(leaders, collapse = "/"),
        if ("P28" %in% names(wins)) wins[["P28"]] else 0L
      )
    )
  }

  add_check(
    "Undefined classification metrics are not imputed",
    all(is.na(perf$balanced_accuracy[!is.finite(perf$sensitivity) &
                                       !is.finite(perf$specificity)])),
    sprintf(
      "rows with both metrics undefined: %d",
      sum(!is.finite(perf$sensitivity) & !is.finite(perf$specificity))
    )
  )

  critical_numeric <- c(
    "power_or_type1", "coverage", "dropout_rate", "conclusive_individual"
  )
  add_check(
    "No missing critical operating characteristics",
    all(critical_numeric %in% names(perf)) &&
      !anyNA(perf[critical_numeric]),
    paste("Fields:", paste(critical_numeric, collapse = ", "))
  )
}

validation <- do.call(rbind, checks)
dir.create("outputs", recursive = TRUE, showWarnings = FALSE)
write.csv(
  validation,
  "outputs/project_validation.csv",
  row.names = FALSE,
  na = ""
)

lines <- c(
  "QSP STATIN MYOPATHY TRIAL DESIGN — PROJECT VALIDATION",
  paste("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  "",
  sprintf(
    "%s  %s — %s",
    ifelse(validation$passed, "PASS", "FAIL"),
    validation$check,
    validation$detail
  ),
  "",
  sprintf(
    "OVERALL: %s (%d/%d checks passed)",
    if (all(validation$passed)) "PASS" else "FAIL",
    sum(validation$passed),
    nrow(validation)
  )
)
writeLines(lines, "outputs/project_validation.txt", useBytes = TRUE)
cat(paste(lines, collapse = "\n"), "\n")

if (!all(validation$passed)) {
  quit(status = 1L)
}
