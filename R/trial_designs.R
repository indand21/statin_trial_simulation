trial_designs <- function() {
  data.frame(
    design_id = c("A", "B", "C", "D", "E", "F"),
    design_name = c(
      "Original StatinWISE",
      "Short replicated crossover",
      "Abbreviated six-period crossover",
      "Three-condition n-of-1",
      "Adaptive three-condition n-of-1",
      "Parallel-group benchmark"
    ),
    treatment_days = c(56, 28, 28, 28, 28, 56),
    assessment_days = c(7, 28, 28, 28, 28, 56),
    washout_days = c(0, 14, 14, 0, 0, 0),
    periods = c(6, 4, 6, 6, 6, 1),
    baseline_days = c(0, 0, 0, 0, 14, 0),
    adaptive = c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE),
    parallel = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE),
    no_tablet = c(FALSE, FALSE, FALSE, TRUE, TRUE, FALSE),
    stringsAsFactors = FALSE
  )
}

# Full candidate catalogue: the six original designs plus the four refinements
# that were previously appended by refine_design.R and refine_strategic_28.R.
# Those scripts read and rewrote outputs/design_performance_all.csv in place, so
# running either one twice duplicated rows and broke the 432-row audit check.
# Holding every design in one catalogue makes the run idempotent.
all_trial_designs <- function() {
  base <- trial_designs()
  extra <- data.frame(
    design_id = c("G", "H", "I", "J"),
    design_name = c(
      "Strategic 42-day three-condition n-of-1",
      "Strategic 56-day three-condition n-of-1",
      "Adaptive strategic 42-day n-of-1",
      "Strategic 28-day three-condition n-of-1"
    ),
    treatment_days = c(42, 56, 42, 28),
    assessment_days = c(21, 28, 21, 28),
    washout_days = c(0, 0, 0, 0),
    periods = c(6, 6, 6, 6),
    baseline_days = c(14, 14, 14, 14),
    adaptive = c(FALSE, FALSE, TRUE, FALSE),
    parallel = c(FALSE, FALSE, FALSE, FALSE),
    no_tablet = c(TRUE, TRUE, TRUE, TRUE),
    stringsAsFactors = FALSE
  )
  rbind(base, extra)
}

# Sample sizes evaluated per design, preserving the original grid: the six base
# designs at four sizes and the four refinements at three.
design_sample_sizes <- function(design_id) {
  if (design_id %in% c("A", "B", "C", "D", "E", "F")) {
    c(60, 100, 150, 200)
  } else {
    c(100, 150, 200)
  }
}

draw_sequence <- function(design_id) {
  if (design_id == "A") return(sample(rep(c("S", "P"), each = 3)))
  if (design_id == "B") return(sample(rep(c("S", "P"), each = 2)))
  if (design_id == "C") return(sample(rep(c("S", "P"), each = 3)))
  if (design_id == "D") return(sample(rep(c("S", "P", "N"), each = 2)))
  if (design_id %in% c("G", "H", "I", "J")) {
    templates <- list(
      c("S", "N", "P", "S", "N", "P"),
      c("P", "S", "N", "P", "S", "N"),
      c("S", "N", "P", "P", "S", "N"),
      c("P", "S", "N", "S", "N", "P")
    )
    return(templates[[sample(seq_along(templates), 1)]])
  }
  if (design_id == "E") {
    templates <- list(
      c("N", "S", "P", "S", "P", "N"),
      c("N", "P", "S", "P", "S", "N"),
      c("S", "N", "P", "S", "N", "P"),
      c("P", "N", "S", "P", "N", "S")
    )
    return(templates[[sample(seq_along(templates), 1)]])
  }
  sample(c("S", "P"), 1)
}

# Standard deviation of a period mean of AR(1) daily scores.
#
# The exact variance of the mean of n AR(1) observations is
#   Var = sigma^2 / n^2 * [ n + 2 * sum_{k=1}^{n-1} (n-k) rho^k ]
# with the sum in closed form as rho*(n*(1-rho) - (1-rho^n)) / (1-rho)^2.
#
# v1 used the asymptotic design effect n*(1-rho)/(1+rho), which is the n -> Inf
# limit and is materially wrong at the small assessment windows in this design
# set. At 7 assessment days and rho = 0.65 it understated the effective sample
# size by 31%, inflating the period SD by 17% for the StatinWISE reference
# design while costing the 28-day designs only about 3% -- a bias running in
# favour of the designs that were ultimately selected.
period_mean_sd <- function(daily_sd, rho, assessment_days) {
  n <- pmax(1, assessment_days)
  r <- pmin(pmax(rho, 0), 0.999)
  tail_sum <- r * (n * (1 - r) - (1 - r^n)) / (1 - r)^2
  var_mean <- (n + 2 * tail_sum) / n^2
  sqrt(daily_sd^2 * var_mean + 0.28^2)
}

classify_individual <- function(period_data, threshold = 1, probability = 0.95) {
  s <- period_data[period_data$condition == "S", , drop = FALSE]
  p <- period_data[period_data$condition == "P", , drop = FALSE]
  if (nrow(s) < 1 || nrow(p) < 1) {
    return(list(
      delta_hat = NA_real_, delta_se = NA_real_,
      posterior_mean = NA_real_, posterior_sd = NA_real_,
      class = "inconclusive", prob_responder = NA_real_,
      prob_equivalent = NA_real_
    ))
  }

  delta_hat <- mean(s$outcome) - mean(p$outcome)
  delta_se <- sqrt(
    sum(s$outcome_se^2) / nrow(s)^2 +
      sum(p$outcome_se^2) / nrow(p)^2
  )
  delta_se <- pmax(delta_se, 0.12)

  prior_mean <- 0
  prior_sd <- 1.5
  post_var <- 1 / (1 / prior_sd^2 + 1 / delta_se^2)
  post_mean <- post_var * (
    prior_mean / prior_sd^2 + delta_hat / delta_se^2
  )
  post_sd <- sqrt(post_var)
  prob_responder <- 1 - pnorm(threshold, post_mean, post_sd)
  prob_equivalent <- pnorm(
    threshold,
    post_mean,
    post_sd
  ) - pnorm(-threshold, post_mean, post_sd)
  class <- if (prob_responder > probability) {
    "responder"
  } else if (prob_equivalent > probability) {
    "nonresponder"
  } else {
    "inconclusive"
  }
  list(
    delta_hat = delta_hat,
    delta_se = delta_se,
    posterior_mean = post_mean,
    posterior_sd = post_sd,
    class = class,
    prob_responder = prob_responder,
    prob_equivalent = prob_equivalent
  )
}

fresh_period_estimand <- function(patient, design) {
  tmp <- transition_injury(
    injury_start = 0,
    asymptotic_effect = patient$asymptotic_effect,
    onset_half_days = patient$onset_half_scenario,
    repair_half_days = patient$repair_half_scenario,
    condition = "S",
    treatment_days = design$treatment_days,
    assessment_days = design$assessment_days,
    adherence = patient$adherence_scenario
  )
  tmp$mean_state
}

simulate_subject <- function(patient, design, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  sequence <- draw_sequence(design$design_id)
  true_estimand <- fresh_period_estimand(patient, design)

  injury_state <- 0
  calendar_days <- design$baseline_days
  carryover <- numeric(0)
  records <- list()
  dropped <- FALSE
  adaptive_stop <- FALSE

  for (j in seq_along(sequence)) {
    condition <- sequence[j]
    injury_start <- injury_state
    trans <- transition_injury(
      injury_start = injury_state,
      asymptotic_effect = patient$asymptotic_effect,
      onset_half_days = patient$onset_half_scenario,
      repair_half_days = patient$repair_half_scenario,
      condition = condition,
      treatment_days = design$treatment_days,
      assessment_days = design$assessment_days,
      adherence = patient$adherence_scenario
    )
    injury_state <- trans$end_state
    tablet <- as.integer(condition %in% c("S", "P"))
    expected <- patient$baseline_symptom +
      tablet * patient$nocebo_effect +
      trans$mean_state
    outcome_se <- period_mean_sd(
      patient$daily_symptom_sd,
      patient$symptom_rho,
      design$assessment_days
    )
    outcome <- clamp(rnorm(1, expected, outcome_se), 0, 10)

    interval_days <- design$treatment_days +
      ifelse(j < length(sequence), design$washout_days, 0)
    base_hazard <- 0.00135 * patient$dropout_scenario
    symptom_hazard <- 0.00025 * pmax(0, expected - 1)
    p_dropout <- 1 - exp(-(base_hazard + symptom_hazard) * interval_days)
    dropout_this_period <- runif(1) < p_dropout
    observed <- runif(1) > 0.06
    if (dropout_this_period) observed <- observed && runif(1) < 0.55

    if (observed) {
      records[[length(records) + 1]] <- data.frame(
        period = j,
        condition = condition,
        outcome = outcome,
        expected = expected,
        outcome_se = outcome_se,
        injury_start = injury_start,
        injury_mean = trans$mean_state,
        stringsAsFactors = FALSE
      )
    }
    if (patient$asymptotic_effect > 0) {
      carryover <- c(
        carryover,
        pmin(1, injury_start / patient$asymptotic_effect)
      )
    }
    calendar_days <- calendar_days + interval_days

    if (design$washout_days > 0 && j < length(sequence)) {
      injury_state <- injury_state * washout_residual(
        design$washout_days,
        patient$repair_half_scenario
      )
    }
    if (dropout_this_period) {
      dropped <- TRUE
      break
    }

    if (design$adaptive && j == 4) {
      current <- if (length(records)) do.call(rbind, records) else data.frame()
      decision <- classify_individual(current)
      if (decision$class != "inconclusive") {
        adaptive_stop <- TRUE
        break
      }
    }
  }

  period_data <- if (length(records)) {
    do.call(rbind, records)
  } else {
    data.frame(
      period = integer(), condition = character(), outcome = numeric(),
      expected = numeric(), outcome_se = numeric(), injury_start = numeric(),
      injury_mean = numeric()
    )
  }

  if (design$parallel) {
    treatment <- if (nrow(period_data)) period_data$condition[1] else sequence[1]
    outcome <- if (nrow(period_data)) period_data$outcome[1] else NA_real_
    outcome_se <- if (nrow(period_data)) period_data$outcome_se[1] else NA_real_
    decision <- list(
      delta_hat = NA_real_, delta_se = NA_real_,
      posterior_mean = NA_real_, posterior_sd = NA_real_,
      class = "not_estimable", prob_responder = NA_real_,
      prob_equivalent = NA_real_
    )
  } else {
    treatment <- NA_character_
    outcome <- NA_real_
    outcome_se <- NA_real_
    decision <- classify_individual(period_data)
  }

  true_responder <- isTRUE(patient$true_responder)
  correct_class <- if (decision$class == "inconclusive" ||
                         decision$class == "not_estimable") {
    FALSE
  } else if (true_responder) {
    decision$class == "responder"
  } else {
    decision$class == "nonresponder"
  }

  data.frame(
    patient_id = patient$patient_id,
    scenario = patient$scenario,
    design_id = design$design_id,
    delta_hat = decision$delta_hat,
    delta_se = decision$delta_se,
    posterior_mean = decision$posterior_mean,
    posterior_sd = decision$posterior_sd,
    classification = decision$class,
    true_estimand = true_estimand,
    true_responder = true_responder,
    correct_class = correct_class,
    analyzable = if (design$parallel) {
      is.finite(outcome)
    } else {
      is.finite(decision$delta_hat)
    },
    dropped = dropped,
    adaptive_stop = adaptive_stop,
    duration_days = calendar_days,
    periods_observed = nrow(period_data),
    carryover_mean = if (length(carryover)) mean(carryover) else 0,
    carryover_max = if (length(carryover)) max(carryover) else 0,
    treatment = treatment,
    outcome = outcome,
    outcome_se = outcome_se,
    true_nocebo = patient$nocebo_effect,
    nocebo_hat = if (
      any(period_data$condition == "P") &&
        any(period_data$condition == "N")
    ) {
      mean(period_data$outcome[period_data$condition == "P"]) -
        mean(period_data$outcome[period_data$condition == "N"])
    } else {
      NA_real_
    },
    stringsAsFactors = FALSE
  )
}

generate_subject_pool <- function(
    vpop_scenario,
    design,
    pool_size = 5000,
    seed = 7001) {
  set.seed(seed)
  idx <- sample(seq_len(nrow(vpop_scenario)), pool_size, replace = TRUE)
  rows <- vector("list", pool_size)
  for (i in seq_len(pool_size)) {
    rows[[i]] <- simulate_subject(vpop_scenario[idx[i], , drop = FALSE], design)
  }
  do.call(rbind, rows)
}

safe_mean <- function(x) {
  if (!length(x) || all(!is.finite(x))) return(NA_real_)
  mean(x[is.finite(x)])
}

evaluate_trial_sample <- function(sampled, design, scenario, sample_size) {
  if (design$parallel) {
    active <- sampled[sampled$treatment == "S" & is.finite(sampled$outcome), ]
    placebo <- sampled[sampled$treatment == "P" & is.finite(sampled$outcome), ]
    if (nrow(active) >= 5 && nrow(placebo) >= 5) {
      estimate <- mean(active$outcome) - mean(placebo$outcome)
      se <- sqrt(var(active$outcome) / nrow(active) +
                   var(placebo$outcome) / nrow(placebo))
    } else {
      estimate <- se <- NA_real_
    }
    sensitivity <- specificity <- ppv <- npv <- NA_real_
    balanced_accuracy <- 0.5
    conclusive_individual <- 0
    correct_classification <- 0
  } else {
    analyzed <- sampled[sampled$analyzable & is.finite(sampled$delta_hat), ]
    if (nrow(analyzed) >= 5) {
      estimate <- mean(analyzed$delta_hat)
      se <- sd(analyzed$delta_hat) / sqrt(nrow(analyzed))
    } else {
      estimate <- se <- NA_real_
    }
    sensitivity <- if (any(sampled$true_responder)) {
      mean(sampled$classification[sampled$true_responder] == "responder")
    } else {
      NA_real_
    }
    specificity <- if (any(!sampled$true_responder)) {
      mean(sampled$classification[!sampled$true_responder] == "nonresponder")
    } else {
      NA_real_
    }
    balanced_accuracy <- mean(
      c(
        ifelse(is.finite(sensitivity), sensitivity, 1),
        ifelse(is.finite(specificity), specificity, 1)
      )
    )
    ppv <- if (any(sampled$classification == "responder")) {
      mean(sampled$true_responder[sampled$classification == "responder"])
    } else {
      NA_real_
    }
    npv <- if (any(sampled$classification == "nonresponder")) {
      mean(!sampled$true_responder[
        sampled$classification == "nonresponder"
      ])
    } else {
      NA_real_
    }
    conclusive_individual <- mean(
      sampled$classification %in% c("responder", "nonresponder")
    )
    correct_classification <- mean(sampled$correct_class)
  }

  true_mean <- mean(sampled$true_estimand)
  nocebo_rmse <- if (any(is.finite(sampled$nocebo_hat))) {
    valid_nocebo <- is.finite(sampled$nocebo_hat)
    sqrt(mean((sampled$nocebo_hat[valid_nocebo] -
      sampled$true_nocebo[valid_nocebo])^2))
  } else {
    NA_real_
  }
  ci_low <- estimate - 1.96 * se
  ci_high <- estimate + 1.96 * se
  data.frame(
    scenario = scenario,
    design_id = design$design_id,
    sample_size = sample_size,
    estimate = estimate,
    standard_error = se,
    true_mean = true_mean,
    bias = estimate - true_mean,
    squared_error = (estimate - true_mean)^2,
    coverage = is.finite(ci_low) && ci_low <= true_mean && ci_high >= true_mean,
    rejects_null = is.finite(ci_low) && ci_low > 0,
    equivalence = is.finite(ci_low) && ci_low > -0.25 && ci_high < 0.25,
    sensitivity = sensitivity,
    specificity = specificity,
    balanced_accuracy = balanced_accuracy,
    ppv = ppv,
    npv = npv,
    conclusive_individual = conclusive_individual,
    correct_classification = correct_classification,
    analyzable_rate = mean(sampled$analyzable),
    dropout_rate = mean(sampled$dropped),
    adaptive_stop_rate = mean(sampled$adaptive_stop),
    mean_duration_months = mean(sampled$duration_days) / 30.44,
    participant_months = sample_size * mean(sampled$duration_days) / 30.44,
    carryover_mean = mean(sampled$carryover_mean),
    carryover_gt_5pct = mean(sampled$carryover_max > 0.05),
    nocebo_rmse = nocebo_rmse,
    stringsAsFactors = FALSE
  )
}

evaluate_design_pool <- function(
    pool,
    design,
    scenario,
    sample_sizes = c(60, 100, 150, 200),
    n_replicates = 1000,
    seed = 9001) {
  set.seed(seed)
  results <- vector("list", length(sample_sizes) * n_replicates)
  z <- 1
  for (n in sample_sizes) {
    for (r in seq_len(n_replicates)) {
      sampled <- pool[
        sample(seq_len(nrow(pool)), n, replace = TRUE),
        ,
        drop = FALSE
      ]
      row <- evaluate_trial_sample(sampled, design, scenario, n)
      row$replicate <- r
      results[[z]] <- row
      z <- z + 1
    }
  }
  do.call(rbind, results)
}

summarize_trial_performance <- function(trials) {
  keys <- interaction(
    trials$scenario,
    trials$design_id,
    trials$sample_size,
    drop = TRUE
  )
  groups <- split(trials, keys)
  out <- lapply(groups, function(x) {
    data.frame(
      scenario = x$scenario[1],
      design_id = x$design_id[1],
      sample_size = x$sample_size[1],
      bias = safe_mean(x$bias),
      rmse = sqrt(safe_mean(x$squared_error)),
      coverage = safe_mean(x$coverage),
      power_or_type1 = safe_mean(x$rejects_null),
      equivalence_probability = safe_mean(x$equivalence),
      sensitivity = safe_mean(x$sensitivity),
      specificity = safe_mean(x$specificity),
      balanced_accuracy = safe_mean(x$balanced_accuracy),
      ppv = safe_mean(x$ppv),
      npv = safe_mean(x$npv),
      conclusive_individual = safe_mean(x$conclusive_individual),
      correct_classification = safe_mean(x$correct_classification),
      analyzable_rate = safe_mean(x$analyzable_rate),
      dropout_rate = safe_mean(x$dropout_rate),
      adaptive_stop_rate = safe_mean(x$adaptive_stop_rate),
      mean_duration_months = safe_mean(x$mean_duration_months),
      participant_months = safe_mean(x$participant_months),
      carryover_mean = safe_mean(x$carryover_mean),
      carryover_gt_5pct = safe_mean(x$carryover_gt_5pct),
      nocebo_rmse = safe_mean(x$nocebo_rmse),
      # Operating characteristics of the section 9 adjusted analysis, reported
      # alongside those of the naive complete-case estimator.
      adjusted_bias = safe_mean(x$adjusted_bias),
      adjusted_rmse = sqrt(safe_mean(x$adjusted_squared_error)),
      adjusted_coverage = safe_mean(x$adjusted_coverage),
      adjusted_power_or_type1 = safe_mean(x$adjusted_rejects_null),
      adjusted_estimable_rate = safe_mean(x$adjusted_estimable),
      # Same quantities against the sustained-use estimand.
      bias_sustained = safe_mean(x$bias_sustained),
      coverage_sustained = safe_mean(x$coverage_sustained),
      adjusted_bias_sustained = safe_mean(x$adjusted_bias_sustained),
      adjusted_rmse_sustained = sqrt(
        safe_mean(x$adjusted_squared_error_sustained)
      ),
      adjusted_coverage_sustained = safe_mean(x$adjusted_coverage_sustained),
      true_mean_28day = safe_mean(x$true_mean),
      true_mean_sustained = safe_mean(x$true_mean_sustained),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, out)
}

