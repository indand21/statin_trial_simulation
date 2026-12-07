# Multi-criteria utility weights. These are prespecified values, not elicited
# ones; the manuscript must state them and report their sensitivity.
UTILITY_WEIGHTS <- c(
  population_score = 0.17,
  individual_score = 0.28,
  coverage_used = 0.08,
  conclusive_individual = 0.08,
  nocebo_score = 0.08,
  cost_score = 0.12,
  dropout_score = 0.08,
  carryover_score = 0.09,
  analyzable_rate = 0.02
)

# Fixed burden ceiling, in participant-months, used to scale the cost score.
# The previous code normalised by the maximum participant-months present in the
# table, which made every utility and rank a property of the candidate set:
# appending designs G-J retroactively moved design D at N=150 from 0.4225
# (rank 5) to 0.4251 (rank 4). A fixed reference keeps configurations
# comparable across runs.
COST_REFERENCE_MONTHS <- 2000
NOCEBO_RMSE_REFERENCE <- 1.5

add_design_utility <- function(
    performance, designs = trial_designs(), analysis = "adjusted",
    weights = UTILITY_WEIGHTS) {
  x <- merge(performance, designs, by = "design_id", all.x = TRUE)

  # Designs are scored under the analysis the protocol actually recommends.
  # Ranking on the naive complete-case estimator would repeat v1's error of
  # characterising designs with an analysis nobody proposes to use. Parallel
  # designs have no within-participant contrast, so they retain the naive
  # columns; "naive" is available as a sensitivity setting.
  use_adjusted <- analysis == "adjusted" &&
    all(c("adjusted_power_or_type1", "adjusted_coverage") %in% names(x))
  if (use_adjusted) {
    x$power_used <- ifelse(
      is.finite(x$adjusted_power_or_type1) & !x$parallel,
      x$adjusted_power_or_type1, x$power_or_type1
    )
    # Coverage is scored against the sustained-use estimand, which is the
    # primary one: it is the clinically meaningful quantity and is
    # design-independent. Coverage against the 28-day exposure estimand is
    # retained in the performance table as the secondary reporting.
    cov_primary <- if ("adjusted_coverage_sustained" %in% names(x)) {
      x$adjusted_coverage_sustained
    } else {
      x$adjusted_coverage
    }
    cov_fallback <- if ("coverage_sustained" %in% names(x)) {
      x$coverage_sustained
    } else {
      x$coverage
    }
    x$coverage_used <- ifelse(
      is.finite(cov_primary) & !x$parallel, cov_primary, cov_fallback
    )
  } else {
    x$power_used <- x$power_or_type1
    x$coverage_used <- x$coverage
  }

  x$population_score <- ifelse(
    x$scenario == "null",
    1 - x$power_used,
    x$power_used
  )

  # Use balanced accuracy where both classes are present, and whichever of
  # sensitivity or specificity is estimable otherwise. Scenarios with no true
  # responders (null, homogeneous_small) yield specificity. The previous code
  # asked for sensitivity in homogeneous_small, where it is undefined, and then
  # collapsed the resulting NA to 0 -- silently zeroing the most heavily
  # weighted component for every design in that scenario.
  both <- is.finite(x$sensitivity) & is.finite(x$specificity)
  x$individual_score <- ifelse(
    x$parallel, 0,
    ifelse(
      both, (x$sensitivity + x$specificity) / 2,
      ifelse(
        is.finite(x$specificity), x$specificity,
        ifelse(is.finite(x$sensitivity), x$sensitivity, NA_real_)
      )
    )
  )

  x$nocebo_score <- ifelse(
    x$no_tablet & is.finite(x$nocebo_rmse),
    pmax(0, 1 - x$nocebo_rmse / NOCEBO_RMSE_REFERENCE),
    0
  )
  x$cost_score <- pmax(0, 1 - x$participant_months / COST_REFERENCE_MONTHS)
  x$dropout_score <- 1 - x$dropout_rate
  x$carryover_score <- 1 - x$carryover_gt_5pct

  # Weighted mean over the components that are defined, so an undefined
  # component drops out instead of scoring zero.
  comp <- as.matrix(x[, names(weights), drop = FALSE])
  w <- matrix(
    weights, nrow = nrow(comp), ncol = length(weights),
    byrow = TRUE
  )
  ok <- is.finite(comp)
  comp[!ok] <- 0
  w_avail <- rowSums(w * ok)
  x$utility <- ifelse(w_avail > 0, rowSums(comp * w * ok) / w_avail, NA_real_)
  x
}

# Weighting of the mean and the 10th-percentile utility across scenarios. Like
# the component weights, these are prespecified rather than elicited, and are
# varied in the weight-sensitivity analysis.
ROBUSTNESS_MEAN_WEIGHT <- 0.70

rank_designs_robustly <- function(
    utility_table, mean_weight = ROBUSTNESS_MEAN_WEIGHT) {
  config_id <- interaction(
    utility_table$design_id,
    utility_table$sample_size,
    drop = TRUE
  )
  groups <- split(utility_table, config_id)
  ranking <- lapply(groups, function(x) {
    data.frame(
      design_id = x$design_id[1],
      design_name = x$design_name[1],
      sample_size = x$sample_size[1],
      mean_utility = mean(x$utility, na.rm = TRUE),
      p10_utility = as.numeric(quantile(x$utility, 0.10, na.rm = TRUE)),
      minimum_utility = min(x$utility, na.rm = TRUE),
      mean_population_score = mean(x$population_score, na.rm = TRUE),
      mean_individual_score = mean(x$individual_score, na.rm = TRUE),
      mean_nocebo_score = mean(x$nocebo_score, na.rm = TRUE),
      mean_participant_months = mean(x$participant_months, na.rm = TRUE),
      mean_dropout_rate = mean(x$dropout_rate, na.rm = TRUE),
      mean_carryover_gt_5pct = mean(x$carryover_gt_5pct, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  ranking <- do.call(rbind, ranking)
  ranking$robust_utility <- mean_weight * ranking$mean_utility +
    (1 - mean_weight) * ranking$p10_utility
  ranking <- ranking[
    order(-ranking$robust_utility, ranking$mean_participant_months),
    ,
    drop = FALSE
  ]
  ranking$rank <- seq_len(nrow(ranking))
  rownames(ranking) <- NULL
  ranking
}

washout_analysis <- function(vpop) {
  days <- c(0, 7, 14, 21, 28, 42, 56, 84, 112, 168, 224)
  rows <- lapply(days, function(d) {
    residual <- washout_residual(d, vpop$repair_half_days)
    data.frame(
      washout_days = d,
      median_residual = median(residual),
      p90_residual = as.numeric(quantile(residual, 0.90)),
      p95_residual = as.numeric(quantile(residual, 0.95)),
      proportion_below_5pct = mean(residual < 0.05),
      proportion_below_10pct = mean(residual < 0.10),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

global_sensitivity_analysis <- function(n = 3000, seed = 8128) {
  set.seed(seed)
  u <- randomLHS(n, 8)
  pars <- data.frame(
    asymptotic_effect = qlnorm(u[, 1], log(1.6), 0.35),
    onset_half_days = qunif(u[, 2], 7, 35),
    repair_half_days = qlnorm(u[, 3], log(14), 0.70),
    daily_sd = qunif(u[, 4], 0.45, 1.8),
    rho = qunif(u[, 5], 0.30, 0.85),
    nocebo_effect = qunif(u[, 6], 0.1, 1.6),
    adherence = qbeta(u[, 7], 8, 2),
    assessment_days = qunif(u[, 8], 7, 28)
  )
  pars$effect_at_day28 <- pars$asymptotic_effect * pars$adherence *
    (1 - exp(-log(2) * 28 / pars$onset_half_days))
  pars$residual_after_28 <- exp(
    -log(2) * 28 / pars$repair_half_days
  )
  # Exact standard deviation of a period mean of first-order autoregressive
  # scores, the same function the trial simulator uses. Corrected in
  # revision 1: this screen previously used the large-sample design effect,
  # which trial_designs.R documents as materially wrong for short windows.
  period_sd <- period_mean_sd(pars$daily_sd, pars$rho, pars$assessment_days)
  pars$classification_signal <- pars$effect_at_day28 /
    sqrt(2 * period_sd^2 / 2)
  pars$dropout_risk_6mo <- 1 - exp(
    -(0.00135 + 0.00025 *
        pmax(0, 0.80 + pars$nocebo_effect +
          pars$effect_at_day28 - 1)) * 182
  )

  inputs <- c(
    "asymptotic_effect", "onset_half_days", "repair_half_days",
    "daily_sd", "rho", "nocebo_effect", "adherence", "assessment_days"
  )
  endpoints <- c(
    "effect_at_day28", "residual_after_28",
    "classification_signal", "dropout_risk_6mo"
  )
  rows <- list()
  z <- 1
  for (endpoint in endpoints) {
    for (input in inputs) {
      rows[[z]] <- data.frame(
        endpoint = endpoint,
        parameter = input,
        spearman_rho = cor(
          pars[[input]],
          pars[[endpoint]],
          method = "spearman"
        ),
        normalized_sensitivity = coef(
          lm(scale(pars[[endpoint]]) ~ scale(pars[[input]]))
        )[2],
        stringsAsFactors = FALSE
      )
      z <- z + 1
    }
  }
  list(samples = pars, indices = do.call(rbind, rows))
}

select_model_derived_washout <- function(washout_table, target = 0.90) {
  eligible <- washout_table[
    washout_table$proportion_below_5pct >= target,
    ,
    drop = FALSE
  ]
  if (!nrow(eligible)) return(max(washout_table$washout_days))
  min(eligible$washout_days)
}

