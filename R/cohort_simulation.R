# Vectorised cohort simulation.
#
# Replaces the frozen-pool bootstrap in evaluate_design_pool(). Each replicated
# trial now receives an independently simulated cohort, so bias, coverage, and
# rejection rates are Monte Carlo operating characteristics rather than
# properties of one resampled pool.
#
# The statistical model is unchanged: the per-period transition, symptom
# observation, dropout, adherence, carryover, and classification rules are the
# same as in simulate_subject(). Only the loop structure differs, so that a
# whole cohort is advanced one period at a time instead of one subject at a
# time. Vectorisation is what makes independent replication affordable;
# simulate_subject() costs about 4.8 ms per participant, which would put a full
# re-run at roughly 78 hours.

transition_injury_vec <- function(
    injury_start,
    asymptotic_effect,
    onset_half_days,
    repair_half_days,
    condition,
    treatment_days,
    assessment_days,
    adherence) {
  assessment_days <- pmin(assessment_days, treatment_days)
  t0 <- treatment_days - assessment_days
  t1 <- treatment_days
  on_statin <- condition == "S"

  target <- asymptotic_effect * adherence
  k_on <- log(2) / onset_half_days
  end_on <- target + (injury_start - target) * exp(-k_on * treatment_days)
  mean_on <- target +
    (injury_start - target) *
      (exp(-k_on * t0) - exp(-k_on * t1)) / (k_on * assessment_days)

  k_off <- log(2) / repair_half_days
  end_off <- injury_start * exp(-k_off * treatment_days)
  mean_off <- injury_start *
    (exp(-k_off * t0) - exp(-k_off * t1)) / (k_off * assessment_days)

  # Weight with which injury carried into the period contributes to the mean
  # over the assessment window. For designs that assess only the tail of a
  # period, injury at period start is a poor proxy for the carryover actually
  # present while symptoms are being recorded.
  decay_on <- (exp(-k_on * t0) - exp(-k_on * t1)) / (k_on * assessment_days)
  decay_off <- (exp(-k_off * t0) - exp(-k_off * t1)) / (k_off * assessment_days)

  list(
    end_state = pmax(0, ifelse(on_statin, end_on, end_off)),
    mean_state = pmax(0, ifelse(on_statin, mean_on, mean_off)),
    carry_weight = ifelse(on_statin, decay_on, decay_off)
  )
}

# Sequence specification.
#
# Originally this dispatched on the literal design_id, which meant any design
# outside the hand-written A-J catalogue silently fell through to a
# single-period parallel sequence. That made it impossible to search the design
# space without editing this function. Designs may now carry an explicit
# sequence_type, and unrecognised identifiers are resolved from design
# structure (number of periods, presence of a no-tablet condition) rather than
# by name.
sequence_spec <- function(design) {
  templates_gj <- list(
    c("S", "N", "P", "S", "N", "P"),
    c("P", "S", "N", "P", "S", "N"),
    c("S", "N", "P", "P", "S", "N"),
    c("P", "S", "N", "S", "N", "P")
  )
  templates_e <- list(
    c("N", "S", "P", "S", "P", "N"),
    c("N", "P", "S", "P", "S", "N"),
    c("S", "N", "P", "S", "N", "P"),
    c("P", "N", "S", "P", "N", "S")
  )

  if (is.character(design)) {
    design_id <- design
    stype <- NA_character_
    n_per <- NA_integer_
    no_tablet <- NA
    parallel <- FALSE
  } else {
    design_id <- design$design_id[[1]]
    stype <- if ("sequence_type" %in% names(design)) {
      as.character(design$sequence_type[[1]])
    } else {
      NA_character_
    }
    n_per <- if ("periods" %in% names(design)) design$periods[[1]] else NA
    no_tablet <- if ("no_tablet" %in% names(design)) {
      isTRUE(design$no_tablet[[1]])
    } else {
      NA
    }
    parallel <- isTRUE(design$parallel[[1]])
  }

  # Balanced strategic pattern for an arbitrary number of periods: repeat the
  # S-N-P motif and offer its cyclic rotations, which keeps treatment and
  # period balanced and never places two statin periods adjacent.
  strategic <- function(k) {
    motif <- c("S", "N", "P")
    base <- rep(motif, length.out = k)
    lapply(seq_along(motif), function(i) {
      rep(motif[c(i:3, seq_len(i - 1))], length.out = k)
    })
  }

  if (!is.na(stype) && nzchar(stype)) {
    if (stype == "single") return(list(kind = "single", items = c("S", "P")))
    if (stype == "perm2") {
      return(list(kind = "perm", items = rep(c("S", "P"), each = n_per / 2)))
    }
    if (stype == "perm3") {
      return(list(kind = "perm", items = rep(c("S", "P", "N"), each = n_per / 3)))
    }
    if (stype == "strategic3") {
      return(list(
        kind = "template",
        templates = if (n_per == 6) templates_gj else strategic(n_per)
      ))
    }
    if (stype == "adaptive3") {
      return(list(kind = "template", templates = templates_e))
    }
  }

  if (design_id == "A") return(list(kind = "perm", items = rep(c("S", "P"), each = 3)))
  if (design_id == "B") return(list(kind = "perm", items = rep(c("S", "P"), each = 2)))
  if (design_id == "C") return(list(kind = "perm", items = rep(c("S", "P"), each = 3)))
  if (design_id == "D") return(list(kind = "perm", items = rep(c("S", "P", "N"), each = 2)))
  if (design_id == "E") return(list(kind = "template", templates = templates_e))
  if (design_id %in% c("G", "H", "I", "J")) {
    return(list(kind = "template", templates = templates_gj))
  }

  # Structural fallback for designs not in the original catalogue.
  if (parallel || identical(n_per, 1)) {
    return(list(kind = "single", items = c("S", "P")))
  }
  if (isTRUE(no_tablet) && !is.na(n_per) && n_per %% 3 == 0) {
    return(list(kind = "template", templates = strategic(n_per)))
  }
  if (!is.na(n_per) && n_per %% 2 == 0) {
    return(list(kind = "perm", items = rep(c("S", "P"), each = n_per / 2)))
  }
  list(kind = "single", items = c("S", "P"))
}

draw_sequences <- function(design, n) {
  spec <- sequence_spec(design)
  if (spec$kind == "perm") {
    items <- spec$items
    k <- length(items)
    # Sort positions by (row, uniform) to obtain one random permutation per row.
    ord <- order(rep(seq_len(n), each = k), runif(n * k))
    matrix(rep(items, times = n)[ord], nrow = n, byrow = TRUE)
  } else if (spec$kind == "template") {
    tmat <- do.call(rbind, spec$templates)
    tmat[sample(seq_len(nrow(tmat)), n, replace = TRUE), , drop = FALSE]
  } else {
    matrix(sample(spec$items, n, replace = TRUE), nrow = n, ncol = 1)
  }
}

# Column-wise helpers over an (n_per_trial x n_replicates) matrix.
col_mean_masked <- function(x, mask) {
  cnt <- colSums(mask)
  out <- colSums(x * mask) / cnt
  out[cnt == 0] <- NA_real_
  out
}

col_sd_masked <- function(x, mask) {
  cnt <- colSums(mask)
  s1 <- colSums(x * mask)
  s2 <- colSums(x * x * mask)
  v <- (s2 - s1 * s1 / cnt) / (cnt - 1)
  out <- sqrt(pmax(0, v))
  out[cnt < 2] <- NA_real_
  out
}

# Bayesian individual classification, vectorised over participants.
# Identical prior and decision rule to classify_individual().
classify_cohort <- function(
    outcome, cond, se, observed,
    threshold = 1,
    probability = 0.95,
    max_period = NULL) {
  n_per <- ncol(outcome)
  use <- observed
  if (!is.null(max_period) && max_period < n_per) {
    use[, (max_period + 1):n_per] <- FALSE
  }
  s_mask <- use & (cond == "S")
  p_mask <- use & (cond == "P")
  n_s <- rowSums(s_mask)
  n_p <- rowSums(p_mask)

  o <- outcome
  o[is.na(o)] <- 0
  v <- se * se
  v[is.na(v)] <- 0

  mean_s <- rowSums(o * s_mask) / n_s
  mean_p <- rowSums(o * p_mask) / n_p
  delta_hat <- mean_s - mean_p
  delta_se <- sqrt(
    rowSums(v * s_mask) / n_s^2 + rowSums(v * p_mask) / n_p^2
  )
  delta_se <- pmax(delta_se, 0.12)

  estimable <- n_s >= 1 & n_p >= 1
  delta_hat[!estimable] <- NA_real_
  delta_se[!estimable] <- NA_real_

  prior_mean <- 0
  prior_sd <- 1.5
  post_var <- 1 / (1 / prior_sd^2 + 1 / delta_se^2)
  post_mean <- post_var * (prior_mean / prior_sd^2 + delta_hat / delta_se^2)
  post_sd <- sqrt(post_var)
  prob_responder <- 1 - pnorm(threshold, post_mean, post_sd)
  prob_equivalent <- pnorm(threshold, post_mean, post_sd) -
    pnorm(-threshold, post_mean, post_sd)

  class <- rep("inconclusive", nrow(outcome))
  class[!is.na(prob_equivalent) & prob_equivalent > probability] <- "nonresponder"
  class[!is.na(prob_responder) & prob_responder > probability] <- "responder"

  list(
    delta_hat = delta_hat,
    delta_se = delta_se,
    posterior_mean = post_mean,
    posterior_sd = post_sd,
    class = class
  )
}

# Reference estimand.
#
# Previously fresh_period_estimand() evaluated each participant's true effect
# over that design's own assessment window, so designs were scored against
# different truths (0.186 for design A versus 0.099 for design D at 10%
# susceptible). A single reference window is now used for every design, which
# makes bias and power comparable across the design set.
ESTIMAND_REFERENCE <- list(treatment_days = 28, assessment_days = 28)

# Residual injury is scored against the clinically relevant symptom threshold
# rather than against each participant's own effect size.
CARRYOVER_REFERENCE <- 1

reference_estimand <- function(patients, reference = ESTIMAND_REFERENCE) {
  transition_injury_vec(
    injury_start = 0,
    asymptotic_effect = patients$asymptotic_effect,
    onset_half_days = patients$onset_half_scenario,
    repair_half_days = patients$repair_half_scenario,
    condition = rep("S", nrow(patients)),
    treatment_days = reference$treatment_days,
    assessment_days = reference$assessment_days,
    adherence = patients$adherence_scenario
  )$mean_state
}

# Simulate a whole cohort. Returns per-participant vectors in a data.frame with
# the same columns simulate_subject() produced.
simulate_cohort <- function(patients, design, reference = ESTIMAND_REFERENCE) {
  n <- nrow(patients)
  seq_mat <- draw_sequences(design, n)
  n_per <- ncol(seq_mat)

  injury_state <- rep(0, n)
  calendar_days <- rep(design$baseline_days, n)
  active <- rep(TRUE, n)
  dropped <- rep(FALSE, n)
  adaptive_stop <- rep(FALSE, n)
  carry_sum <- rep(0, n)
  carry_cnt <- rep(0L, n)
  carry_max <- rep(0, n)

  outcome_mat <- matrix(NA_real_, n, n_per)
  se_mat <- matrix(NA_real_, n, n_per)
  obs_mat <- matrix(FALSE, n, n_per)
  # Residual injury carried into each period, retained per period so the
  # adjusted analysis can regress on it rather than only report it.
  carry_mat <- matrix(0, n, n_per)

  outcome_se_i <- period_mean_sd(
    patients$daily_symptom_sd,
    patients$symptom_rho,
    design$assessment_days
  )

  for (j in seq_len(n_per)) {
    if (!any(active)) break
    cond <- seq_mat[, j]
    injury_start <- injury_state

    trans <- transition_injury_vec(
      injury_start = injury_state,
      asymptotic_effect = patients$asymptotic_effect,
      onset_half_days = patients$onset_half_scenario,
      repair_half_days = patients$repair_half_scenario,
      condition = cond,
      treatment_days = design$treatment_days,
      assessment_days = design$assessment_days,
      adherence = patients$adherence_scenario
    )
    new_state <- ifelse(active, trans$end_state, injury_state)

    tablet <- as.integer(cond %in% c("S", "P"))
    expected <- patients$baseline_symptom +
      tablet * patients$nocebo_effect +
      trans$mean_state
    outcome <- pmin(pmax(rnorm(n, expected, outcome_se_i), 0), 10)

    interval_days <- design$treatment_days +
      if (j < n_per) design$washout_days else 0
    base_hazard <- 0.00135 * patients$dropout_scenario
    symptom_hazard <- 0.00025 * pmax(0, expected - 1)
    p_dropout <- 1 - exp(-(base_hazard + symptom_hazard) * interval_days)
    drop_now <- (runif(n) < p_dropout) & active
    observed <- (runif(n) > 0.06)
    partial <- runif(n) < 0.55
    observed <- ifelse(drop_now, observed & partial, observed) & active

    outcome_mat[, j] <- ifelse(observed, outcome, NA_real_)
    se_mat[, j] <- ifelse(observed, outcome_se_i, NA_real_)
    obs_mat[, j] <- observed

    # Residual injury carried into this period, expressed against the
    # clinically relevant 1-point threshold. Previously this was divided by
    # each participant's own asymptotic effect, so a non-responder carrying
    # 0.05 points scored the same as a responder carrying 2.5 points, and it
    # was skipped entirely when the effect was zero -- handing every design a
    # free carryover score under the null.
    cval <- pmin(1, injury_start / CARRYOVER_REFERENCE)
    # Regressor for the adjusted analysis: the carried-in injury actually
    # expressed during the assessment window, not merely present at period
    # start. Using period-start injury degraded coverage badly for designs that
    # assess only the tail of a period (design H, 28 of 56 days: 0.78 -> 0.50).
    carry_mat[, j] <- ifelse(active, injury_start * trans$carry_weight, 0)
    carry_sum <- carry_sum + ifelse(active, cval, 0)
    carry_cnt <- carry_cnt + as.integer(active)
    carry_max <- pmax(carry_max, ifelse(active, cval, 0))

    calendar_days <- calendar_days + ifelse(active, interval_days, 0)

    if (design$washout_days > 0 && j < n_per) {
      new_state <- ifelse(
        active,
        new_state * washout_residual(
          design$washout_days,
          patients$repair_half_scenario
        ),
        new_state
      )
    }
    injury_state <- new_state

    dropped <- dropped | drop_now
    active <- active & !drop_now

    if (isTRUE(design$adaptive) && j == 4 && any(active)) {
      interim <- classify_cohort(
        outcome_mat, seq_mat, se_mat, obs_mat,
        max_period = 4
      )
      stop_now <- active & interim$class != "inconclusive"
      adaptive_stop <- adaptive_stop | stop_now
      active <- active & !stop_now
    }
  }

  if (isTRUE(design$parallel)) {
    treatment <- seq_mat[, 1]
    outcome1 <- outcome_mat[, 1]
    se1 <- se_mat[, 1]
    decision <- list(
      delta_hat = rep(NA_real_, n), delta_se = rep(NA_real_, n),
      posterior_mean = rep(NA_real_, n), posterior_sd = rep(NA_real_, n),
      class = rep("not_estimable", n)
    )
    analyzable <- is.finite(outcome1)
  } else {
    treatment <- rep(NA_character_, n)
    outcome1 <- rep(NA_real_, n)
    se1 <- rep(NA_real_, n)
    decision <- classify_cohort(outcome_mat, seq_mat, se_mat, obs_mat)
    analyzable <- is.finite(decision$delta_hat)
  }

  true_responder <- as.logical(patients$true_responder)
  true_responder[is.na(true_responder)] <- FALSE
  conclusive <- decision$class %in% c("responder", "nonresponder")
  correct_class <- conclusive &
    ((true_responder & decision$class == "responder") |
      (!true_responder & decision$class == "nonresponder"))

  p_mask <- obs_mat & (seq_mat == "P")
  n_mask <- obs_mat & (seq_mat == "N")
  o <- outcome_mat
  o[is.na(o)] <- 0
  np <- rowSums(p_mask)
  nn <- rowSums(n_mask)
  nocebo_hat <- ifelse(
    np > 0 & nn > 0,
    rowSums(o * p_mask) / np - rowSums(o * n_mask) / nn,
    NA_real_
  )

  out <- data.frame(
    patient_id = patients$patient_id,
    scenario = patients$scenario,
    design_id = design$design_id,
    delta_hat = decision$delta_hat,
    delta_se = decision$delta_se,
    posterior_mean = decision$posterior_mean,
    posterior_sd = decision$posterior_sd,
    classification = decision$class,
    # Two estimands are carried, and every design is scored against both.
    #   true_estimand           28-day exposure effect: what a 28-day
    #                           rechallenge period actually delivers.
    #   true_estimand_sustained symptom increase under indefinite use, the
    #                           clinically meaningful quantity.
    # They differ because a finite period captures only part of the asymptote:
    # with onset half-lives near 10-14 days a 28-day period reaches roughly
    # 75-85% of it, a 56-day period roughly 95%. Scoring every design against a
    # single 28-day reference makes long-period designs look biased upward,
    # while scoring against the asymptote makes short-period designs look biased
    # downward. Both are real and both are reported.
    true_estimand = reference_estimand(patients, reference),
    true_estimand_sustained = patients$asymptotic_effect *
      patients$adherence_scenario,
    true_responder = true_responder,
    correct_class = correct_class,
    analyzable = analyzable,
    dropped = dropped,
    adaptive_stop = adaptive_stop,
    duration_days = calendar_days,
    periods_observed = rowSums(obs_mat),
    carryover_mean = ifelse(carry_cnt > 0, carry_sum / carry_cnt, 0),
    carryover_max = carry_max,
    treatment = treatment,
    outcome = outcome1,
    outcome_se = se1,
    true_nocebo = patients$nocebo_effect,
    nocebo_hat = nocebo_hat,
    stringsAsFactors = FALSE
  )

  # Period-level data, carried alongside the participant summary so that the
  # adjusted analysis can fit period, previous-treatment, and carryover terms.
  attr(out, "periods") <- list(
    outcome = outcome_mat,
    condition = seq_mat,
    observed = obs_mat,
    carryover = carry_mat,
    n_periods = n_per
  )
  out
}
