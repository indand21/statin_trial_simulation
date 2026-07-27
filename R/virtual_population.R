library(lhs)

clamp <- function(x, lower, upper) pmin(upper, pmax(lower, x))

generate_vpop <- function(
    n_candidates = 50000,
    n_vpop = 5000,
    seed = 20260725) {
  set.seed(seed)
  # Columns 15 and 16 carry the dropout multiplier and the recovery latent.
  # Both previously reused earlier columns, which made dropout a deterministic
  # function of exposure and made slow recovery a deterministic function of
  # responder status.
  lhs_draw <- randomLHS(n_candidates, 16)
  qn <- function(u, meanlog, sdlog) qlnorm(u, meanlog, sdlog)

  candidates <- data.frame(
    candidate_id = seq_len(n_candidates),
    age = clamp(qnorm(lhs_draw[, 1], 69, 9), 45, 88),
    female = as.integer(lhs_draw[, 2] < 0.43),
    body_mass_kg = clamp(qnorm(lhs_draw[, 3], 79, 15), 45, 135),
    pk_multiplier = qn(lhs_draw[, 4], 0, 0.42),
    lactone_ratio = qn(lhs_draw[, 5], log(2.5), 0.45),
    baseline_symptom = clamp(qnorm(lhs_draw[, 6], 0.80, 0.55), 0, 4),
    nocebo_effect = clamp(qnorm(lhs_draw[, 7], 0.74, 0.45), 0, 3),
    daily_symptom_sd = clamp(qn(lhs_draw[, 8], log(0.95), 0.30), 0.35, 2.5),
    symptom_rho = clamp(qnorm(lhs_draw[, 9], 0.65, 0.10), 0.25, 0.90),
    onset_half_days = clamp(qn(lhs_draw[, 10], log(14), 0.40), 5, 45),
    repair_half_days = clamp(qn(lhs_draw[, 11], log(12), 0.55), 3, 60),
    adherence = clamp(qbeta(lhs_draw[, 12], 12, 1.8), 0.45, 1),
    activity_index = clamp(qn(lhs_draw[, 13], 0, 0.35), 0.40, 2.5),
    latent_risk = lhs_draw[, 14],
    recovery_latent = lhs_draw[, 16],
    stringsAsFactors = FALSE
  )

  # A small slow-recovery subpopulation is retained explicitly.
  #
  # This is now indexed on its own latent draw. Previously it thresholded
  # latent_risk, the same variable that defines responder status, so at a 5%
  # responder prevalence every true responder was also, deterministically, a
  # slow-washout patient. That coupling drove the carryover and washout results
  # and was documented nowhere. Independent draws are the neutral default; a
  # deliberate positive association can be reintroduced here if it is argued
  # for biologically and stated in the manuscript.
  slow_tail <- candidates$recovery_latent > 0.95
  candidates$repair_half_days[slow_tail] <- clamp(
    candidates$repair_half_days[slow_tail] * 4.5,
    30,
    90
  )

  candidates$exposure_risk <- scale(
    log(candidates$pk_multiplier) +
      0.60 * log(candidates$lactone_ratio / 2.5)
  )[, 1]
  candidates$dropout_multiplier <- clamp(
    qn(lhs_draw[, 15], 0, 0.30),
    0.45,
    2.5
  )

  physiologic <- with(
    candidates,
    age >= 45 & age <= 88 &
      body_mass_kg >= 45 & body_mass_kg <= 135 &
      pk_multiplier > 0.20 & pk_multiplier < 4.5 &
      lactone_ratio > 0.7 & lactone_ratio < 12 &
      repair_half_days >= 3 & repair_half_days <= 90 &
      onset_half_days >= 5 & onset_half_days <= 45
  )
  plausible <- candidates[physiologic, , drop = FALSE]

  # Stratified selection preserves the exposure and slow-recovery tails.
  plausible$risk_stratum <- cut(
    plausible$latent_risk,
    breaks = c(0, 0.50, 0.80, 0.95, 1),
    include.lowest = TRUE,
    labels = FALSE
  )
  per_stratum <- round(
    n_vpop * prop.table(table(plausible$risk_stratum))
  )
  selected <- do.call(
    rbind,
    lapply(seq_along(per_stratum), function(k) {
      rows <- which(plausible$risk_stratum == k)
      plausible[sample(rows, min(length(rows), per_stratum[k])), , drop = FALSE]
    })
  )
  if (nrow(selected) < n_vpop) {
    remaining <- setdiff(seq_len(nrow(plausible)), match(
      selected$candidate_id,
      plausible$candidate_id
    ))
    selected <- rbind(
      selected,
      plausible[sample(remaining, n_vpop - nrow(selected)), , drop = FALSE]
    )
  }
  # Rounding can leave the stratum allocation one or two rows over target.
  # Trim at random rather than from the head: the strata are rbind-ed in
  # ascending risk order, so head-truncation always removed the highest-risk
  # slow-recovery participants.
  if (nrow(selected) > n_vpop) {
    selected <- selected[sort(sample(nrow(selected), n_vpop)), , drop = FALSE]
  }
  selected$patient_id <- sprintf("VP%05d", seq_len(nrow(selected)))
  rownames(selected) <- NULL
  selected
}

# Susceptibility levels, obtained by inverting the mechanistic model at 20 mg
# with a 14-day repair half-life. Susceptibility is the latent the scenarios act
# on; symptom effects are then derived from the ODE rather than drawn directly.
SUSCEPTIBILITY_NONRESPONDER <- 0.02445   # -> 0.06 VAS
SUSCEPTIBILITY_HOMOGENEOUS <- 0.10703    # -> 0.25 VAS
SUSCEPTIBILITY_RESPONDER <- 1.13440      # -> 1.65 VAS
SUSCEPTIBILITY_SD_LOG <- 0.45

apply_scenario <- function(
    vpop, scenario_row, seed = 1001,
    pars = default_parameters(), dose_mg = 20) {
  set.seed(seed)
  x <- vpop
  n <- nrow(x)
  scenario <- scenario_row$scenario[[1]]
  prevalence <- scenario_row$responder_prevalence[[1]]

  x$repair_half_scenario <- clamp(
    x$repair_half_days * scenario_row$repair_multiplier[[1]],
    3,
    180
  )
  x$adherence_scenario <- clamp(
    x$adherence * scenario_row$adherence_multiplier[[1]],
    0.30,
    1
  )
  x$dropout_scenario <- x$dropout_multiplier *
    scenario_row$dropout_multiplier[[1]]
  # Scenarios now set susceptibility. A two-component structure is required:
  # the mechanistic effect is a smooth, saturating function of susceptibility,
  # so a unimodal latent cannot produce the bimodal effect distribution a
  # susceptible-minority hypothesis implies. Forcing one drives the population
  # mean difference to 0.36, outside the StatinWISE acceptance range.
  s_non <- SUSCEPTIBILITY_NONRESPONDER
  s_resp <- SUSCEPTIBILITY_RESPONDER
  susceptibility <- rep(0, n)

  if (scenario == "homogeneous_small") {
    susceptibility <- rep(SUSCEPTIBILITY_HOMOGENEOUS, n)
  } else if (scenario == "exposure_driven") {
    p <- plogis(1.25 * x$exposure_risk - 1.3)
    susceptibility <- exp(log(s_non) + p * (log(s_resp * 1.6) - log(s_non)))
  } else if (scenario == "activity_modified") {
    responder <- x$latent_risk >= (1 - prevalence)
    susceptibility <- ifelse(responder, s_resp, s_non) *
      clamp(x$activity_index, 0.40, 2.5)
  } else if (prevalence > 0 && prevalence < 1) {
    responder <- x$latent_risk >= (1 - prevalence)
    susceptibility <- ifelse(
      responder,
      rlnorm(n, log(s_resp), SUSCEPTIBILITY_SD_LOG),
      rlnorm(n, log(s_non), SUSCEPTIBILITY_SD_LOG)
    )
  }
  x$susceptibility <- susceptibility

  # Symptom effect and onset kinetics are derived from the mechanistic model for
  # each participant, from their own susceptibility, exposure, metabolite
  # handling, and repair half-life. In v1 all three were drawn independently on
  # the symptom scale and the ODE took no part in the trial simulation.
  ss <- mechanistic_steady_state(
    dose_mg, susceptibility, x$repair_half_scenario,
    x$pk_multiplier, x$lactone_ratio, pars
  )
  x$asymptotic_effect <- ss$effect
  x$mechanistic_injury <- ss$injury

  onset <- rep(NA_real_, n)
  active <- susceptibility > 0
  if (any(active)) {
    onset[active] <- mechanistic_onset_half(
      dose_mg, susceptibility[active], x$repair_half_scenario[active],
      x$pk_multiplier[active], x$lactone_ratio[active], pars
    )
  }
  onset[!active] <- if (any(active)) median(onset[active]) else 14
  x$onset_half_scenario <- clamp(
    onset * scenario_row$onset_multiplier[[1]], 1, 120
  )

  x$true_responder <- x$asymptotic_effect >= 1
  x$scenario <- scenario
  x
}

vpop_qualification <- function(vpop) {
  data.frame(
    characteristic = c(
      "Age, mean", "Female, proportion", "Body mass, mean",
      "Baseline symptom, mean", "Nocebo effect, mean",
      "Repair half-life, median", "Slow recovery >30 d, proportion",
      "PK multiplier, geometric mean", "Muscle lactone/acid, median"
    ),
    target = c(69, 0.43, 79, 0.80, 0.74, 12, 0.05, 1.0, 2.5),
    predicted = c(
      mean(vpop$age),
      mean(vpop$female),
      mean(vpop$body_mass_kg),
      mean(vpop$baseline_symptom),
      mean(vpop$nocebo_effect),
      median(vpop$repair_half_days),
      mean(vpop$repair_half_days > 30),
      exp(mean(log(vpop$pk_multiplier))),
      median(vpop$lactone_ratio)
    ),
    tolerance = c(3, 0.08, 6, 0.15, 0.15, 4, 0.03, 0.15, 0.7),
    stringsAsFactors = FALSE
  )
}

