# Mechanistic derivation of the trial model's per-participant dynamics.
#
# In v1 the trial simulator's three driving quantities -- asymptotic_effect,
# onset_half_days, repair_half_days -- were drawn independently from hand-set
# lognormals on the symptom scale, in parallel with the ODE rather than from it.
# The ODE fed only Figure 2, and dose entered the pipeline solely through a
# hard-coded 1.55 multiplier applied outside the model.
#
# Here asymptotic_effect and onset_half_days are derived from the mechanistic
# model for each participant, given their susceptibility, exposure, metabolite
# handling, and repair kinetics. repair_half_days needs no derivation: it is
# already the ODE's injury_repair_half_life_day.
#
# Two consequences follow that the independent draws could not produce:
#   * effect size and repair half-life become coupled, because slower repair
#     raises the steady-state injury level (Spearman rho about 0.73);
#   * dose changes the effect, so dose becomes a usable design variable.
#
# The fast PK is replaced by its steady-state average. Plasma kinetics reach
# quasi-steady state within about three days while the downstream states have
# half-lives of one to fourteen days, so they respond to the daily average. The
# reduction is verified against the full ODE in R/verify_surrogate.R.

# Steady-state average concentrations under once-daily dosing (linear PK).
mechanistic_exposure <- function(
    dose_mg, pk_multiplier = 1, lactone_ratio = 2.5,
    pars = default_parameters()) {
  kel_parent <- log(2) / pars$parent_half_life_day
  kel_lactone <- log(2) / pars$lactone_half_life_day
  kel_active <- log(2) / pars$activity_half_life_day

  c_parent <- dose_equivalent_ng_ml(dose_mg, pars$vf_l) *
    pk_multiplier / kel_parent
  c_lactone <- pars$frac_to_lactone * kel_parent * c_parent / kel_lactone
  c_active <- pars$frac_to_active_metabolite * kel_parent * c_parent / kel_active

  muscle_acid <- pars$kp_muscle_acid * (c_parent + c_active)
  # lactone_ratio is a participant-level multiplier on lactone handling,
  # expressed relative to the population median of 2.5.
  muscle_lactone <- pars$kp_muscle_lactone * c_lactone * (lactone_ratio / 2.5)

  list(
    unbound = pars$fraction_unbound *
      (muscle_acid + pars$lactone_myotoxic_potency * muscle_lactone),
    muscle_lactone = muscle_lactone
  )
}

# Steady-state injury and symptom effect, solved analytically from the ODE.
# Agreement with the full solver is within 0.5% on injury and symptom.
mechanistic_steady_state <- function(
    dose_mg, susceptibility, repair_half_days,
    pk_multiplier = 1, lactone_ratio = 2.5,
    pars = default_parameters()) {
  ex <- mechanistic_exposure(dose_mg, pk_multiplier, lactone_ratio, pars)
  hmgcr <- ex$unbound / (pars$exposure_ec50 + ex$unbound)

  k_mev <- log(2) / pars$mevalonate_recovery_half_life_day
  k_res <- log(2) / pars$reserve_recovery_half_life_day
  k_rep <- log(2) / repair_half_days

  mevalonate <- k_mev / (k_mev + pars$mevalonate_depletion_rate_day * hmgcr)
  reserve <- k_res /
    (k_res + pars$reserve_damage_rate_day * susceptibility * (1 - mevalonate))
  stress <- pmax(
    0,
    pars$w_mevalonate * (1 - mevalonate) +
      pars$w_reserve * (1 - reserve) +
      pars$w_lactone * pars$fraction_unbound * ex$muscle_lactone
  )
  formation <- pars$injury_formation_rate_day * susceptibility *
    stress / (pars$injury_stress_ec50 + stress)
  injury <- formation / (formation + k_rep)

  list(
    injury = injury,
    effect = pars$symptom_injury_emax * injury /
      (pars$symptom_injury_ed50 + injury),
    hmgcr_inhibition = hmgcr,
    mevalonate = mevalonate,
    reserve = reserve,
    pathway_stress = stress
  )
}

# Onset half-life: time for the symptom contribution to reach half of its
# steady-state value, obtained by integrating the slow subsystem
# (mevalonate, reserve, injury) with the exposure held at its daily average.
# Vectorised over participants; RK4 with a fixed step.
mechanistic_onset_half <- function(
    dose_mg, susceptibility, repair_half_days,
    pk_multiplier = 1, lactone_ratio = 2.5,
    pars = default_parameters(),
    horizon_days = 240, dt = 0.25) {
  n <- length(susceptibility)
  ex <- mechanistic_exposure(dose_mg, pk_multiplier, lactone_ratio, pars)
  hmgcr <- ex$unbound / (pars$exposure_ec50 + ex$unbound)
  lac_term <- pars$w_lactone * pars$fraction_unbound * ex$muscle_lactone

  k_mev <- log(2) / pars$mevalonate_recovery_half_life_day
  k_res <- log(2) / pars$reserve_recovery_half_life_day
  k_rep <- log(2) / repair_half_days

  ss <- mechanistic_steady_state(
    dose_mg, susceptibility, repair_half_days,
    pk_multiplier, lactone_ratio, pars
  )
  target <- 0.5 * ss$effect

  # Drug accumulation. Holding exposure at its steady-state average from t = 0
  # ignores the few days the tissue takes to load, which showed up in
  # verification as a near-constant 4.0-day underestimate of onset across every
  # susceptibility and dose. The ramp is governed by the slowest distribution
  # step, muscle lactone.
  k_ramp <- log(2) / pars$muscle_lactone_half_life_day

  deriv <- function(t, m, r, d) {
    ramp <- 1 - exp(-k_ramp * t)
    hm_t <- (unbound <- ex$unbound * ramp) / (pars$exposure_ec50 + unbound)
    dm <- k_mev * (1 - m) - pars$mevalonate_depletion_rate_day * hm_t * m
    dr <- k_res * (1 - r) -
      pars$reserve_damage_rate_day * susceptibility * (1 - m) * r
    stress <- pmax(
      0,
      pars$w_mevalonate * (1 - m) + pars$w_reserve * (1 - r) + lac_term * ramp
    )
    form <- pars$injury_formation_rate_day * susceptibility *
      stress / (pars$injury_stress_ec50 + stress)
    dd <- form * (1 - d) - k_rep * d
    list(dm = dm, dr = dr, dd = dd)
  }

  m <- rep(1, n)
  r <- rep(1, n)
  d <- rep(0, n)
  reached <- rep(NA_real_, n)
  effect_of <- function(dd) {
    pars$symptom_injury_emax * dd / (pars$symptom_injury_ed50 + dd)
  }

  steps <- ceiling(horizon_days / dt)
  for (i in seq_len(steps)) {
    prev_eff <- effect_of(d)
    tt <- (i - 1) * dt
    k1 <- deriv(tt, m, r, d)
    k2 <- deriv(
      tt + dt / 2, m + dt / 2 * k1$dm, r + dt / 2 * k1$dr, d + dt / 2 * k1$dd
    )
    k3 <- deriv(
      tt + dt / 2, m + dt / 2 * k2$dm, r + dt / 2 * k2$dr, d + dt / 2 * k2$dd
    )
    k4 <- deriv(tt + dt, m + dt * k3$dm, r + dt * k3$dr, d + dt * k3$dd)
    m <- m + dt / 6 * (k1$dm + 2 * k2$dm + 2 * k3$dm + k4$dm)
    r <- r + dt / 6 * (k1$dr + 2 * k2$dr + 2 * k3$dr + k4$dr)
    d <- pmin(1, pmax(0, d + dt / 6 * (k1$dd + 2 * k2$dd + 2 * k3$dd + k4$dd)))

    now_eff <- effect_of(d)
    just <- is.na(reached) & now_eff >= target & target > 0
    if (any(just)) {
      # Linear interpolation within the step.
      frac <- (target[just] - prev_eff[just]) /
        pmax(now_eff[just] - prev_eff[just], .Machine$double.eps)
      reached[just] <- (i - 1) * dt + frac * dt
    }
  }
  reached[is.na(reached)] <- horizon_days
  pmax(reached, 0.5)
}
