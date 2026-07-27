library(deSolve)

qsp_ode <- function(time, state, pars) {
  with(as.list(c(state, pars)), {
    kel_parent <- log(2) / parent_half_life_day
    kel_activity <- log(2) / activity_half_life_day
    kel_lactone <- log(2) / lactone_half_life_day
    k_muscle_acid <- log(2) / muscle_acid_half_life_day
    k_muscle_lactone <- log(2) / muscle_lactone_half_life_day
    k_mev_recovery <- log(2) / mevalonate_recovery_half_life_day
    k_reserve_recovery <- log(2) / reserve_recovery_half_life_day
    k_repair <- log(2) / injury_repair_half_life_day
    k_ck_el <- log(2) / ck_half_life_day

    unbound_muscle_exposure <- fraction_unbound *
      (muscle_acid + lactone_myotoxic_potency * muscle_lactone)
    hmgcr_inhibition <- unbound_muscle_exposure /
      (exposure_ec50 + unbound_muscle_exposure)
    pathway_stress <- pmax(
      0,
      w_mevalonate * (1 - mevalonate) +
        w_reserve * (1 - metabolic_reserve) +
        w_lactone * fraction_unbound * muscle_lactone
    )
    stress_drive <- pathway_stress / (injury_stress_ec50 + pathway_stress)

    d_gut <- -ka_day * gut
    d_parent <- ka_day * gut - kel_parent * plasma_parent
    d_lactone <- frac_to_lactone * kel_parent * plasma_parent -
      kel_lactone * plasma_lactone
    d_active <- frac_to_active_metabolite * kel_parent * plasma_parent -
      kel_activity * plasma_active_metabolite
    d_muscle_acid <- k_muscle_acid *
      (kp_muscle_acid * (plasma_parent + plasma_active_metabolite) -
         muscle_acid)
    d_muscle_lactone <- k_muscle_lactone *
      (kp_muscle_lactone * plasma_lactone - muscle_lactone)
    d_mevalonate <- k_mev_recovery * (1 - mevalonate) -
      mevalonate_depletion_rate_day * hmgcr_inhibition * mevalonate
    d_reserve <- k_reserve_recovery * (1 - metabolic_reserve) -
      reserve_damage_rate_day * susceptibility * (1 - mevalonate) *
      metabolic_reserve
    d_injury <- injury_formation_rate_day * susceptibility * stress_drive *
      (1 - injury) - k_repair * injury
    d_ck <- ck_release_rate * injury - k_ck_el * ck_relative

    list(
      c(
        d_gut,
        d_parent,
        d_lactone,
        d_active,
        d_muscle_acid,
        d_muscle_lactone,
        d_mevalonate,
        d_reserve,
        d_injury,
        d_ck
      ),
      c(
        unbound_muscle_exposure = unbound_muscle_exposure,
        hmgcr_inhibition = hmgcr_inhibition,
        pathway_stress = pathway_stress,
        symptom_biology = symptom_injury_emax *
          injury / (symptom_injury_ed50 + injury),
        function_relative = 1 - function_injury_emax *
          injury / (function_injury_ed50 + injury)
      )
    )
  })
}

initial_state <- function() {
  c(
    gut = 0,
    plasma_parent = 0,
    plasma_lactone = 0,
    plasma_active_metabolite = 0,
    muscle_acid = 0,
    muscle_lactone = 0,
    mevalonate = 1,
    metabolic_reserve = 1,
    injury = 0,
    ck_relative = 0
  )
}

dose_equivalent_ng_ml <- function(dose_mg, vf_l) {
  dose_mg * 1e6 / (vf_l * 1000)
}

simulate_qsp <- function(
    on_days = 56,
    off_days = 56,
    dose_mg = 20,
    susceptibility = 1,
    delta = 0.05,
    pars = default_parameters()) {
  pars$dose_mg <- dose_mg
  pars$susceptibility <- susceptibility

  total_days <- on_days + off_days
  # The first day is always resolved to the minute. Tmax is read off this grid
  # by estimate_pk_qualification(), so at the function's own default of
  # delta = 0.05 (1.2-hour spacing) it returned 2.40 hours and failed the
  # 1-2 hour acceptance range; the qualification passed only because the
  # pipeline happened to call with delta = 0.01. A plotting resolution must not
  # determine a pass/fail benchmark.
  times <- sort(unique(c(
    seq(0, total_days, by = delta),
    seq(0, min(1, total_days), by = 1 / 1440)
  )))
  dose_times <- seq(0, max(0, on_days - 1), by = 1)
  dose_value <- dose_equivalent_ng_ml(dose_mg, pars$vf_l)
  dose_events <- data.frame(
    var = "gut",
    time = dose_times,
    value = dose_value,
    method = "add"
  )

  out <- ode(
    y = initial_state(),
    times = times,
    func = qsp_ode,
    parms = pars,
    events = list(data = dose_events),
    method = "lsoda",
    atol = 1e-10,
    rtol = 1e-8
  )
  as.data.frame(out)
}

estimate_pk_qualification <- function(sim) {
  first_day <- sim[sim$time <= 1, , drop = FALSE]
  tmax_hours <- first_day$time[which.max(first_day$plasma_parent)] * 24

  post_last <- sim[sim$time >= 56 & sim$time <= 58, , drop = FALSE]
  positive <- post_last[post_last$plasma_parent > 0.02, , drop = FALSE]
  half_life_hours <- NA_real_
  if (nrow(positive) >= 3) {
    fit <- lm(log(plasma_parent) ~ time, data = positive)
    half_life_hours <- -log(2) / coef(fit)[["time"]] * 24
  }

  daily_auc <- aggregate(
    plasma_parent ~ floor(time),
    data = sim[sim$time < 7, , drop = FALSE],
    FUN = mean
  )
  names(daily_auc)[1] <- "day"
  steady_day <- 7
  if (nrow(daily_auc) >= 3) {
    target <- tail(daily_auc$plasma_parent, 1)
    reached <- which(daily_auc$plasma_parent >= 0.90 * target)
    if (length(reached)) steady_day <- min(daily_auc$day[reached]) + 1
  }

  late_on <- sim[sim$time >= 49 & sim$time <= 56, , drop = FALSE]
  lactone_acid_ratio <- mean(late_on$muscle_lactone) /
    mean(late_on$muscle_acid)

  data.frame(
    metric = c(
      "PK_TMAX", "PK_HALF_LIFE", "PK_STEADY_STATE",
      "MUSCLE_LACTONE_ACID"
    ),
    predicted = c(
      tmax_hours, half_life_hours, steady_day, lactone_acid_ratio
    )
  )
}

state_bounds_check <- function(sim) {
  state_cols <- c(
    "gut", "plasma_parent", "plasma_lactone",
    "plasma_active_metabolite", "muscle_acid", "muscle_lactone",
    "mevalonate", "metabolic_reserve", "injury", "ck_relative"
  )
  negatives <- sum(as.matrix(sim[state_cols]) < -1e-8, na.rm = TRUE)
  bounded_states <- all(sim$mevalonate >= -1e-8 & sim$mevalonate <= 1 + 1e-8) &&
    all(sim$metabolic_reserve >= -1e-8 &
          sim$metabolic_reserve <= 1 + 1e-8) &&
    all(sim$injury >= -1e-8 & sim$injury <= 1 + 1e-8)
  finite <- all(is.finite(as.matrix(sim)))
  data.frame(
    check = c("no_negative_amounts", "bounded_fraction_states", "finite_solution"),
    passed = c(negatives == 0, bounded_states, finite),
    detail = c(
      paste("negative cells:", negatives),
      "Mevalonate, reserve, and injury constrained to [0,1]",
      "All solver outputs finite"
    )
  )
}

transition_injury <- function(
    injury_start,
    asymptotic_effect,
    onset_half_days,
    repair_half_days,
    condition,
    treatment_days,
    assessment_days,
    adherence = 1) {
  condition <- as.character(condition)
  on_statin <- condition == "S"
  assessment_days <- pmin(assessment_days, treatment_days)
  t0 <- treatment_days - assessment_days
  t1 <- treatment_days

  if (on_statin) {
    target <- asymptotic_effect * adherence
    k <- log(2) / onset_half_days
    end_state <- target + (injury_start - target) * exp(-k * treatment_days)
    mean_state <- target +
      (injury_start - target) *
      (exp(-k * t0) - exp(-k * t1)) / (k * assessment_days)
  } else {
    k <- log(2) / repair_half_days
    end_state <- injury_start * exp(-k * treatment_days)
    mean_state <- injury_start *
      (exp(-k * t0) - exp(-k * t1)) / (k * assessment_days)
  }

  list(
    end_state = pmax(0, end_state),
    mean_state = pmax(0, mean_state)
  )
}

washout_residual <- function(washout_days, repair_half_days) {
  exp(-log(2) * washout_days / repair_half_days)
}


