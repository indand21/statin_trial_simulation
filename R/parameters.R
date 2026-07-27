default_parameters <- function() {
  list(
    dose_mg = 20,
    # Apparent volume of distribution, V/F. The FDA label values documented in
    # parameter_table() are V = 381 L and F = 0.14, giving V/F = 2721 L. v1 used
    # an undocumented 5000 L and did not implement bioavailability at all, which
    # put steady-state Cmax at 5.3 ng/mL against a literature 8-11 ng/mL for
    # atorvastatin 20 mg. The documented values give 9.7 ng/mL.
    volume_l = 381,
    bioavailability = 0.14,
    vf_l = 381 / 0.14,
    ka_day = 48.0,
    parent_half_life_day = 14 / 24,
    activity_half_life_day = 25 / 24,
    lactone_half_life_day = 1.0,
    muscle_acid_half_life_day = 1.0,
    muscle_lactone_half_life_day = 1.5,
    frac_to_lactone = 0.18,
    frac_to_active_metabolite = 0.22,
    kp_muscle_acid = 1.0,
    kp_muscle_lactone = 11.5,
    fraction_unbound = 0.02,
    lactone_myotoxic_potency = 3.0,
    # Recalibrated so that the mechanistic model, rather than a hard-coded
    # multiplier, generates the trial model's effect sizes and dose-response.
    exposure_ec50 = 0.9917,
    mevalonate_recovery_half_life_day = 1.0,
    mevalonate_depletion_rate_day = 0.70,
    reserve_recovery_half_life_day = 7.0,
    reserve_damage_rate_day = 0.12,
    injury_formation_rate_day = 0.13023,
    injury_repair_half_life_day = 14,
    # Operates in its linear regime: typical pathway stress is far below this
    # value, so only injury_formation_rate_day / injury_stress_ec50 is
    # identifiable from the available calibration targets. Reported as a
    # structural identifiability limitation rather than an estimated saturation
    # point.
    injury_stress_ec50 = 300,
    ck_release_rate = 0.22,
    ck_half_life_day = 1.5,
    symptom_injury_emax = 4.2608,
    symptom_injury_ed50 = 0.09998,
    # Pathway-stress weights, previously hard-coded inside the ODE right-hand
    # side and therefore invisible to both the parameter table and the
    # sensitivity analysis. The lactone term is the only component that is
    # linear in dose; HMG-CoA reductase inhibition saturates at therapeutic
    # doses, so a target-saturated mechanism cannot reproduce a dose-response.
    # Weighting the lactone pathway is what makes dose-dependence emerge, and it
    # is supported by the muscle-metabolite and in vitro myotoxicity evidence.
    w_mevalonate = 0.65,
    w_reserve = 0.35,
    w_lactone = 14.975,
    function_injury_emax = 0.12,
    function_injury_ed50 = 0.40
  )
}

parameter_table <- function() {
  base <- data.frame(
    parameter = c(
      "Dose",
      "Absorption rate",
      "Parent plasma half-life",
      "HMGCR inhibitory activity half-life",
      "Absolute bioavailability",
      "Volume of distribution",
      "Plasma protein binding",
      "Lactone-to-acid myotoxic potency",
      "Muscle lactone/acid partition ratio",
      "Mevalonate recovery half-life",
      "Metabolic reserve recovery half-life",
      "Injury onset time scale",
      "Typical injury repair half-life",
      "Slow-recovery tail",
      "Symptom nocebo increment",
      "Daily symptom autocorrelation",
      "Clinically important individual difference",
      "Enriched-population responder prevalence"
    ),
    value = c(
      "20",
      "48.0",
      "14",
      "25 (range 20-30)",
      "0.14",
      "381",
      ">=98",
      "3.0 (uncertain)",
      "2.5 (uncertain)",
      "1.0 (assumption)",
      "7.0 (assumption)",
      "14 (range 7-28)",
      "14 (broad VPop distribution)",
      "5% with 45-90 day half-life",
      "0.74 on 0-10 scale",
      "0.65 (calibrated)",
      "1.0",
      "10% base case; 5-30% scenarios"
    ),
    units = c(
      "mg once daily",
      "day^-1",
      "hours",
      "hours",
      "fraction",
      "L",
      "%",
      "fold vs acid",
      "ratio",
      "days",
      "days",
      "days",
      "days",
      "days",
      "VAS points",
      "correlation",
      "VAS points",
      "fraction"
    ),
    description = c(
      "Atorvastatin regimen evaluated in StatinWISE and SAMSON",
      "First-order absorption selected to reproduce a 1-2 hour Tmax",
      "Mean parent-drug elimination half-life",
      "Longer activity half-life due to active metabolites",
      "Systemic bioavailability of parent atorvastatin",
      "Apparent distribution volume used as a physiological plausibility target",
      "Extent of plasma protein binding",
      "Relative in-vitro toxicity of lactone species; used only in structural sensitivity analysis",
      "Muscle enrichment of lactone relative to acid species",
      "Turnover of the reduced mevalonate/prenylation state",
      "Recovery of latent metabolic reserve",
      "Time scale for accumulation of a clinically relevant injury state",
      "Recovery of uncomplicated toxic muscle perturbation",
      "Minority with prolonged recovery represented by a mixture distribution",
      "Placebo minus no-tablet mean from SAMSON after conversion from 0-100 to 0-10",
      "Serial correlation in daily symptom reports",
      "Initial responder threshold from the StatinWISE sample-size premise",
      "True pharmacological responder fraction in a prior-SAMS population"
    ),
    source = c(
      "Herrett et al., BMJ 2021, doi:10.1136/bmj.n135; Howard et al., JACC 2021, doi:10.1016/j.jacc.2021.07.022",
      "FDA Lipitor label 2024; model calibration",
      "FDA Lipitor label 2024",
      "FDA Lipitor label 2024",
      "FDA Lipitor label 2024",
      "FDA Lipitor label 2024",
      "FDA Lipitor label 2024",
      "Skottheim et al., Eur J Pharm Sci 2008, doi:10.1016/j.ejps.2007.12.009",
      "Lauritzen et al., Atheroscler Plus 2024, doi:10.1016/j.athplu.2024.01.001",
      "Model assumption; varied globally",
      "Model assumption; varied globally",
      "MUSE and StatinWISE treatment durations; model assumption",
      "Hansen et al., Arch Intern Med 2005, doi:10.1001/archinte.165.22.2671; model assumption",
      "Hansen et al. 2005; explicit uncertainty scenario",
      "Howard et al., JACC 2021, doi:10.1016/j.jacc.2021.07.022",
      "Calibrated to SAMSON daily-score persistence",
      "Herrett et al., BMJ 2021, doi:10.1136/bmj.n135",
      "MUSE/StatinWISE/CTT evidence synthesis; scenario assumption"
    ),
    confidence = c(
      "High", "Medium", "High", "High", "High", "High", "High",
      "Medium", "Low", "Low", "Low", "Low", "Low", "Low",
      "High", "Medium", "Medium", "Low"
    ),
    stringsAsFactors = FALSE
  )

  # Mechanistic parameters that were previously absent from this table. In v1,
  # 19 of the 28 entries of default_parameters() were undocumented, including
  # every parameter of the injury, CK, and symptom modules and the three
  # pathway-stress weights, which were hard-coded inside the ODE right-hand side
  # and were therefore invisible to both this table and the sensitivity analysis.
  mech <- data.frame(
    parameter = c(
      "Apparent volume of distribution (V/F)",
      "Muscle unbound exposure EC50",
      "Fraction of parent converted to lactone",
      "Fraction of parent converted to active metabolite",
      "Muscle acid partition coefficient",
      "Muscle lactone partition coefficient",
      "Mevalonate depletion rate",
      "Metabolic reserve damage rate",
      "Injury formation rate",
      "Injury stress EC50",
      "Pathway-stress weight, mevalonate",
      "Pathway-stress weight, metabolic reserve",
      "Pathway-stress weight, muscle lactone",
      "Symptom Emax on injury",
      "Symptom ED50 on injury"
    ),
    value = c(
      "2721 (= 381 / 0.14)", "0.9917", "0.18", "0.22", "1.0", "11.5",
      "0.70", "0.12", "0.13023", "300 (linear regime)",
      "0.65", "0.35", "14.975", "4.2608", "0.09998"
    ),
    units = c(
      "L", "ng/mL unbound", "fraction", "fraction", "ratio", "ratio",
      "day^-1", "day^-1", "day^-1", "stress units",
      "weight", "weight", "weight", "VAS points", "injury fraction"
    ),
    description = c(
      "Apparent volume actually used by the model, derived from the label volume and bioavailability",
      "Unbound muscle exposure giving half-maximal HMG-CoA reductase inhibition",
      "Parent-to-lactone conversion fraction",
      "Parent-to-active-metabolite conversion fraction",
      "Muscle-to-plasma partitioning of acid species",
      "Muscle-to-plasma partitioning of lactone species",
      "Rate of mevalonate/prenylation depletion per unit HMGCR inhibition",
      "Rate of metabolic reserve depletion per unit prenylation deficit",
      "Maximal injury accrual rate at unit susceptibility",
      "Pathway stress giving half-maximal injury drive; far above typical stress, so only its ratio to the injury formation rate is identifiable",
      "Contribution of prenylation deficit to pathway stress",
      "Contribution of metabolic reserve deficit to pathway stress",
      "Contribution of unbound muscle lactone to pathway stress; the only dose-linear term, and therefore the source of the model's dose-response",
      "Maximum symptom contribution attributable to muscle injury",
      "Injury fraction giving half-maximal symptom contribution"
    ),
    source = c(
      "FDA Lipitor label 2024 volume and bioavailability",
      "Calibrated to clinical effect size and dose-response",
      "Model assumption", "Model assumption",
      "Model assumption", "Calibrated to the muscle lactone/acid ratio target",
      "Model assumption", "Model assumption",
      "Calibrated to clinical effect size",
      "Structurally unidentifiable from the available targets",
      "Model assumption", "Model assumption",
      "Calibrated to dose-response; supported by Lauritzen et al. 2024 and Skottheim et al. 2008",
      "Calibrated to clinical effect size", "Calibrated to clinical effect size"
    ),
    confidence = c(
      "High", "Low", "Low", "Low", "Low", "Medium",
      "Low", "Low", "Low", "Low", "Low", "Low", "Low", "Low", "Low"
    ),
    stringsAsFactors = FALSE
  )

  rbind(base, mech)
}

calibration_targets <- function() {
  data.frame(
    target_id = c(
      "PK_TMAX",
      "PK_HALF_LIFE",
      "PK_STEADY_STATE",
      "MUSCLE_LACTONE_ACID",
      "SAMSON_NO_TABLET",
      "SAMSON_PLACEBO",
      "SAMSON_STATIN",
      "SAMSON_NOCEBO_RATIO",
      "STATINWISE_DIFFERENCE",
      "MUSE_DIFFERENCE_40MG",
      "STATINWISE_ANALYZABLE",
      "STATINWISE_COMPLETE"
    ),
    observed = c(
      1.5, 14, 3, 2.5, 0.80, 1.54, 1.63, 0.90, -0.11, 0.31, 0.755, 0.57
    ),
    lower = c(
      1.0, 11, 2, 1.1, 0.47, 1.21, 1.30, 0.70, -0.36, -0.24, 0.70, 0.50
    ),
    upper = c(
      2.0, 24, 4, 5.2, 1.13, 1.87, 1.96, 1.10, 0.14, 0.86, 0.82, 0.64
    ),
    units = c(
      "hours", "hours", "days", "ratio", "VAS 0-10", "VAS 0-10",
      "VAS 0-10", "ratio", "VAS difference", "VAS difference",
      "proportion", "proportion"
    ),
    source = c(
      "FDA Lipitor label 2024",
      "FDA Lipitor label 2024",
      "FDA Lipitor label 2024 and multiple-dose PK",
      "Lauritzen et al. 2024, tolerant muscle median and range",
      "SAMSON marginal mean and 95% CI",
      "SAMSON marginal mean and 95% CI",
      "SAMSON marginal mean and 95% CI",
      "SAMSON reported nocebo ratio",
      "StatinWISE mean and 95% CI",
      "MUSE mean and 95% CI",
      "StatinWISE 151/200",
      "StatinWISE 114/200 completed all six periods"
    ),
    # Role of each target: whether a parameter was set to reproduce it, or
    # whether it is genuinely held out. v1 made no such distinction and
    # described all twelve as qualification, which overstates the evidence:
    # a target used to fix a parameter cannot also test the model.
    #
    #   calibration  a parameter was chosen to reproduce this value
    #   identity     the prediction is an algebraic restatement of an input
    #   validation   not used in fitting; an emergent prediction
    role = c(
      "calibration",  # ka_day was selected to reproduce a 1-2 hour Tmax
      "identity",     # returns parent_half_life_day as supplied
      "validation",   # emergent from the absorption and elimination rates
      "calibration",  # kp_muscle_lactone back-solved to this ratio
      "calibration",  # baseline_symptom distribution set to this mean
      "calibration",  # nocebo_effect distribution set to this mean
      "validation",   # emergent sum of calibrated components plus effect
      "validation",   # emergent ratio of the three SAMSON quantities
      "calibration",  # susceptibility levels tuned to this difference
      "calibration",  # dose-response calibrated against this ratio
      "calibration",  # dropout hazard hand-set to retention
      "validation"    # emergent from the same dropout hazard
    ),
    stringsAsFactors = FALSE
  )
}

scenario_table <- function() {
  data.frame(
    scenario = c(
      "null",
      "homogeneous_small",
      "susceptible_05",
      "susceptible_10",
      "susceptible_20",
      "susceptible_30",
      "exposure_driven",
      "delayed_onset",
      "slow_recovery",
      "activity_modified",
      "informative_dropout",
      "imperfect_adherence"
    ),
    responder_prevalence = c(0, 1, 0.05, 0.10, 0.20, 0.30, 0.15, 0.10, 0.10, 0.10, 0.10, 0.10),
    effect_model = c(
      "none", "homogeneous", rep("mixture", 4), "exposure", "mixture",
      "mixture", "activity", "mixture", "mixture"
    ),
    onset_multiplier = c(1, 1, 1, 1, 1, 1, 1, 2.5, 1, 1, 1, 1),
    repair_multiplier = c(1, 1, 1, 1, 1, 1, 1, 1, 4, 1, 1, 1),
    dropout_multiplier = c(1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2.5, 1),
    adherence_multiplier = c(1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0.78),
    stringsAsFactors = FALSE
  )
}


