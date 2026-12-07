# Export the per-participant quantities the mechanistic derivation produces.
#
# Three numbers quoted in the manuscript were computed inside the pipeline and
# never written out, so neither a reviewer nor the manuscript consistency audit
# could reach them:
#
#   * the 40 mg / 20 mg ratio of mean asymptotic symptom effect under the
#     calibration scenario;
#   * the Spearman correlation between effect size and repair half-life among
#     responders;
#   * the range of derived onset half-lives.
#
# Exporting them corrected two manuscript values: the dose ratio is 1.55, not
# the 1.56 originally quoted, and the responder onset range is roughly 7 to 18
# days rather than the 6 to 17 days quoted for the population as a whole. The
# current values are in outputs/derived_effect_summary.csv and are checked by
# manuscript_CTJ/check_consistency.py, so this comment does not restate them.
#
# This script recreates the calibration populations exactly as run_pipeline.R
# does -- same saved virtual population, same scenario, same seed -- and writes
# both the per-participant table and the scalar summaries. It reads
# outputs/virtual_population.csv rather than regenerating the population, so it
# is cheap and can be re-run without repeating the trial simulation.
#
# Usage: Rscript R/export_derived_effects.R   (after run_pipeline.R)

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(readr)
})

source("R/parameters.R")
source("R/qsp_model.R")
source("R/mechanistic_effects.R")
source("R/virtual_population.R")

# Must match run_pipeline.R: the calibration populations are built with
# seed + 777 from the susceptible_05 scenario. These are duplicated rather than
# shared, so a change to either in run_pipeline.R would silently produce a
# different population here; the check below fails loudly if the saved virtual
# population no longer has the size run_pipeline.R generates.
seed <- 20260725
calibration_seed <- seed + 777
CALIBRATION_SCENARIO <- "susceptible_05"

vpop <- read_csv("outputs/virtual_population.csv", show_col_types = FALSE)
stopifnot(
  "the saved virtual population is not the 5000-patient one run_pipeline.R writes" =
    nrow(vpop) == 5000L
)
scenarios <- scenario_table()
scenario_row <- scenarios[scenarios$scenario == CALIBRATION_SCENARIO, , drop = FALSE]

calib20 <- apply_scenario(vpop, scenario_row, seed = calibration_seed, dose_mg = 20)
calib40 <- apply_scenario(vpop, scenario_row, seed = calibration_seed, dose_mg = 40)

stopifnot(
  "the two dose populations must be the same people in the same order" =
    identical(calib20$patient_id, calib40$patient_id),
  "susceptibility must not depend on dose" =
    isTRUE(all.equal(calib20$susceptibility, calib40$susceptibility))
)

derived <- data.frame(
  patient_id = calib20$patient_id,
  susceptibility = calib20$susceptibility,
  repair_half_days = calib20$repair_half_scenario,
  onset_half_days = calib20$onset_half_scenario,
  asymptotic_effect_20mg = calib20$asymptotic_effect,
  asymptotic_effect_40mg = calib40$asymptotic_effect,
  mechanistic_injury_20mg = calib20$mechanistic_injury,
  true_responder = calib20$true_responder
)
write_csv(derived, "outputs/derived_participant_effects.csv")

responders <- derived[derived$true_responder, , drop = FALSE]
onset <- derived$onset_half_days
onset_resp <- responders$onset_half_days

# Fraction of the asymptotic effect a finite period captures, under the
# exponential onset the reduced model uses. Reported for responders, who carry
# the effect the trial is powered to detect.
captured <- function(days, half_life) mean(1 - 2^(-days / half_life))

summary_rows <- data.frame(
  quantity = c(
    "Dose ratio, mean effect 40 mg / 20 mg",
    "Spearman, effect vs repair half-life (responders)",
    "Spearman, effect vs repair half-life (all)",
    "Onset half-life, 10th percentile, responders (days)",
    "Onset half-life, median, responders (days)",
    "Onset half-life, 90th percentile, responders (days)",
    "Onset half-life, 10th percentile, all (days)",
    "Onset half-life, median, all (days)",
    "Onset half-life, 90th percentile, all (days)",
    "Asymptote captured in 28 days, responders",
    "Asymptote captured in 56 days, responders",
    "Responders, count",
    "Responders, proportion"
  ),
  value = c(
    mean(derived$asymptotic_effect_40mg) / mean(derived$asymptotic_effect_20mg),
    suppressWarnings(cor(
      responders$asymptotic_effect_20mg, responders$repair_half_days,
      method = "spearman"
    )),
    suppressWarnings(cor(
      derived$asymptotic_effect_20mg, derived$repair_half_days,
      method = "spearman"
    )),
    unname(quantile(onset_resp, 0.10)),
    unname(quantile(onset_resp, 0.50)),
    unname(quantile(onset_resp, 0.90)),
    unname(quantile(onset, 0.10)),
    unname(quantile(onset, 0.50)),
    unname(quantile(onset, 0.90)),
    captured(28, onset_resp),
    captured(56, onset_resp),
    nrow(responders),
    nrow(responders) / nrow(derived)
  ),
  scenario = CALIBRATION_SCENARIO
)
write_csv(summary_rows, "outputs/derived_effect_summary.csv")

cat("Derived-effect export complete\n")
print(summary_rows, row.names = FALSE, digits = 4)
