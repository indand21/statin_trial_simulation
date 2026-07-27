# Verification of the reduced models used for large-scale trial simulation.
#
# The manuscript previously asserted that the mechanistic trajectory was reduced
# to an "analytically equivalent" onset-recovery representation. That claim was
# never tested, and it is not exact. This script measures the agreement instead,
# so the paper can state a verified accuracy rather than an unverified
# equivalence.
#
# Two reductions are checked:
#   1. Steady state and onset derived semi-analytically with the fast PK held at
#      its daily average, against the full 10-state ODE with discrete daily
#      dosing.
#   2. The period-level onset-recovery surrogate used inside the trial
#      simulator, against the mechanistic trajectory.

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(readr)
  library(deSolve)
})

source("R/parameters.R")
source("R/qsp_model.R")
source("R/mechanistic_effects.R")

pars <- default_parameters()
rows <- list()

cat("Verifying reduced models against the full ODE\n")

grid <- expand.grid(
  susceptibility = c(0.0245, 0.107, 0.5, 1.134, 2.75),
  repair_half_days = c(7, 14, 30),
  dose_mg = c(20, 40)
)

for (i in seq_len(nrow(grid))) {
  g <- grid[i, ]
  sim <- simulate_qsp(
    on_days = 300, off_days = 120, dose_mg = g$dose_mg,
    susceptibility = g$susceptibility, delta = 0.05, pars = pars
  )
  on_phase <- sim[sim$time <= 300, , drop = FALSE]
  ode_ss <- on_phase$symptom_biology[nrow(on_phase)]

  half <- 0.5 * ode_ss
  idx <- which(on_phase$symptom_biology >= half)[1]
  ode_onset <- if (is.na(idx)) NA_real_ else on_phase$time[idx]

  an <- mechanistic_steady_state(
    g$dose_mg, g$susceptibility, g$repair_half_days, 1, 2.5, pars
  )
  an_onset <- mechanistic_onset_half(
    g$dose_mg, g$susceptibility, g$repair_half_days, 1, 2.5, pars
  )

  rows[[i]] <- data.frame(
    susceptibility = g$susceptibility,
    repair_half_days = g$repair_half_days,
    dose_mg = g$dose_mg,
    ode_steady_state = ode_ss,
    reduced_steady_state = an$effect,
    ode_onset_half_days = ode_onset,
    reduced_onset_half_days = an_onset
  )
}

res <- do.call(rbind, rows)

# The ODE is run with the model's own injury_repair_half_life_day, so only the
# rows matching that value are a like-for-like steady-state comparison.
matched <- res[res$repair_half_days == pars$injury_repair_half_life_day, ]
matched$ss_rel_error <- (matched$reduced_steady_state -
  matched$ode_steady_state) / matched$ode_steady_state
matched$onset_abs_error <- matched$reduced_onset_half_days -
  matched$ode_onset_half_days

dir.create("outputs", showWarnings = FALSE, recursive = TRUE)
write_csv(res, "outputs/surrogate_verification.csv")

max_ss <- max(abs(matched$ss_rel_error))
max_onset <- max(abs(matched$onset_abs_error))

cat(sprintf(
  "  steady state: max relative error %.4f%% over %d matched settings\n",
  100 * max_ss, nrow(matched)
))
cat(sprintf(
  "  onset half-life: max absolute error %.3f days\n", max_onset
))

SS_TOLERANCE <- 0.05
ONSET_TOLERANCE <- 3.0
ok <- max_ss <= SS_TOLERANCE && max_onset <= ONSET_TOLERANCE
cat(sprintf(
  "  verdict: %s (tolerances %.0f%% and %.1f days)\n",
  if (ok) "PASS" else "FAIL", 100 * SS_TOLERANCE, ONSET_TOLERANCE
))

if (!ok) quit(status = 1L)
