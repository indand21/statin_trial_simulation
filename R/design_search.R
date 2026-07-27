# Design search over the factors the original catalogue never varied.
#
# v1 evaluated ten hand-written designs. Of the ten design variables the brief
# listed, only sample size, no-tablet inclusion, crossover-versus-parallel, and
# coarsely period duration and repetition count were varied. Washout duration,
# assessment frequency, dose, allocation, and enrichment were never searched at
# all, and the selected design sat at the edge of the tested period range.
#
# This script varies, one factor at a time from a common reference so that main
# effects are identifiable:
#   * period duration          14 to 112 days
#   * number of periods        3, 6, 9
#   * washout duration         0, 14, 28, 56 days
#   * dose                     10, 20, 40 mg (now a real model input)
#   * assessment fraction      last 25%, 50%, 100% of each period
#   * enrichment               eligibility on a noisy susceptibility marker
#
# Enrichment is expressed as the accuracy of a hypothetical screening marker
# rather than assuming one exists. Stage 1 established that no qualified marker
# is available, so the useful question is what accuracy would be needed to be
# worth having.

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(lhs)
  library(deSolve)
})

source("R/parameters.R")
source("R/qsp_model.R")
source("R/mechanistic_effects.R")
source("R/virtual_population.R")
source("R/trial_designs.R")
source("R/cohort_simulation.R")
source("R/adjusted_analysis.R")
source("R/trial_evaluation.R")
source("R/optimization_sensitivity.R")

seed <- 20260726
reps <- as.integer(Sys.getenv("QSP_SEARCH_REPS", "400"))
n_fixed <- 150

vpop <- read_csv("outputs/virtual_population.csv", show_col_types = FALSE)
scenarios <- scenario_table()

make_design <- function(id, name, treatment_days, periods = 6,
                        washout_days = 0, assessment_fraction = 1,
                        baseline_days = 0) {
  data.frame(
    design_id = id, design_name = name,
    treatment_days = treatment_days,
    assessment_days = max(1, round(treatment_days * assessment_fraction)),
    washout_days = washout_days, periods = periods,
    baseline_days = baseline_days,
    adaptive = FALSE, parallel = FALSE, no_tablet = TRUE,
    sequence_type = "strategic3", stringsAsFactors = FALSE
  )
}

# Reference: the 42-56 day plateau identified by the duration sweep.
REFERENCE <- make_design("REF", "Reference 42-day strategic", 42)

catalogue <- list(REFERENCE)
add <- function(d) catalogue[[length(catalogue) + 1]] <<- d

for (td in c(14, 28, 56, 84, 112)) {
  add(make_design(paste0("DUR", td), paste0("Duration ", td, " d"), td))
}
for (k in c(3, 9)) {
  add(make_design(paste0("PER", k), paste0("Periods ", k), 42, periods = k))
}
for (w in c(14, 28, 56)) {
  add(make_design(paste0("WASH", w), paste0("Washout ", w, " d"), 42,
                  washout_days = w))
}
for (fr in c(0.25, 0.5)) {
  add(make_design(paste0("ASSESS", fr * 100),
                  paste0("Assessment last ", fr * 100, "%"), 42,
                  assessment_fraction = fr))
}
designs <- bind_rows(catalogue)
designs$dose_mg <- 20

# Dose arm: the mechanistic model now produces a genuine dose-response, so dose
# is a design variable for the first time.
for (dm in c(10, 40)) {
  d <- make_design(paste0("DOSE", dm), paste0("Dose ", dm, " mg"), 42)
  d$dose_mg <- dm
  designs <- bind_rows(designs, d)
}

# Enrichment: screen on a marker correlated with true susceptibility.
# marker_rho controls accuracy; enrich_fraction the proportion retained.
ENRICHMENT <- data.frame(
  label = c("ENR_rho50_top50", "ENR_rho80_top50", "ENR_rho80_top25"),
  marker_rho = c(0.50, 0.80, 0.80),
  keep_fraction = c(0.50, 0.50, 0.25),
  stringsAsFactors = FALSE
)

enrich_population <- function(v, marker_rho, keep_fraction, rng_seed) {
  set.seed(rng_seed)
  z <- qnorm(pmin(pmax(rank(v$susceptibility) / (nrow(v) + 1), 1e-6), 1 - 1e-6))
  marker <- marker_rho * z + sqrt(1 - marker_rho^2) * rnorm(nrow(v))
  keep <- marker >= quantile(marker, 1 - keep_fraction)
  v[keep, , drop = FALSE]
}

rows <- list()
z <- 1
for (si in seq_len(nrow(scenarios))) {
  srow <- scenarios[si, , drop = FALSE]
  sname <- srow$scenario[[1]]
  for (di in seq_len(nrow(designs))) {
    d <- designs[di, , drop = FALSE]
    v <- apply_scenario(vpop, srow, seed = seed + 100 * si,
                        dose_mg = d$dose_mg[[1]])
    cat(sprintf("  %-20s %s\n", sname, d$design_id[[1]]))
    rows[[z]] <- evaluate_design_fresh(
      v, d, sname, sample_sizes = n_fixed, n_replicates = reps,
      seed = seed + 10000 * si + 100 * di
    )
    z <- z + 1
  }
  # Enrichment arms, all at the reference design.
  v_base <- apply_scenario(vpop, srow, seed = seed + 100 * si)
  for (ei in seq_len(nrow(ENRICHMENT))) {
    e <- ENRICHMENT[ei, ]
    ve <- enrich_population(v_base, e$marker_rho, e$keep_fraction,
                            seed + 5000 + si * 10 + ei)
    d <- REFERENCE
    d$design_id <- e$label
    d$design_name <- sprintf("Enriched (marker rho %.2f, top %.0f%%)",
                             e$marker_rho, 100 * e$keep_fraction)
    cat(sprintf("  %-20s %s\n", sname, d$design_id))
    rows[[z]] <- evaluate_design_fresh(
      ve, d, sname, sample_sizes = n_fixed, n_replicates = reps,
      seed = seed + 20000 + 100 * si + ei
    )
    z <- z + 1
  }
}

trials <- bind_rows(rows)
perf <- summarize_trial_performance(trials)
write_csv(perf, "outputs/design_search_performance.csv")

all_designs <- bind_rows(
  designs,
  do.call(rbind, lapply(seq_len(nrow(ENRICHMENT)), function(i) {
    d <- REFERENCE
    d$design_id <- ENRICHMENT$label[i]
    d$design_name <- ENRICHMENT$label[i]
    d$dose_mg <- 20
    d
  }))
)
write_csv(all_designs, "outputs/design_search_catalogue.csv")

util <- add_design_utility(perf, all_designs, analysis = "adjusted")
ranking <- rank_designs_robustly(util)
write_csv(ranking, "outputs/design_search_ranking.csv")

cat("\nDesign search ranking (N=150, adjusted analysis):\n")
cat(sprintf("  %-16s %9s %9s %10s %9s\n",
            "design", "robust", "power10", "p-months", "dropout"))
for (i in order(-ranking$robust_utility)) {
  r <- ranking[i, ]
  p10 <- perf[perf$design_id == r$design_id &
                perf$scenario == "susceptible_10", ]
  cat(sprintf("  %-16s %9.4f %9.3f %10.0f %9.3f\n",
              r$design_id, r$robust_utility,
              if (nrow(p10)) p10$adjusted_power_or_type1[[1]] else NA_real_,
              r$mean_participant_months, r$mean_dropout_rate))
}
