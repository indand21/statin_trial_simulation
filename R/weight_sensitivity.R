# Sensitivity of the design recommendation to the utility weights.
#
# The nine component weights and the 0.70/0.30 mean/p10 robustness split are
# prespecified literals. They appear nowhere in the manuscript, and the original
# brief specified a different functional form and required prospective
# elicitation from patients, trialists, lipid clinicians, pharmacologists,
# statisticians, and regulators. Section 11 concedes that the weights materially
# influence the decision, but nothing quantified how much.
#
# This matters more now than it did for v1. The recommendation rests on a real
# trade-off -- the selected design has markedly better statistical performance
# but costs roughly 9.5 months per participant and about 40% dropout, against
# roughly 5 months and 22% for the 28-day designs -- and the weights are what
# adjudicate it.
#
# Three analyses are produced:
#   1. Dirichlet resampling of the whole weight vector, at three levels of
#      concentration, reporting how often each design is selected.
#   2. One-at-a-time sweeps of each weight, reporting where the selection flips.
#   3. A sweep of the robustness split.

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

source("R/parameters.R")
source("R/qsp_model.R")
source("R/mechanistic_effects.R")
source("R/virtual_population.R")
source("R/trial_designs.R")
source("R/optimization_sensitivity.R")

ELIGIBLE_DESIGNS <- c("D", "E", "G", "H", "I", "J")
MIN_SAMPLE_SIZE <- 150

perf <- read_csv("outputs/design_performance_all.csv", show_col_types = FALSE)
designs <- all_trial_designs()

select_under <- function(weights, mean_weight = ROBUSTNESS_MEAN_WEIGHT) {
  u <- add_design_utility(perf, designs, analysis = "adjusted",
                          weights = weights)
  rk <- rank_designs_robustly(u, mean_weight = mean_weight)
  el <- rk[rk$design_id %in% ELIGIBLE_DESIGNS &
             rk$sample_size >= MIN_SAMPLE_SIZE, , drop = FALSE]
  el <- el[order(el$rank), , drop = FALSE]
  list(
    config = paste0(el$design_id[1], "/", el$sample_size[1]),
    design = el$design_id[1],
    unconstrained = paste0(rk$design_id[1], "/", rk$sample_size[1])
  )
}

base <- select_under(UTILITY_WEIGHTS)
cat(sprintf(
  "Prespecified weights select %s (unconstrained optimum %s)\n\n",
  base$config, base$unconstrained
))

# 1. Dirichlet resampling ----------------------------------------------------
rdirichlet <- function(n, alpha) {
  g <- matrix(rgamma(n * length(alpha), shape = alpha), nrow = n, byrow = TRUE)
  g / rowSums(g)
}

set.seed(20260726)
n_draw <- 1500
dir_rows <- list()
for (conc in c(200, 50, 20)) {
  alpha <- UTILITY_WEIGHTS * conc
  draws <- rdirichlet(n_draw, alpha)
  colnames(draws) <- names(UTILITY_WEIGHTS)
  picks <- vapply(seq_len(n_draw), function(i) {
    w <- draws[i, ]
    names(w) <- names(UTILITY_WEIGHTS)
    select_under(w)$config
  }, character(1))
  tab <- sort(table(picks), decreasing = TRUE)
  cat(sprintf(
    "Dirichlet concentration %3d (weight SD about %.3f on the largest weight):\n",
    conc, sqrt(UTILITY_WEIGHTS[["individual_score"]] *
                 (1 - UTILITY_WEIGHTS[["individual_score"]]) / (conc + 1))
  ))
  for (nm in names(tab)[seq_len(min(5, length(tab)))]) {
    cat(sprintf("   %-8s %5.1f%%\n", nm, 100 * tab[[nm]] / n_draw))
  }
  cat("\n")
  dir_rows[[length(dir_rows) + 1]] <- data.frame(
    concentration = conc,
    config = names(tab),
    frequency = as.numeric(tab) / n_draw
  )
}
write_csv(bind_rows(dir_rows), "outputs/weight_sensitivity_dirichlet.csv")

# 2. One-at-a-time sweeps ----------------------------------------------------
oat_rows <- list()
cat("One-at-a-time weight sweeps (remaining weights rescaled proportionally):\n")
for (nm in names(UTILITY_WEIGHTS)) {
  grid <- seq(0, 0.6, by = 0.02)
  picks <- vapply(grid, function(v) {
    w <- UTILITY_WEIGHTS
    others <- setdiff(names(w), nm)
    rest <- 1 - v
    w[others] <- UTILITY_WEIGHTS[others] / sum(UTILITY_WEIGHTS[others]) * rest
    w[nm] <- v
    select_under(w)$config
  }, character(1))
  oat_rows[[nm]] <- data.frame(weight = nm, value = grid, config = picks)
  flips <- unique(picks)
  changes <- which(picks[-1] != picks[-length(picks)])
  cat(sprintf(
    "  %-22s selections: %-28s flip points: %s\n",
    nm, paste(flips, collapse = " "),
    if (length(changes)) {
      paste(sprintf("%.2f", grid[changes + 1]), collapse = " ")
    } else {
      "none"
    }
  ))
}
write_csv(bind_rows(oat_rows), "outputs/weight_sensitivity_one_at_a_time.csv")

# 3. Robustness split --------------------------------------------------------
cat("\nRobustness split (mean vs 10th-percentile utility):\n")
split_rows <- lapply(seq(0, 1, by = 0.05), function(mw) {
  data.frame(mean_weight = mw, config = select_under(UTILITY_WEIGHTS, mw)$config)
})
split_rows <- bind_rows(split_rows)
write_csv(split_rows, "outputs/weight_sensitivity_robustness_split.csv")
tab <- table(split_rows$config)
for (nm in names(tab)) {
  rng <- range(split_rows$mean_weight[split_rows$config == nm])
  cat(sprintf("  %-8s selected for mean weight %.2f to %.2f\n", nm, rng[1], rng[2]))
}

cat("\nWritten: outputs/weight_sensitivity_dirichlet.csv,",
    "outputs/weight_sensitivity_one_at_a_time.csv,",
    "outputs/weight_sensitivity_robustness_split.csv\n")
