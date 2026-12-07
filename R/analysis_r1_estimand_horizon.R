# Revision 1, analysis F: what a finite period can and cannot estimate.
#
# Reviewer 1 asked why interval coverage for the long-term-use effect collapses
# under slow recovery, and whether the estimand should be symptom burden over a
# clinically relevant interval such as 10 years instead of indefinite exposure.
#
# This script needs no trial simulation. For each scenario population it
# computes the mean pharmacological effect, in points on the 0-10 scale,
#   * averaged over several exposure windows starting from no residual effect
#     (days 1-14, 1-28, 1-56, 29-56 and 50-56);
#   * averaged over the first 1, 5 and 10 years of continuous use;
#   * at the plateau.
# It also reports how long true responders take to reach 90% of their plateau.
#
# Two things follow directly from the output. The 10-year average and the
# plateau are the same number to within 2% in every scenario, so replacing
# "indefinite exposure" by a 10-year horizon is a clearer definition of the
# same estimand and does not change what the trial has to estimate. And the
# share of the plateau that a 56-day period reaches falls from about 90% to
# about 60% under slow recovery, which is the whole of the coverage problem.
#
# Usage: Rscript R/analysis_r1_estimand_horizon.R   (after run_pipeline.R)

source("R/r1_common.R")

vpop <- r1_read_vpop()
scenarios <- scenario_table()

rows <- lapply(scenarios$scenario, function(sname) {
  v <- r1_scenario_population(vpop, sname)
  resp <- v$true_responder
  w <- function(td, ad) mean(r1_window_effect(v, td, ad))
  plateau <- mean(v$asymptotic_effect * v$adherence_scenario)
  t90 <- log(10) / (log(2) / v$onset_half_scenario)
  data.frame(
    scenario = sname,
    responder_fraction = mean(resp),
    plateau = plateau,
    days_1_14 = w(14, 14),
    days_1_28 = w(28, 28),
    days_1_56 = w(56, 56),
    days_29_56 = w(56, 28),
    days_50_56 = w(56, 7),
    year_1 = mean(r1_horizon_effect(v, 365)),
    year_5 = mean(r1_horizon_effect(v, 1826)),
    year_10 = mean(r1_horizon_effect(v, 3652)),
    onset_half_median_responders = if (any(resp)) {
      stats::median(v$onset_half_scenario[resp])
    } else {
      NA_real_
    },
    days_to_90pct_median_responders = if (any(resp)) {
      stats::median(t90[resp])
    } else {
      NA_real_
    },
    repair_half_median = stats::median(v$repair_half_scenario),
    stringsAsFactors = FALSE
  )
})
out <- bind_rows(rows)
for (nm in c("days_1_14", "days_1_28", "days_1_56", "days_29_56",
             "days_50_56", "year_1", "year_5", "year_10")) {
  out[[paste0("share_", nm)]] <- ifelse(out$plateau > 0, out[[nm]] / out$plateau, NA)
}
write_csv(out, "outputs/r1_estimand_horizon.csv")
print(as.data.frame(lapply(out, function(x) {
  if (is.numeric(x)) round(x, 3) else x
})), row.names = FALSE)
