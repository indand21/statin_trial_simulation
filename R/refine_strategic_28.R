# Deprecated.
#
# Design J is now part of the single candidate catalogue in all_trial_designs()
# (R/trial_designs.R) and is evaluated by R/run_pipeline.R in the same pass as
# designs A-I.
#
# This script read outputs/design_performance_all.csv and
# outputs/candidate_designs_all.csv and overwrote both in place, so running it
# twice duplicated design J's 36 rows and broke the 432-row audit check. It also
# hard-coded adaptive_stop_rate = 0 for design J rather than measuring it.

stop(
  paste(
    "R/refine_strategic_28.R is deprecated. Design J is evaluated by",
    "R/run_pipeline.R via all_trial_designs(). Run: Rscript R/run_pipeline.R"
  ),
  call. = FALSE
)
