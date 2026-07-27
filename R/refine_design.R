# Deprecated.
#
# Designs G, H, and I are now part of the single candidate catalogue in
# all_trial_designs() (R/trial_designs.R) and are evaluated by R/run_pipeline.R
# in the same pass as designs A-F.
#
# This script read outputs/design_performance_all.csv, appended its own rows,
# and wrote the file back in place, so running it twice duplicated rows and
# broke the 432-row audit check. It also re-scored designs A-F retroactively,
# because the utility function normalised cost by the maximum participant-months
# present in the table at the time of scoring.

stop(
  paste(
    "R/refine_design.R is deprecated. Designs G, H, and I are evaluated by",
    "R/run_pipeline.R via all_trial_designs(). Run: Rscript R/run_pipeline.R"
  ),
  call. = FALSE
)
