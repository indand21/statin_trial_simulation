#!/usr/bin/env bash
# Run the full statin_trial_simulation pipeline and verification.
# Usage: bash run_all.sh   (from the repository root)
set -euo pipefail

Rscript R/run_pipeline.R
Rscript R/verify_surrogate.R
Rscript R/design_search.R
Rscript R/weight_sensitivity.R
Rscript R/parameter_uncertainty.R
Rscript R/export_derived_effects.R
Rscript R/analysis_enrich_dose_grid.R
Rscript R/analysis_lactone_sensitivity.R
Rscript R/analysis_statinwise_ppc.R
Rscript R/make_figures.R
Rscript R/validate_project.R
Rscript R/analysis_r1_objectives.R
Rscript R/analysis_r1_carryover_covariate.R
Rscript R/analysis_r1_borrowing.R
Rscript R/analysis_r1_estimand_horizon.R
Rscript R/analysis_r1_component_sensitivity.R
Rscript R/analysis_r1_component_merge.R
Rscript R/analysis_r1_worked_example.R

echo "Pipeline complete. See outputs/project_validation.txt for the audit result."
