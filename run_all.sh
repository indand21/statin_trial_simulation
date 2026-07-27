#!/usr/bin/env bash
# Run the full statin_trial_simulation pipeline and verification.
# Usage: bash run_all.sh   (from the repository root)
set -euo pipefail

Rscript R/run_pipeline.R
Rscript R/verify_surrogate.R
Rscript R/design_search.R
Rscript R/weight_sensitivity.R
Rscript R/parameter_uncertainty.R
Rscript R/make_figures.R
Rscript R/validate_project.R

echo "Pipeline complete. See outputs/project_validation.txt for the audit result."
