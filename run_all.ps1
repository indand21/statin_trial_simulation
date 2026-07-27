# Run the full statin_trial_simulation pipeline and verification.
# Usage: ./run_all.ps1   (from the repository root)
$ErrorActionPreference = "Stop"

Rscript R\run_pipeline.R
Rscript R\verify_surrogate.R
Rscript R\design_search.R
Rscript R\weight_sensitivity.R
Rscript R\parameter_uncertainty.R
Rscript R\make_figures.R
Rscript R\validate_project.R

Write-Host "Pipeline complete. See outputs/project_validation.txt for the audit result."
