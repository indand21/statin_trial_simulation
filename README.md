# statin_trial_simulation

Quantitative systems pharmacology (QSP) simulation and design optimization for
n-of-1 trials of statin-associated muscle symptoms. The code implements an
atorvastatin PK–QSP–symptom model, derives each virtual participant's symptom
effect and onset kinetics from that model, builds a qualified virtual
population, and evaluates candidate n-of-1 trial designs by replicated
clinical-trial simulation under a protocol-consistent, carryover-adjusted
analysis.

This repository is **self-contained and fully reproducible**: it requires no
external input data (all parameters and evidence anchors are defined in code),
runs from a fixed random seed, and ships an automated integrity-and-validity
audit so results can be independently verified.

## Requirements

- **R ≥ 4.1** (tested with base R; no compilation required)
- CRAN packages: `deSolve`, `dplyr`, `ggplot2`, `lhs`, `patchwork`, `readr`, `tidyr`

Install them with:

```bash
Rscript install_dependencies.R
```

## Run the full pipeline

Run from the repository root (scripts use paths relative to it):

```bash
# Unix / macOS / Git Bash
bash run_all.sh
```

```powershell
# Windows PowerShell
./run_all.ps1
```

Or step by step, in this order:

```bash
Rscript R/run_pipeline.R          # 1. mechanistic model, virtual population, qualification, full design evaluation
Rscript R/verify_surrogate.R      # 2. agreement of the reduced model with the full ODE
Rscript R/design_search.R         # 3. search over duration, periods, washout, dose, assessment fraction, enrichment
Rscript R/weight_sensitivity.R    # 4. sensitivity of the recommendation to the utility weights
Rscript R/parameter_uncertainty.R # 5. propagation of mechanistic parameter uncertainty into the ranking
Rscript R/make_figures.R          # 6. figures and compact export tables
Rscript R/validate_project.R      # 7. 28-check integrity and statistical-validity audit
```

All results are written to `outputs/` (created automatically; git-ignored).

## Verify the results

`R/validate_project.R` runs 28 checks — file completeness, virtual-population
size, model- and virtual-population qualification coverage, solver checks, the
complete 432-configuration design grid, null type-I error and interval
coverage, calibration of the recommended analysis under the null, agreement of
the reduced model with the full ODE, absence of reused latent draws, and more.
On success it prints:

```
OVERALL: PASS (28/28 checks passed)
```

and writes `outputs/project_validation.txt`. Independent verification therefore
requires only running the pipeline and confirming that line.

## Reproducibility and runtime

The pipeline is deterministic (seed `20260725`) and idempotent. Full settings
(1,000 trial replicates, 50,000 candidate parameter sets, 5,000-patient virtual
population) are computationally intensive. For a fast end-to-end smoke test that
exercises the entire pipeline at reduced fidelity, lower the workload with
environment variables:

```bash
QSP_TRIAL_REPS=100 QSP_CANDIDATES=10000 QSP_VPOP_SIZE=2000 Rscript R/run_pipeline.R
```

| Variable | Default | Purpose |
|---|---|---|
| `QSP_TRIAL_REPS` | 1000 | trial replicates per configuration |
| `QSP_CANDIDATES` | 50000 | Latin-hypercube candidate parameter sets |
| `QSP_VPOP_SIZE` | 5000 | virtual-population size |

Reduced settings change the numbers but not the workflow; reproduce the
published results with the defaults.

## Code map

- `R/parameters.R` — evidence anchors, parameter distributions, scenarios, and candidate designs; qualification targets labelled calibration, identity, or validation
- `R/qsp_model.R` — ODE model, period-response reduction, solver checks, and qualification
- `R/mechanistic_effects.R` — derives each participant's effect size and onset kinetics from the ODE
- `R/virtual_population.R` — Latin-hypercube candidate generation, virtual-population selection, and susceptibility assignment
- `R/cohort_simulation.R` — vectorised cohort simulation and sequence generation
- `R/trial_evaluation.R` — replicated trials with independent cohorts per replicate
- `R/adjusted_analysis.R` — the protocol's recommended analysis (period, previous treatment, carryover) and tipping-point sensitivity
- `R/trial_designs.R` — design catalogue, dropout/adherence/carryover mechanisms, and individual posterior classification
- `R/optimization_sensitivity.R` — utility function, design ranking, washout analysis, and global sensitivity
- `R/run_pipeline.R` — full evaluation of all catalogue designs in a single idempotent pass
- `R/verify_surrogate.R` — agreement of the reduced models with the full ODE
- `R/design_search.R` — search over duration, periods, washout, dose, assessment fraction, and enrichment
- `R/weight_sensitivity.R` — sensitivity of the recommendation to the utility weights
- `R/parameter_uncertainty.R` — propagation of mechanistic parameter uncertainty into the ranking
- `R/make_figures.R` — figures and compact export tables
- `R/validate_project.R` — 28-check integrity, completeness, and statistical-validity audit
- `R/refine_design.R`, `R/refine_strategic_28.R` — deprecated stubs retained for provenance; their designs are in the main catalogue
- `R/analysis_enrich_dose_grid.R` — enrichment-by-dose 2x2 factorial (supplementary Table S1); run after the main pipeline
- `R/analysis_lactone_sensitivity.R` — sensitivity of the 40 mg finding to the muscle-lactone pathway weight (supplementary Table S2); run after the main pipeline
- `R/analysis_statinwise_ppc.R` — StatinWISE operating-characteristic posterior-predictive check (supplementary Table S3); run after the main pipeline

## Key output files

- `outputs/optimized_design.csv` — selected design and selection basis
- `outputs/optimized_design_operating_characteristics.csv` — selected design across all scenarios
- `outputs/design_ranking_all.csv` — robust ranking of all design/sample-size choices
- `outputs/design_performance_all.csv` — configuration-level operating-characteristic summaries
- `outputs/model_qualification.csv` — external model qualification
- `outputs/virtual_population_qualification.csv` — virtual-population checks
- `outputs/washout_analysis.csv` — residual-injury washout analysis
- `outputs/global_sensitivity_indices.csv` — global sensitivity results
- `outputs/surrogate_verification.csv` — reduced-model vs full-ODE agreement
- `outputs/figures/` — figures
- `outputs/project_validation.txt` — automated audit report

## License

Released under the MIT License (see `LICENSE`).

## Citation

If you use this code, please cite the associated manuscript and this repository;
see `CITATION.cff`.
