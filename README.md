# Enhanced Elastic Net (EEN) for High-Dimensional Regression

[![R version](https://img.shields.io/badge/R-%3E%3D%204.0-blue)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

Code and outputs for:

> **"An Enhanced Elastic Net for High-Dimensional Regression with Structured Coefficient Patterns"**
> E. N. N. Nortey & E. Somua-Wiafe
> Journal of Statistical Planning & Inference (Submitted)

## Overview

EEN-D2 minimises

(1/2n)‖y − Xβ‖² + λ₁ Σⱼ wⱼ|βⱼ| + (λ₂/2) βᵀD₂ᵀD₂β,

with adaptive weights wⱼ from a ridge pilot tuned by leave-one-out CV and D₂ the second-difference operator. It is fitted by coordinate descent that keeps the off-diagonal penalty terms and stops on a KKT certificate.

The study evaluates the two ingredients as a 2×2 factorial (adaptive vs uniform weights × second- vs first-difference penalty: EEN-D2, EEN-D1, EN-D2, Smooth-LASSO) against the adaptive LASSO, LASSO, elastic net, fused LASSO, sparse fused LASSO and trend filtering. It has three parts:

1. **Simulation**: five coefficient structures and a bump-width sweep, n = 150, p = 500, AR(1) ρ = 0.7, 500 replications each.
2. **Real data**: seven responses from five public NIR and functional data sets (corn, Tecator ×3, gasoline, biscuit dough, Canadian weather), using nested repeated cross-validation.
3. **Semi-synthetic check**: the real corn spectra with a known two-band coefficient profile.

In brief, the two components act almost additively. The curvature penalty helps on smooth profiles; the adaptive weights help only when the true support is small. On real spectra EEN-D2 is competitive but shows no demonstrable predictive advantage, because those designs are close to low rank.

## Repository structure

| Path | Contents |
| :--- | :--- |
| `R/een_core.R` | Estimators, solvers and tuning shared by all analyses |
| `R/een_simulation.R` | Simulation study (writes `simulation_results/`, `checkpoints/` in the working directory) |
| `R/verify_checkpoints.R` | Re-runs sampled replications and checks they reproduce the stored results |
| `R/rename_checkpoints.R` | Utility to rename checkpoints after edits that do not touch `een_core.R` (dry run by default) |
| `R/parse_simulation_log.py` | Parses the final simulation log into tidy CSV tables |
| `R/make_simulation_figures.R`, `R/make_tables.py` | Figures and LaTeX table bodies from the stored outputs |
| `R/prepare_data.R`, `R/get_rawdata.sh` | Builds the real data sets from their R packages (or the CRAN GitHub mirror) |
| `R/een_empirical_methods.R`, `R/een_empirical.R`, `R/run_queues.sh` | Real-data study (nested repeated CV, checkpointed per split) |
| `R/summarise_empirical.R`, `R/make_empirical_figures.R`, `R/design_collinearity.R` | Real-data summaries, tests, figures, effective-dimension table |
| `R/een_semisynthetic.R`, `R/summarise_semisynthetic.R` | Semi-synthetic study |
| `R/validate_solvers.R`, `R/validate_solvers_cvxpy.py` | Checks of the solvers against CVXPY |
| `R/source_core.R` | Loads `een_core.R` without requiring `genlasso` (used by the real-data scripts) |
| `simulation_log.txt` | Console log of the final simulation run (code version `218255-94308a`) |
| `outputs/` | All tables, figures, per-split and per-replication results reported in the paper |
| `legacy/` | First-version scripts (September 2026); superseded, see `legacy/README.md` |

## Requirements

R ≥ 4.0 with `Matrix`, `glmnet`, `genlasso` (simulation only), `MASS`, `pls`, `ggplot2`, `dplyr`, `parallel`. For the real data: `caret`, `pls`, and optionally `pcv`, `ppls`, `prospectr`, `fda` (otherwise run `R/get_rawdata.sh`). Python ≥ 3.9 with `pandas`, `numpy` and, for the solver checks, `cvxpy`.

## Reproducing the results

Run everything from inside `R/`.

```bash
cd R

# Simulation (long: about one day on 15 cores; resumable from checkpoints/)
Rscript een_simulation.R
Rscript verify_checkpoints.R 6          # checks stored rows against fresh reruns

# Simulation tables and figures from the run's log
python3 parse_simulation_log.py ../simulation_log.txt ../outputs/simulation_tables
Rscript make_simulation_figures.R

# Real data (about 4 h on 2 cores; rerun run_queues.sh after any interruption)
Rscript prepare_data.R ../rawdata ../data
Rscript validate_solvers.R && python3 validate_solvers_cvxpy.py ../outputs/solver_validation
./run_queues.sh                          # wait until both queues finish
Rscript summarise_empirical.R && Rscript make_empirical_figures.R
Rscript design_collinearity.R

# Semi-synthetic study (about 3 h on one core)
Rscript een_semisynthetic.R narrow wide && Rscript summarise_semisynthetic.R

python3 make_tables.py                   # LaTeX table bodies in ../outputs/tables
```

## Notes on exact reproduction

- Simulation replication r uses seed 2026 + r; the folds are drawn after the data, so each replication is deterministic and independent of parallel scheduling.
- `code_version()` hashes `een_core.R` and the driver. Checkpoint file names include a hash of the configuration, so editing either file starts a fresh run.
- The real-data runs use seed 20261207 plus a per-data-set offset; 700-channel spectra are thinned to every second channel.
- `glmnet` defaults change between versions; the real-data scripts set the path-termination rules explicitly (`fdev = 0`, `devmax = 1`).

## Data

All data sets are public and distributed with R packages: corn (`pcv`; originally Cargill, via Eigenvector Research), Tecator (`caret`), gasoline (`pls`), biscuit dough (`ppls`), NIRsoil (`prospectr`), Canadian weather (`fda`). They are not redistributed here.

## Citation

```bibtex
@article{nortey2026een,
  title   = {An Enhanced Elastic Net for High-Dimensional Regression with Structured Coefficient Patterns},
  author  = {Nortey, E. N. N. and Somua-Wiafe, E.},
  journal = {Journal of Statistical Planning \& Inference},
  year    = {2026},
  note    = {Submitted}
}
```

## License

MIT. See [`LICENSE`](LICENSE).

## Contact

E. N. N. Nortey, ennnortey@ug.edu.gh;
E. Somua-Wiafe, esomua-wiafe@ug.edu.gh
