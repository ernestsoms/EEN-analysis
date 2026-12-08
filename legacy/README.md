# Legacy scripts (first version, September 2026)

These two scripts were the repository's original contents. They implement the
first version of the study and **do not reproduce the current manuscript**.
They are kept for the record only.

Main differences from the current code in `R/`:

| | Legacy | Current |
|---|---|---|
| Methods | EEN, LASSO, Elastic Net, Adaptive LASSO | four factorial EEN arms + six competitors (+ PLS in the real-data study) |
| Ridge pilot for the weights | fixed λ = 1 | λ chosen by closed-form leave-one-out CV |
| Tuning grid | 6 × 6 absolute values | 20-point relative λ₁ path × {0 ∪ 10 log-spaced λ₂}, scaled to the data |
| Convergence | max \|Δβ\| < 1e-6 (unreliable for second-difference penalties) | KKT certificate |
| Simulation design | `MASS::mvrnorm`, one scenario | AR(1) recursion, five scenarios + bump-width sweep |
| Corn inference | paired t-test on 20 repetition-level RMSEs (ignores overlap between CV training sets) | Nadeau–Bengio corrected test, Holm-adjusted |

Because the design generator differs, the same seed gives a different design
matrix in the legacy and current simulation code.
