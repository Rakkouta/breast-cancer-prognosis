# Run notes

## Development and holdout

1. Keep the existing prepared features and fixed split, unless a documented cleaning change requires regeneration.
2. Install dependencies and run the unit tests. Run `scripts/run_models.R` to refit all models and produce fold metrics.
3. Review the fitting warnings and inspect the development results. `scripts/09_compare_models.R` writes `fit_warnings.csv` before accessing the holdout. A nonzero neural optimizer code means the convergence criterion was not met; check objective and warnings, consider revising development settings and rerun development fits before locking. Do not ignore separation or nonfinite fits.
4. After locking, run the holdout evaluation and reports. The same patients, censoring weights and horizons are used. Use `BCP_BOOTSTRAP=0` for a quick software check on synthetic data; use 200 or more for a full run. Bootstrap estimates are conditional on fitted models, not full development uncertainty.

## Reproduction

Start a fresh R session for synthetic mode. `scripts/13_reproduce_synthetic.R` fits the relational engine on reference development, generates the source tables, uses the same scripts, compares hashes of an independently repeated same-seed generation, records session/package versions and checks persisted models against saved predictions. It then fits reference models and evaluates four train/test combinations. See `docs/synthesis_notes.md`. It does not test cross-platform bitwise equality or automatically repeat all model training a second time. For a second full run, archive the first public outputs and compare metrics and predictions after repeating the script with the same R/package environment. A lockfile can be added after successful local installation (e.g. `renv::snapshot()`); no tested lockfile is included yet.

For external release, create a clean separate checkout. Include only permitted source material and independently generated synthetic artifacts; do not copy private folders or old Git history. Check tracked files and embedded report/model content before pushing. Generated synthetic model objects are intended for the later prediction app; real competition-trained fits stay local. The default run has an independent reference; the authorized real-reference option is private-only and requires additional release review.
