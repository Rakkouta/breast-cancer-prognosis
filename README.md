# Breast cancer progression prediction

Survival prediction models for documented disease progression in breast cancer, built in R for the [Novartis Breast Cancer Progression Prediction](https://www.kaggle.com/competitions/novartis-breastcancer) competition, with a Shiny app for individual and batch prediction.

**Live app:** https://rakkouta.shinyapps.io/breast-cancer-progression/
*(research demonstration trained on independently simulated synthetic data; not for clinical use)*

Developed by Xiao Li; project set and supervised by Dr. Junfeng Wang (Maastricht University).

## What the project does

- **Prediction problem.** Landmark at day 99 after treatment start: clinical history and measurements up to day 99 predict documented progression at 6, 12 and 24 months.
- **Data preparation.** Nine linked tables (baseline, ECOG, vital signs, quality of life, prior treatments, ECG …) are audited, cleaned and turned into 17 patient-level predictors. Imputation, coding and scaling are fitted inside each fold to avoid leakage.
- **Three models on the same folds.** Cox proportional hazards, random survival forest (`randomForestSRC`) and a neural Cox model (DeepSurv-type, written in base R).
- **Evaluation on a locked holdout.** Harrell's C, time-dependent AUC, IPCW Brier score and integrated Brier score, calibration intercept/slope, and decision curve analysis, with paired bootstrap intervals for model differences.
- **Synthetic data.** The competition data cannot be shared, so the repository includes a relational synthetic-data engine (`synthpop` CART plus conditional tree models) and a utility assessment (fidelity, train-synthetic/test-real style transfer, disclosure checks). All public results, and the deployed app, use synthetic data only.
- **Shiny app.**
  - *Individual prediction:* enter one patient's predictors and get the predicted 6-, 12- and 24-month risks and a progression-free survival curve.
  - *Batch prediction:* download an Excel template, upload up to 1,000 patients, choose one of the three models, and download the predicted 6-, 12- and 24-month risks. Inputs are checked against the supported ranges before prediction.

## Synthetic holdout results

Performance on the synthetic holdout (`results/public/synthesis_v2/evaluation/`). These numbers describe the synthetic data and do not estimate real-world performance.

| Metric | Cox | RSF | DeepSurv |
| --- | --- | --- | --- |
| Harrell's C | 0.59 | 0.60 | 0.60 |
| Time-dependent AUC, 12 months | 0.65 | 0.64 | 0.65 |
| Integrated Brier score, 0–24 months | 0.194 | 0.194 | 0.193 |
| Calibration slope, 12 months | 1.04 | 1.14 | 1.40 |

## Data availability

The competition data and every model or result derived from it stay local and are excluded by `.gitignore` (`data/raw/`, `results/private/`, `models/private/`). This repository contains only code, the variable schema, synthetic data generated from an independently simulated reference cohort, and results computed on that synthetic data. Fitted model objects (`models/public/`) and the app bundle (`shiny/assets/`) are not committed because of their size; `scripts/13_reproduce_synthetic.R` and `scripts/14_prepare_shiny.R` regenerate them.

## Setup

Open `breast-cancer-prognosis.Rproj` in RStudio. Extract the competition files under `data/raw/` (or set `BCP_DATA_DIR` to the input directory). The input is `train.csv` plus eight CSVs in `train/`. The downloadable test files are placeholders, not a validation cohort.

```r
source("scripts/setup.R")
source("tests/test_audit.R")
source("tests/test_preparation.R")
source("tests/test_modelling.R")
source("tests/test_extended_models.R")
source("tests/test_synthetic_data.R")
```

Report rendering requires Pandoc (included with RStudio). The modelling and synthesis dependencies include `randomForestSRC`, `synthpop` and `rpart`; the neural Cox implementation uses base R. If CRAN binaries are unavailable for your R version, use a supported R release or compatible package version. Record the version in the run log.

## Development run

Default source is `novartis`. Existing splits/folds are reused. Skip preparation if the current prepared files are already available.

```r
Sys.setenv(BCP_DATA_SOURCE="novartis")
source("scripts/01_data_audit.R")
source("scripts/02_render_audit.R")
source("scripts/03_prepare_features.R")
source("scripts/04_render_eda.R")
source("scripts/run_models.R")
```

`run_models.R` refits Cox, RSF and DeepSurv, renders both development reports and calculates development-only interpretation summaries. The current model specifications and predictor list are fixed baselines. All three use the same five development folds. Review `*_cv_warnings.csv` and model settings before opening the holdout. The comparison script stops on fit warnings; resolve serious issues before proceeding. If warnings are reviewed and acceptable, explicitly set `Sys.setenv(BCP_ACCEPT_FIT_WARNINGS="yes")` for that run.

```r
source("scripts/09_compare_models.R")
source("scripts/12_render_reports.R")
```

`BCP_BOOTSTRAP` controls the paired holdout bootstrap (default 200, use 0 for a smoke run; larger values for final intervals). The fixed holdout must not be used for tuning. Metrics include Harrell C, time-dependent ROC/AUC, calibration, Brier/IBS and decision curves. Intervals condition on the development fits and censoring distribution.

## Synthetic run (relational v2)

Start a fresh R session. The reference adapter builds an independent nine-table cohort. The engine is fitted on its 80% development partition; the reference holdout is reserved for utility assessment. Main-table variables, record counts and observed survival outcomes use sequential `synthpop` CART synthesis. Sparse count blocks and related records use conditional CART models, including missingness, record order and previous measurements. The same generation function can accept any compatible reference cohort.

```r
source("scripts/setup.R")
source("tests/test_synthetic_data.R")
Sys.setenv(BCP_REFERENCE_MODE="simulated")
source("scripts/13_reproduce_synthetic.R")
```

The full run generates the synthetic tables, runs the shared audit/preparation/model pipeline, compares three models on the synthetic holdout, checks regenerated file hashes and reloaded-model predictions, and runs the reference/synthetic utility assessment. The default reference size is 4000, the synthetic size 1600. This release uses `data/synthetic/v2/`, `results/public/synthesis_v2/` and `models/public/synthesis_v2/`; earlier outputs are left intact. Changing reference data, seeds, or sample size requires archiving those v2 directories first. `BCP_REFERENCE_N` and `BCP_SYNTHETIC_N` control the sizes. Use `BCP_BOOTSTRAP=0` for a quick software run, then restore 200 or more for a full evaluation.

If only generation is needed:

```r
Sys.setenv(BCP_DATA_SOURCE="synthetic", BCP_REFERENCE_MODE="simulated")
Sys.unsetenv("BCP_DATA_DIR")
source("scripts/11_generate_synthetic.R")
```

After a successful synthetic model run and holdout comparison, run `scripts/13b_assess_synthetic.R` in the same synthesis mode to regenerate the utility assessment without fitting the synthetic models again. The assessment fits reference models on reference development only. Inspect any `transfer_fit_warnings.csv` before proceeding; use `BCP_ACCEPT_TRANSFER_WARNINGS=yes` only for documented, acceptable warnings. The original synthetic model warning gate remains in place. See `docs/synthesis_notes.md` for the evaluation design, private reference switch, and limitations.

Reports: `07_synthetic_data.html` and `08_synthetic_data_assessment.html` under the v2 results `synthetic/` directory. The simulated-reference run does not read or learn from competition data. No dependency lockfile or completed runtime test is included in this source bundle.

## Layout

| Path | Contents |
| --- | --- |
| `config/` | Source, landmark, horizons and predictor specification |
| `R/` | Data loading, preparation, shared models and evaluation |
| `scripts/` | Analysis entry points |
| `data/` | Schema, dictionary and input directories |
| `reports/` | R Markdown reports |
| `docs/` | Cleaning decisions and modelling notes |
| `tests/` | Tests using independent fictional fixtures |
| `models/`, `results/` | Separate private and synthetic outputs |
| `shiny/` | Individual and batch prediction app |

## Working notes

- Time zero is day 99. Use `PROGRESSDAY - 99` and `PROGRESS` as supplied. The event is documented progression, not an assumed progression/death composite.
- Imputation, coding and scaling are fitted inside each analysis fold. No automatic outcome-driven selection.
- The holdout is from the training cohort; no clinical-trial external validation is available locally.
- Keep restricted inputs, predictions, fitted models, audit reports and derived results local. The competition's permissions govern use and release. A separate synthetic run does not grant permission to release restricted materials.

## Prediction application

See [shiny/README.md](shiny/README.md) for export, local testing and deployment. The application uses only models trained on independently simulated synthetic data.
