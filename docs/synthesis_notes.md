# Synthesis notes

## Interface and design

`simulate_reference_data(schema, n, seed)` makes a complete independent reference cohort. `load_synthesis_reference()` is the only source adapter. `reference_split()` partitions patients and their linked rows before synthesis. `generate_synthetic_data(reference_data, n, seed)` accepts the development nine-table list, not a file path or a source label. It does not call the simulator or read the raw data. Existing `read_cohort()`, `clean_cohort()`, `make_features()`, and model functions are shared.

Main table: generate nonconstant core variables, eight record counts and the observed event/time pair sequentially using `synthpop::syn(method="cart")`, with explicit low-cardinality factors and `cart.minbucket=15`. Restore constant and all-missing fields. Sparse coded count fields use conditional tree draws, with group totals, selected patient anchors and the preceding count; a zero total cannot coexist with an observed positive category count.

Related tables: fit pooled conditional row models for each field using core patient anchors, record counts, row rank, previous time/value and previous fields in the current record. Generate by patient and record rank. Earlier tables' latest values serve as additional anchors. Categorical response codes use classification trees; numerical fields use regression trees and empirical sampling from fitted-value groups. Missingness is a separate binary tree; constant or sparse targets fall back to empirical draws. Numeric-coded predictors in these trees are treated as numeric splits, a modelling approximation. The custom trees use minbucket 15, maxdepth 5, cp .01. New patient identifiers are created; full source trajectories are not copied as units. The procedure can reproduce individual observed values and combinations by chance. Observed event status and follow-up are synthesized jointly with baseline and count fields; the engine does not model latent event/censoring times separately. Related fields are conditional on the observed outcome to approximate the joint distribution, not supplied with outcomes at model prediction time.

Temporal order is constrained, post-landmark dates disallowed, inconsistent generated prior-treatment end dates set to missing and generated systolic values below diastolic set equal to diastolic. Same-day records can still occur and are handled by existing cleaning. The procedure is approximate; it does not guarantee all clinical, coding, or cross-table relationships, or a full MedDRA hierarchy. There is no guarantee of better fidelity than a simpler synthesis approach.

## Utility assessment

Default reference n=4000, 80/20 split, generated n=1600, 80/20 split. The synthesis fit uses reference development only. No test-set tuning. Distributional diagnostics compare reference development and the complete generated cohort. Association comparisons use reference and synthetic development. Clinical predictor distributions, missingness, pairwise Spearman correlations, record coverage/count distributions, longitudinal change/within-patient SD/gaps, observed survival and reverse-KM follow-up are reported. Numeric marginal distances are KS; coded marginal distances are total variation including missingness. Univariable HRs use common levels or reference SD. Unsupported estimates remain missing.

All models are refitted on their own development partition. TRTR, TSTS, TSTR and TRTS evaluate fixed models on the respective target holdout. IPCW uses the target development censoring distribution (marginal censoring assumption). Model comparisons on each target use the same patients and time horizons. Transfer results are point estimates (no transfer bootstrap). The usual synthetic holdout comparison retains its paired bootstrap. Unequal training sample sizes, approximate synthesis, and case mix can affect performance differences; this is one split and one synthetic draw. Synthetic holdout data originate from the reference-development synthesis fit, so this is not clinical external validation. Decision curves are illustrative without a specified intervention.

Disclosure checks: exact non-ID table rows and selected-feature matches, minimum mixed-type distances to reference development, and comparison with independent reference holdout distances. These are screening diagnostics only, not formal anonymity, attack-resistance, or differential privacy guarantees. The procedure can reproduce rare values, and small leaves or fallback draws can reveal information. A real-reference run needs separate risk assessment and release authorization, including consideration of rare cases, trajectory-level and membership/attribute disclosure; no public export is implemented for that mode.

## Run with an authorized real reference (private only)

Do not use this option without explicit authorization for synthesis. The switch is a local confirmation, not evidence that permission has been granted. Authorization to synthesize is separate from permission to publish the outputs.

```r
Sys.setenv(BCP_REFERENCE_MODE="novartis",
           BCP_REFERENCE_AUTHORIZED="yes",
           BCP_REFERENCE_DIR="data/raw")
source("scripts/13_reproduce_synthetic.R")
Sys.unsetenv(c("BCP_REFERENCE_MODE","BCP_REFERENCE_AUTHORIZED","BCP_REFERENCE_DIR"))
```

This runs the same engine with the Novartis training cohort instead of the independent reference, splits by patient using the fixed seed, and writes under `data/private/synthetic_v2/`, `results/private/synthesis_v2/` and `models/private/synthesis_v2/`. All remain Git-ignored. No reference rows, synthesis models, or reference-trained transfer models are written into the public directories. Do not use the test placeholder as a reference or evaluation cohort. Review the split and audit first. A later real reference may require further domain-specific constraints; compatibility is not a guarantee of statistical quality.

## Repeat or resume

Versioned v2 paths leave earlier runs unchanged. The generator records reference-development and synthetic CSV hashes and refuses to replace an existing v2 experiment with different inputs. For a new experiment, archive all three v2 directories for that source first. The reproduction script repeats generation and checks saved-model predictions, not a second full refit or cross-platform equality. `13b_assess_synthetic.R` can be run separately after model comparison; it refits only the reference models. For a simulated run, use `BCP_DATA_SOURCE=synthetic` and unset `BCP_DATA_DIR`; for an authorized real-reference run use `BCP_DATA_SOURCE=synthetic_private` and the authorization variables. Review any warnings before accepting them. No warning bypass is automatic.

The code has been statically checked; run the unit tests and reports in R before treating this implementation as validated.
'''
