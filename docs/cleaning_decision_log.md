# Cleaning decisions

First pass after the training audit. These rules are deterministic; revisit if the preparation report exposes unexpected values.

| Item | Working decision |
| --- | --- |
| Raw data | Read-only. Save intermediate files under results/private. |
| IDs and time | Stop for missing/duplicate main IDs, orphan IDs, nonfinite values or post-landmark dates. |
| Identical auxiliary rows | Collapse identical recorded rows; there is no separate event identifier to distinguish them. |
| Same-day visits | Median for continuous values; maximum for ECOG and QT category. Keep counts of distinct visit days. |
| Undated visits | Do not use in dated features. Log excluded rows. |
| Prior treatment dates | Set end date to missing if before start. Preserve other recorded fields. Do not infer the correct date. |
| Coded counts | Fill missing component counts with zero only when the corresponding total is known to be zero. Stop if a recorded component contradicts that total. Preserve missing codes when total is positive, including pruned SAE categories. |
| Absent tables | Keep the patient. Zero recorded visits or treatments; clinical values remain missing. |
| Unknown codes | Retain source codes for now. Treat categorical codes appropriately in preprocessing. |
| Numeric extremes | No automatic clipping or recoding. |
| Constant and sparse fields | Keep in the feature bank. Filter within training resamples. |
| Outcome | PROGRESS, PROGRESSDAY - 99; no additional composite event. |
| Split | Fixed 80/20 patient-level split stratified by event, seed 2026. Reuse the saved split. Detailed EDA uses development only. |

## Feature notes

Baseline measurement: last observed on or before treatment start. Latest: last observed through the landmark. Change requires an observed baseline and an observed post-start measurement. Missing history is not proof of no treatment. No model-based imputation or scaling here. The feature bank is not a final model specification.
