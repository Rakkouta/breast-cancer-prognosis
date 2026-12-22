# First modelling run

- Use the existing patient-level 80/20 split; do not regenerate it. Save five event-stratified development folds once.
- Start with `config/predictors.csv`. This is a working clinical feature set, not a selected or optimized model. The same candidate inputs will be used for the forest and neural model.
- Numeric inputs: median imputation and scaling, estimated on the analysis fold. Categorical inputs: retain sufficiently frequent levels (at least 10 records); map rare/unseen levels to the reference. Drop constants and exact linear dependencies. Review this simple policy before the final model freeze.
- Cox: Efron ties, main effects, no outcome-based selection. Review convergence warnings and Schoenfeld residual tests.
- Report Harrell C within each fold and cumulative/dynamic time-dependent ROC/AUC and IPCW Brier score at 183, 365, 730 days. Use horizon-specific risks, marginal IPCW and half credit for tied predictions. The censoring KM comes from the analysis fold. Fold SD is not a confidence interval.
- Prediction interface takes a patient-level feature table (no outcomes required), returning relative score, survival and absolute event-risk matrices. The stored training preprocessing and centered baseline hazard are required for prediction.
- Do not use the holdout until all three models and evaluation settings are fixed. The downloadable competition test files are placeholders.
- Keep real-data predictions, model objects, reports and split files private. Public runs require independently shareable data and separately fitted models.

Open: run the tests and Cox scripts in R, check warnings and whether the initial predictor set is adequate. Add forest and neural Cox implementations next.

## Forest, neural Cox and final comparison

Use the existing 17-variable specification and five folds. RSF: 500 trees, log-rank, nodesize 15, square-root mtry. DeepSurv-type model: two tanh hidden layers (32,16), Breslow partial likelihood, weight penalty 0.01, bounded L-BFGS-B, up to 300 iterations. Fixed initial settings; no tuning. Review optimizer status and warnings before opening the holdout. The forest score is ensemble mortality; Cox scores are centered log relative hazards. Absolute risks are the common horizon-specific outputs.

Holdout: C-index, IPCW cumulative/dynamic AUC and ROC, IPCW Brier, trapezoidal IBS over 0–730 days, horizon-specific IPCW logit calibration intercept/slope, grouped KM calibration, IPCW DCA (illustrative thresholds 0.05–0.60). The development marginal censoring distribution is used throughout. Unsupported estimates remain NA. Paired bootstrap resamples holdout patients, conditional on fitted models and censoring distribution; default 200 replicates. Differences are alternative minus Cox.

Interpretation uses development profiles only: Cox coefficients, grouped raw-input permutation importance (365-day Brier change, apparent), and partial dependence. These are not causal estimates. No clinical decision is established by DCA.

Synthetic mode runs the same nine-table workflow with independent reference simulation, CART synthesis and conditional longitudinal/outcome simulation. No restricted inputs or fits are used. Synthetic performance does not estimate real-world performance. Record session information and input/code hashes, and check reloaded predictions.

## Neural Cox convergence

The initial 32/16 network with weight penalty 0.01 reached the iteration cap in development resampling. Try a smaller 16/8 network with weight penalty 0.05, up to 2000 iterations and projected-gradient tolerance 1e-5. Record the loss, optimizer status and projected gradient for each fold and the full development fit. Keep the existing split, folds and predictor specification. Do not open the holdout while unresolved fitting warnings remain.
