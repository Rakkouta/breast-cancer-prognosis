# Grouped raw-predictor permutation importance. Fixed model, development data only;
# apparent importance (not held-out importance). Correlated predictors complicate interpretation.
permutation_importance <- function(model,predict,dev,spec,horizon=365L,repeats=5L,seed=2028L) {
  stopifnot(repeats>=1L); set.seed(seed)
  base <- predict(model,dev,horizon)
  baseline <- ipcw_brier(dev,dev,base$risk[,1],horizon)
  orders <- replicate(repeats,sample.int(nrow(dev)),simplify=FALSE)
  do.call(rbind,lapply(spec$variable,function(v) {
    used <- v %in% names(model$prep$rules)
    changes <- vapply(orders,function(i) {
      d <- dev; d[[v]] <- dev[[v]][i]
      ipcw_brier(dev,dev,predict(model,d,horizon)$risk[,1],horizon)-baseline
    },numeric(1))
    data.frame(variable=v,preprocessing_retained=used,mean_delta_brier=mean(changes),sd_delta_brier=sd(changes),repeats=repeats)
  }))
}
# Partial dependence on the original input scale, averaged over development profiles.
partial_risk <- function(model,predict,dev,variable,horizon=365L) {
  x <- dev[[variable]]; x <- x[!is.na(x)]
  if(!length(x)) return(NULL)
  values <- unique(as.numeric(quantile(x,seq(.1,.9,.1),names=FALSE)))
  data.frame(variable=variable,value=values,risk=vapply(values,function(v) {
    d <- dev; d[[variable]] <- v
    mean(predict(model,d,horizon)$risk[,1])
  },numeric(1)))
}
