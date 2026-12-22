source("config/project.R")
source("R/model_registry.R")
source("R/evaluation.R")
prep_dir <- file.path(project_config$result_dir,"preparation")
dev <- read_development(prep_dir)
models <- load_locked_models(dev)
reg <- model_registry(); h <- project_config$horizons_days
# Do not open the holdout until all three development fits are available.
# Warnings need explicit review, especially convergence warnings.
out <- file.path(project_config$result_dir,"evaluation"); dir.create(out,recursive=TRUE,showWarnings=FALSE)
warning_log <- do.call(rbind,lapply(names(models),function(k) {
  f <- read.csv(file.path(project_config$result_dir,"modelling",paste0(k,"_cv_warnings.csv")),stringsAsFactors=FALSE)
  rbind(data.frame(model=k,fit="development",warning=paste(models[[k]]$warnings,collapse=" | ")),
    data.frame(model=k,fit=paste("fold",f$fold),warning=f$warning))
}))
write.csv(warning_log,file.path(out,"fit_warnings.csv"),row.names=FALSE)
if(any(!is.na(warning_log$warning) & nzchar(warning_log$warning)) && Sys.getenv("BCP_ACCEPT_FIT_WARNINGS")!="yes")
  stop("Review evaluation/fit_warnings.csv. Resolve serious issues; if acceptable set BCP_ACCEPT_FIT_WARNINGS=yes before final evaluation.")
valid <- read_holdout(prep_dir)
stopifnot(!any(dev$patient_id %in% valid$patient_id))
grid <- sort(unique(c(0,seq(30,max(h),by=30),h)))
pred <- lapply(names(models),function(k) reg[[k]]$predict(models[[k]],valid,grid)); names(pred) <- names(models)
for(p in pred) stopifnot(all(p$risk>=0&p$risk<=1),all(abs(p$risk+p$survival-1)<1e-8),
  all(apply(p$risk,1,function(x) all(diff(x)>=-1e-8))))
eval <- lapply(pred,function(p) score_predictions(dev,valid,p,h,grid))
for(n in c("metrics","roc","calibration","dca","brier")) {
  combined <- do.call(rbind,lapply(names(eval),function(k) {
    d <- eval[[k]][[n]]; cbind(model=rep(k,nrow(d)),d)
  }))
  write.csv(combined,file.path(out,paste0(n,".csv")),row.names=FALSE)
}
B <- as.integer(Sys.getenv("BCP_BOOTSTRAP",unset="200")); stopifnot(!is.na(B),B>=0)
boot <- bootstrap_comparison(dev,valid,pred,h,grid,lapply(eval,`[[`,"metrics"),B=B)
if(B>0) {
  write.csv(boot$intervals,file.path(out,"intervals.csv"),row.names=FALSE)
  write.csv(boot$differences,file.path(out,"differences.csv"),row.names=FALSE)
} else unlink(file.path(out,c("intervals.csv","differences.csv")))
# Save predictions on all evaluated horizons for reproducibility; not for public release of private fits.
saveRDS(list(patient_id=valid$patient_id,grid=grid,predictions=pred,B=B),file.path(out,"holdout_predictions.rds"))
print(read.csv(file.path(out,"metrics.csv")),row.names=FALSE)
