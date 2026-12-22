source("R/preprocessing.R")
source("R/validation.R")
source("R/model_cox.R")
source("R/model_rsf.R")
source("R/model_deepsurv.R")
model_registry <- function() list(cox=list(name="Cox PH",fit=fit_cox,predict=predict_cox),
  rsf=list(name="RSF",fit=fit_rsf,predict=predict_rsf),
  deepsurv=list(name="DeepSurv",fit=fit_deepsurv,predict=predict_deepsurv))
fit_registered <- function(key,config=project_config) {
  reg <- model_registry()[[key]]; stopifnot(!is.null(reg))
  dev <- read_development(file.path(config$result_dir,"preparation")); spec <- read_predictors()
  out <- file.path(config$result_dir,"modelling"); dir.create(out,recursive=TRUE,showWarnings=FALSE)
  dir.create(config$model_dir,recursive=TRUE,showWarnings=FALSE)
  folds <- load_or_make_folds(dev,file.path(out,"folds.csv"))
  cv <- run_cv(dev,folds,spec,config$horizons_days,reg$fit,reg$predict,reg$name)
  m <- reg$fit(dev,spec)
  m$data_source <- config$source
  m$development_ids <- dev$patient_id
  m$training_signature <- training_signature(dev,spec)
  for(n in c("metrics","roc","warnings")) write.csv(cv[[n]],file.path(out,paste0(key,"_cv_",n,".csv")),row.names=FALSE)
  write.csv(cv$oof,file.path(out,paste0(key,"_oof.csv")),row.names=FALSE)
  write.csv(m$prep$log,file.path(out,paste0(key,"_preprocessing.csv")),row.names=FALSE)
  if(key=="cox") write.csv(cox_coefficients(m),file.path(out,"cox_coefficients.csv"),row.names=FALSE)
  if(key=="deepsurv") {
    diagnostics <- rbind(neural_fit_diagnostics(m,"development"),cv$optimization)
    write.csv(diagnostics,file.path(out,"deepsurv_optimization.csv"),row.names=FALSE)
    print(diagnostics,row.names=FALSE)
  }
  saveRDS(m,file.path(config$model_dir,paste0(key,".rds")))
  print(cv$metrics,row.names=FALSE)
  if(length(m$warnings)||any(nzchar(cv$warnings$warning))) warning("Review ",key," fitting warnings")
  invisible(m)
}
training_signature <- function(dev,spec) {
  path <- tempfile(); on.exit(unlink(path)); saveRDS(list(dev=dev[,c("patient_id","time","event",spec$variable)],spec=spec),path,version=2,compress=FALSE)
  unname(tools::md5sum(path))
}
load_locked_models <- function(dev,config=project_config) {
  spec <- read_predictors(); reg <- model_registry(); sig <- training_signature(dev,spec)
  lapply(setNames(names(reg),names(reg)),function(key) {
    m <- readRDS(file.path(config$model_dir,paste0(key,".rds")))
    if(!identical(m$data_source,config$source)) stop("Incorrect model source: ",key)
    if(!identical(m$training_signature,sig)) stop("Refit ",key," on current development data")
    m
  })
}
