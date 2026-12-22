source("config/project.R")
source("R/model_registry.R")
source("R/interpretation.R")
dev <- read_development(file.path(project_config$result_dir,"preparation")); spec <- read_predictors()
models <- load_locked_models(dev); reg <- model_registry()
out <- file.path(project_config$result_dir,"interpretation"); dir.create(out,recursive=TRUE,showWarnings=FALSE)
imp <- do.call(rbind,lapply(names(models),function(k) cbind(model=k,
  permutation_importance(models[[k]],reg[[k]]$predict,dev,spec))))
pd <- do.call(rbind,lapply(names(models),function(k) do.call(rbind,lapply(c("metastatic_sites","VS_BMI_latest","QS1_SCORE1_latest"),function(v) {
  d <- partial_risk(models[[k]],reg[[k]]$predict,dev,v); if(is.null(d)) NULL else cbind(model=k,d)
}))))
write.csv(imp,file.path(out,"permutation.csv"),row.names=FALSE)
if(!is.null(pd)) write.csv(pd,file.path(out,"partial_dependence.csv"),row.names=FALSE) else
  write.csv(data.frame(model=character(),variable=character(),value=numeric(),risk=numeric()),file.path(out,"partial_dependence.csv"),row.names=FALSE)
write.csv(cox_coefficients(models$cox),file.path(out,"cox_coefficients.csv"),row.names=FALSE)
