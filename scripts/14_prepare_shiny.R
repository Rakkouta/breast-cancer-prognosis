# Export only models from the independently simulated reference experiment.
(function() {
  source('R/model_registry.R',local=TRUE)
  source('R/evaluation.R',local=TRUE)
  config <- list(source='synthetic',result_dir='results/public/synthesis_v2',model_dir='models/public/synthesis_v2')
  root <- config$result_dir
  g <- readRDS(file.path(root,'synthetic/generation.rds'))
  stopifnot(identical(g$configuration$source,'synthetic'),
    identical(unname(tools::md5sum(file.path('data/synthetic/v2',g$manifest$file))),g$manifest$md5))
  dev <- read_development(file.path(root,'preparation'))
  models <- load_locked_models(dev,config)
  spec <- read_predictors()
  # Verify the currently saved models against saved holdout predictions.
  valid <- read_holdout(file.path(root,'preparation'))
  saved <- readRDS(file.path(root,'evaluation/holdout_predictions.rds'))
  stopifnot(identical(saved$patient_id,valid$patient_id))
  reg <- model_registry()
  for(k in names(models)) {
    m <- models[[k]]
    w <- read.csv(file.path(root,'modelling',paste0(k,'_cv_warnings.csv')))$warning
    if(length(m$warnings)||any(!is.na(w)&nzchar(w))) stop('Resolve fitting warnings before export: ',k)
    stopifnot(m$max_time>=730, isTRUE(all.equal(reg[[k]]$predict(m,valid,saved$grid)$risk,saved$predictions[[k]]$risk,tolerance=1e-8)))
  }
  integer_vars <- c('metastatic_sites','days_since_initial_staging','ECOG_ECOG_latest','ECOG_ECOG_change','PriorMED_record_count','PriorMED_PTMEDREAS_1','SAECOUNT','CTCCOUNT','MHCOUNT')
  limits <- setNames(lapply(seq_len(nrow(spec)),function(i) {
    v <- spec$variable[i]; x <- dev[[v]]; x <- x[!is.na(x)]
    if(!length(x)) stop('No observed values for ',v)
    if(spec$type[i]=='categorical') list(type='categorical',levels=sort(unique(as.character(x))),example=names(sort(table(x),decreasing=TRUE))[1])
    else list(type='numeric',min=min(x),max=max(x),integer=v %in% integer_vars,example=if(v %in% integer_vars) round(median(x)) else median(x))
  }),spec$variable)
  # These are independently simulated synthetic models, not anonymized real models.
  # Remove explicit IDs and training signature; fitted package objects can still contain synthetic training data.
  models <- lapply(models,function(m) {m$development_ids <- NULL; m$training_signature <- NULL; m})
  dir.create('shiny/assets',recursive=TRUE,showWarnings=FALSE)
  files <- c('preprocessing.R','validation.R','model_cox.R','model_rsf.R','model_deepsurv.R')
  stopifnot(all(file.copy(file.path('R',files),file.path('shiny/R',files),overwrite=TRUE)))
  saveRDS(list(source='synthetic',version='0.7',models=models,spec=spec,limits=limits,
    packages=vapply(c('survival','randomForestSRC'),function(p) as.character(packageVersion(p)),character(1))), 'shiny/assets/bundle.rds')
  message('Prediction bundle ready. Run shiny::runApp("shiny").')
})()
