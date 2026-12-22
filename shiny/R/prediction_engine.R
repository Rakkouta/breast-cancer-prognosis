model_labels <- c(cox='Cox PH', rsf='Random Survival Forest', deepsurv='DeepSurv')
fixed_days <- c(183,365,730)
curve_days <- sort(unique(c(0,seq(7,730,by=7),fixed_days)))
load_bundle <- function(path='assets/bundle.rds') {
  if (!file.exists(path)) stop('No prediction bundle. Run scripts/14_prepare_shiny.R from the project root.')
  b <- readRDS(path)
  stopifnot(identical(b$source,'synthetic'),identical(names(b$models),names(model_labels)),
    all(vapply(b$models,function(m) identical(m$data_source,'synthetic'),logical(1))))
  b
}
validate_inputs <- function(d, spec, limits) {
  if (!nrow(d)) stop('No patient rows supplied.')
  if (anyDuplicated(names(d))) stop('Duplicate column names.')
  missing <- setdiff(spec$variable,names(d))
  if(length(missing)) stop('Missing columns: ',paste(missing,collapse=', '))
  extra <- setdiff(names(d),spec$variable)
  if(length(extra)) stop('Unexpected columns: ',paste(extra,collapse=', '))
  d <- d[,spec$variable,drop=FALSE]
  for(v in spec$variable) {
    z <- trimws(as.character(d[[v]])); z[is.na(z)|z==''] <- NA_character_
    l <- limits[[v]]
    if(l$type=='categorical') {
      bad <- !is.na(z)&!z %in% l$levels
    } else {
      x <- suppressWarnings(as.numeric(z)); bad <- !is.na(z)&(!is.finite(x)|x<l$min|x>l$max)
      if(l$integer) bad <- bad | (!is.na(x)&abs(x-round(x))>1e-8)
    }
    if(any(bad)) stop(v,': invalid or outside supported range at row(s) ',paste(head(which(bad),10),collapse=', '))
    d[[v]] <- if(l$type=='numeric') x else z
  }
  if(any(rowSums(!is.na(d))==0)) stop('Each patient must have at least one supplied predictor.')
  bad <- with(d,!is.na(PriorMED_PTMEDREAS_1)&!is.na(PriorMED_record_count)&PriorMED_PTMEDREAS_1>PriorMED_record_count)
  if(any(bad)) stop('Progression-related discontinuations cannot exceed prior treatment records.')
  d
}
app_predict <- function(bundle,key,d,days=fixed_days) {
  if(!key %in% names(model_labels)) stop('Unknown model.')
  d <- validate_inputs(d,bundle$spec,bundle$limits)
  fn <- switch(key,cox=predict_cox,rsf=predict_rsf,deepsurv=predict_deepsurv)
  p <- fn(bundle$models[[key]],d,days)
  stopifnot(identical(dim(p$risk),c(nrow(d),length(days))),all(is.finite(p$risk)),
    all(p$risk>=-1e-10 & p$risk<=1+1e-10),all(abs(p$risk+p$survival-1)<1e-8),
    all(apply(p$risk,1,function(x) all(diff(x)>=-1e-8))))
  p
}
