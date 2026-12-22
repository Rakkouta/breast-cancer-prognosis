# The holdout is not returned by the development loader.
read_development <- function(path = "results/private/preparation") {
  f <- readRDS(file.path(path,"features.rds"))
  split <- read.csv(file.path(path,"split.csv"),colClasses="character")
  stopifnot(!anyNA(f$patient_id),!anyDuplicated(f$patient_id),!anyNA(split$patient_id),
    !anyDuplicated(split$patient_id),setequal(f$patient_id,split$patient_id),
    all(split$partition %in% c("development","holdout")),
    all(c("development","holdout") %in% split$partition))
  dev <- f[match(sort(split$patient_id[split$partition=="development"]),f$patient_id),,drop=FALSE]
  check_outcomes(dev)
  dev
}
check_outcomes <- function(d) {
  stopifnot(nrow(d)>0,!anyNA(d$time),all(is.finite(d$time)),all(d$time>0),
    !anyNA(d$event),all(d$event %in% 0:1))
  invisible(TRUE)
}
make_folds <- function(dev,k=5L,seed=2026L) {
  check_outcomes(dev)
  stopifnot(!anyNA(dev$patient_id),!anyDuplicated(dev$patient_id),k>=2L)
  groups <- split(sort(dev$patient_id),dev$event[match(sort(dev$patient_id),dev$patient_id)])
  if(length(groups)!=2L || any(lengths(groups)<k)) stop("Too few patients per event stratum")
  set.seed(seed)
  f <- do.call(rbind,lapply(groups,function(ids) data.frame(patient_id=sample(ids),fold=rep(seq_len(k),length.out=length(ids)))))
  f[order(f$patient_id),,drop=FALSE]
}
load_or_make_folds <- function(dev,path,k=5L,seed=2026L) {
  if(file.exists(path)) {
    f <- read.csv(path,colClasses=c("character","integer"))
    stopifnot(!anyNA(f$patient_id),!anyDuplicated(f$patient_id),setequal(f$patient_id,dev$patient_id),
      !anyNA(f$fold),setequal(f$fold,seq_len(k)))
    e <- dev$event[match(f$patient_id,dev$patient_id)]
    stopifnot(all(table(f$fold,e)>0))
  } else {
    f <- make_folds(dev,k,seed)
    dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
    write.csv(f,path,row.names=FALSE)
  }
  f
}
harrell_c <- function(d,score) {
  check_outcomes(d); stopifnot(length(score)==nrow(d),all(is.finite(score)))
  fit <- survival::concordance(survival::Surv(time,event)~score,data=d,reverse=TRUE)
  unname(fit$concordance)
}
# Step function including time zero. left=TRUE evaluates immediately before t.
step_at <- function(times,values,t,left=FALSE,initial=0) {
  index <- findInterval(t,times,left.open=left)
  c(initial,values)[index+1L]
}
# IPCW Brier score using censoring KM from the analysis fold, not assessment.
# Return NA where follow-up or censoring support is inadequate.
ipcw_brier <- function(train,valid,risk,horizon,min_g=.05) {
  check_outcomes(train); check_outcomes(valid)
  stopifnot(length(risk)==nrow(valid),all(is.finite(risk)),all(risk>=0 & risk<=1),horizon>0)
  if(horizon>=max(train$time) || horizon>=max(valid$time)) return(NA_real_)
  g <- survival::survfit(survival::Surv(time,1-event)~1,data=train)
  gt <- step_at(g$time,g$surv,horizon,initial=1)
  if(!is.finite(gt) || gt<min_g) return(NA_real_)
  failure <- valid$event==1 & valid$time<=horizon
  alive <- valid$time>horizon
  ge <- step_at(g$time,g$surv,valid$time[failure],left=TRUE,initial=1)
  if(any(!is.finite(ge) | ge<min_g)) return(NA_real_)
  (sum((1-risk[failure])^2/ge)+sum(risk[alive]^2/gt))/nrow(valid)
}
# Cumulative/dynamic ROC at a fixed horizon, with marginal IPCW.
# Estimate G on the analysis fold, as for the Brier score.
# Group tied predictions before integrating the ROC curve.
ipcw_roc <- function(train,valid,risk,horizon,min_g=.05) {
  check_outcomes(train); check_outcomes(valid)
  stopifnot(length(risk)==nrow(valid),all(is.finite(risk)),
    all(risk>=0 & risk<=1),length(horizon)==1L,is.finite(horizon),horizon>0,
    length(min_g)==1L,is.finite(min_g),min_g>0,min_g<=1)
  empty <- data.frame(threshold=numeric(),fpr=numeric(),tpr=numeric())
  unavailable <- list(auc=NA_real_,curve=empty)
  if(horizon>=max(train$time) || horizon>=max(valid$time)) return(unavailable)
  cases <- valid$event==1 & valid$time<=horizon
  controls <- valid$time>horizon
  if(!any(cases) || !any(controls)) return(unavailable)
  g <- survival::survfit(survival::Surv(time,1-event)~1,data=train)
  gt <- step_at(g$time,g$surv,horizon,initial=1)
  ge <- step_at(g$time,g$surv,valid$time[cases],left=TRUE,initial=1)
  if(!is.finite(gt) || gt<min_g || any(!is.finite(ge) | ge<min_g)) return(unavailable)
  d <- data.frame(risk=c(risk[cases],risk[controls]),
    case_weight=c(1/ge,rep(0,sum(controls))),
    control_weight=c(rep(0,sum(cases)),rep(1/gt,sum(controls))))
  d <- d[order(d$risk,decreasing=TRUE),,drop=FALSE]
  last <- c(which(diff(d$risk)!=0),nrow(d))
  tpr <- c(0,cumsum(d$case_weight)[last]/sum(d$case_weight))
  fpr <- c(0,cumsum(d$control_weight)[last]/sum(d$control_weight))
  # Remove only floating-point drift at the final endpoint.
  tpr[length(tpr)] <- fpr[length(fpr)] <- 1
  auc <- sum(diff(fpr)*(head(tpr,-1)+tail(tpr,-1))/2)
  list(auc=auc,curve=data.frame(threshold=c(Inf,d$risk[last]),fpr=fpr,tpr=tpr))
}
# Model contract: fit(train, spec); predict(model, newdata, horizons) ->
# list(score = numeric, risk = n x length(horizons) matrix, survival = same shape).
run_cv <- function(dev,folds,spec,horizons,fit,predict,model_name) {
  fold_id <- folds$fold[match(dev$patient_id,folds$patient_id)]
  stopifnot(!anyNA(fold_id),!anyDuplicated(folds$patient_id))
  metrics <- list(); predictions <- list(); messages <- list(); curves <- list(); optimization <- list()
  for(k in sort(unique(fold_id))) {
    tr <- dev[fold_id!=k,,drop=FALSE]; va <- dev[fold_id==k,,drop=FALSE]
    m <- fit(tr,spec)
    if (!is.null(m$optimization)) optimization[[length(optimization)+1L]] <- neural_fit_diagnostics(m,paste("fold",k))
    p <- predict(m,va,horizons)
    stopifnot(identical(dim(p$risk),c(nrow(va),length(horizons))),all(is.finite(p$risk)),
              all(p$risk>=0 & p$risk<=1),all(abs(p$risk+p$survival-1)<1e-8))
    b <- vapply(seq_along(horizons),function(j) ipcw_brier(tr,va,p$risk[,j],horizons[j]),numeric(1))
    roc <- lapply(seq_along(horizons),function(j) ipcw_roc(tr,va,p$risk[,j],horizons[j]))
    a <- vapply(roc,function(x) x$auc,numeric(1))
    for(j in seq_along(horizons)) {
      z <- roc[[j]]$curve
      if(nrow(z)) curves[[length(curves)+1L]] <- data.frame(model=model_name,fold=k,
        horizon=horizons[j],z)
    }
    metrics[[length(metrics)+1L]] <- rbind(data.frame(model=model_name,fold=k,n=nrow(va),events=sum(va$event),
      metric="Harrell C",horizon=NA_real_,value=harrell_c(va,p$score)),
      data.frame(model=model_name,fold=k,n=nrow(va),events=sum(va$event),metric="IPCW Brier",horizon=horizons,value=b),
      data.frame(model=model_name,fold=k,n=nrow(va),events=sum(va$event),metric="Time-dependent AUC",horizon=horizons,value=a))
    predictions[[length(predictions)+1L]] <- do.call(rbind,lapply(seq_along(horizons),function(j)
      data.frame(patient_id=va$patient_id,model=model_name,fold=k,time=va$time,event=va$event,
      horizon=horizons[j],score=p$score,risk=p$risk[,j],survival=p$survival[,j])))
    messages[[length(messages)+1L]] <- data.frame(fold=k,warning=paste(m$warnings,collapse=" | "))
  }
  roc_curves <- if(length(curves)) do.call(rbind,curves) else data.frame(
    model=character(),fold=integer(),horizon=numeric(),threshold=numeric(),fpr=numeric(),tpr=numeric())
  list(metrics=do.call(rbind,metrics),oof=do.call(rbind,predictions),
    warnings=do.call(rbind,messages),roc=roc_curves,
    optimization=if(length(optimization)) do.call(rbind,optimization) else NULL)
}
