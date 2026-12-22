# Assessment uses a common marginal censoring distribution estimated in development.
# All models share the same patients and time grid. CIs condition on fitted models
# and the development censoring curve; they do not include model fitting uncertainty.
read_holdout <- function(path) {
  f <- readRDS(file.path(path,"features.rds")); s <- read.csv(file.path(path,"split.csv"),colClasses="character")
  stopifnot(!anyDuplicated(f$patient_id),!anyDuplicated(s$patient_id),setequal(f$patient_id,s$patient_id),all(s$partition %in% c("development","holdout")))
  d <- f[match(sort(s$patient_id[s$partition=="holdout"]),f$patient_id),,drop=FALSE]
  check_outcomes(d); d
}
ipcw_status <- function(train,valid,horizon,min_g=.05) {
  if(horizon>=max(train$time)||horizon>=max(valid$time)) return(NULL)
  g <- survival::survfit(survival::Surv(time,1-event)~1,data=train)
  case <- valid$event==1 & valid$time<=horizon; control <- valid$time>horizon
  gt <- step_at(g$time,g$surv,horizon,initial=1)
  ge <- step_at(g$time,g$surv,valid$time[case],left=TRUE,initial=1)
  if(!is.finite(gt)||gt<min_g||any(!is.finite(ge)|ge<min_g)) return(NULL)
  w <- numeric(nrow(valid)); w[case] <- 1/ge; w[control] <- 1/gt
  list(y=as.integer(case),w=w,case=case,control=control)
}
calibration_parameters <- function(z,risk) {
  ans <- c("Calibration intercept"=NA_real_,"Calibration slope"=NA_real_)
  if(is.null(z)||!any(z$case)||!any(z$control)) return(ans)
  lp <- qlogis(pmin(pmax(risk,1e-6),1-1e-6)); keep <- z$w>0
  d <- data.frame(y=z$y[keep],lp=lp[keep],w=z$w[keep])
  safe <- function(formula) {
    # Quasibinomial avoids non-integer weight warnings; use point estimates only.
    a <- tryCatch(suppressWarnings(glm(formula,data=d,weights=w,family=quasibinomial())),error=function(e) NULL)
    if(is.null(a)||!isTRUE(a$converged)||isTRUE(a$boundary)||any(!is.finite(coef(a)))||any(abs(coef(a))>50)) return(NULL)
    coef(a)
  }
  a <- safe(y~offset(lp)); b <- if(sd(d$lp)>1e-8) safe(y~lp) else NULL
  if(!is.null(a)) ans[1] <- a[1]
  if(!is.null(b)) ans[2] <- b[2]
  ans
}
calibration_groups <- function(valid,risk,horizon,groups=5L) {
  # Quantile cutpoints preserve tied risks; skip groups without follow-up support.
  cuts <- unique(as.numeric(quantile(risk,seq(0,1,length.out=groups+1L),names=FALSE)))
  group <- if(length(cuts)<2L) rep(1L,length(risk)) else as.integer(cut(risk,cuts,include.lowest=TRUE))
  do.call(rbind,lapply(sort(unique(group)),function(j) {
    i <- which(group==j); d <- valid[i,,drop=FALSE]
    km <- survival::survfit(survival::Surv(time,event)~1,data=d)
    supported <- max(d$time)>=horizon || tail(km$surv,1)==0
    data.frame(group=j,n=length(i),predicted=mean(risk[i]),
      observed=if(supported) 1-step_at(km$time,km$surv,horizon,initial=1) else NA_real_,
      lower=if(supported) 1-step_at(km$time,km$upper,horizon,initial=1) else NA_real_,
      upper=if(supported) 1-step_at(km$time,km$lower,horizon,initial=1) else NA_real_)
  }))
}
net_benefit <- function(z,risk,thresholds) {
  if(is.null(z)) return(data.frame(threshold=thresholds,model_nb=NA_real_,all=NA_real_,none=0))
  f <- function(t,treated) mean(z$w*treated*(z$y-(1-z$y)*t/(1-t)))
  data.frame(threshold=thresholds,model_nb=vapply(thresholds,function(t) f(t,risk>=t),numeric(1)),
    all=vapply(thresholds,function(t) f(t,rep(TRUE,length(risk))),numeric(1)),none=0)
}
# Fixed grid approximation to the integral over [0, max(horizons)]. No extrapolation
# or partial interval averaging when support is inadequate.
score_predictions <- function(train,valid,p,horizons,grid,details=TRUE,thresholds=seq(.05,.60,.025)) {
  stopifnot(nrow(p$risk)==nrow(valid),ncol(p$risk)==length(grid),all(is.finite(p$risk)),
    all(p$risk>=0&p$risk<=1),all(horizons %in% grid))
  row <- function(metric,horizon,value) data.frame(metric=metric,horizon=horizon,value=unname(value))
  metrics <- list(row("Harrell C",NA_real_,harrell_c(valid,p$score)))
  brier <- vapply(seq_along(grid),function(j) if(grid[j]==0) mean(p$risk[,j]^2) else
    ipcw_brier(train,valid,p$risk[,j],grid[j]),numeric(1))
  ibs <- if(all(is.finite(brier))) sum(diff(grid)*(head(brier,-1)+tail(brier,-1))/2)/max(grid) else NA_real_
  metrics[[2]] <- row("Integrated Brier",max(grid),ibs)
  roc <- list(); cal <- list(); dca <- list()
  for(t in horizons) {
    j <- match(t,grid); r <- p$risk[,j]; z <- ipcw_status(train,valid,t)
    a <- ipcw_roc(train,valid,r,t); cpar <- calibration_parameters(z,r)
    metrics[[length(metrics)+1L]] <- rbind(row("Time-dependent AUC",t,a$auc),row("IPCW Brier",t,brier[j]),
      row(names(cpar)[1],t,cpar[1]),row(names(cpar)[2],t,cpar[2]))
    if(details) {
      if(nrow(a$curve)) roc[[length(roc)+1L]] <- data.frame(horizon=t,a$curve)
      cal[[length(cal)+1L]] <- data.frame(horizon=t,calibration_groups(valid,r,t))
      dca[[length(dca)+1L]] <- data.frame(horizon=t,net_benefit(z,r,thresholds))
    }
  }
  list(metrics=do.call(rbind,metrics),roc=if(length(roc)) do.call(rbind,roc) else
    data.frame(horizon=numeric(),threshold=numeric(),fpr=numeric(),tpr=numeric()),
    calibration=do.call(rbind,cal),dca=do.call(rbind,dca),brier=data.frame(horizon=grid,value=brier))
}
subset_prediction <- function(p,i) list(score=p$score[i],risk=p$risk[i,,drop=FALSE],survival=p$survival[i,,drop=FALSE])
metric_key <- function(d) paste(d$metric,ifelse(is.na(d$horizon),"overall",d$horizon),sep="/")
# Paired patient bootstrap; reuse the fitted predictions and development IPCW model.
bootstrap_comparison <- function(train,valid,pred,horizons,grid,point,B=200L,seed=2027L) {
  if(B<1L) return(list(intervals=NULL,differences=NULL))
  set.seed(seed); keys <- names(pred); m <- nrow(point[[1]]); n <- nrow(valid)
  a <- array(NA_real_,c(B,m,length(keys)),dimnames=list(NULL,metric_key(point[[1]]),keys))
  for(b in seq_len(B)) {
    i <- sample.int(n,n,replace=TRUE); va <- valid[i,,drop=FALSE]
    for(k in keys) a[b,,k] <- tryCatch(score_predictions(train,va,subset_prediction(pred[[k]],i),horizons,grid,FALSE)$metrics$value,
      error=function(e) rep(NA_real_,m))
  }
  ci <- function(x) {
    n <- sum(is.finite(x)); q <- if(n>=max(2,ceiling(.8*B))) quantile(x,c(.025,.975),na.rm=TRUE,names=FALSE) else c(NA_real_,NA_real_)
    c(lower=q[1],upper=q[2],valid_replicates=n)
  }
  summarize <- function(x) as.data.frame(t(apply(x,2,ci)))
  intervals <- do.call(rbind,lapply(keys,function(k) cbind(model=k,point[[k]],summarize(matrix(a[,,k],B,m)))))
  differences <- do.call(rbind,lapply(setdiff(keys,"cox"),function(k) {
    d <- point[[k]]; d$value <- d$value-point$cox$value
    cbind(model=k,reference="cox",d,summarize(matrix(a[,,k]-a[,,"cox"],B,m)))
  }))
  list(intervals=intervals,differences=differences)
}
