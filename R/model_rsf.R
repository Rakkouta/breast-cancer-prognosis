# Fixed first-run settings; no tuning on the holdout.
fit_rsf <- function(train,spec,ntree=500L,seed=2026L) {
  check_outcomes(train)
  prep <- fit_preprocessor(train,spec)
  x <- apply_preprocessor(train,prep)
  d <- data.frame(time=train$time,event=train$event,x,check.names=FALSE)
  warnings <- character()
  set.seed(seed)
  Surv <- survival::Surv
  fit <- withCallingHandlers(randomForestSRC::rfsrc(Surv(time,event)~.,data=d,
    ntree=ntree,mtry=max(1L,floor(sqrt(ncol(x)))),nodesize=15L,splitrule="logrank",
    nsplit=10L,ntime=0,forest=TRUE,importance=FALSE),warning=function(w) {
      warnings <<- c(warnings,conditionMessage(w)); invokeRestart("muffleWarning")
    })
  list(model=fit,prep=prep,max_time=max(train$time),warnings=warnings)
}
predict_rsf <- function(model,newdata,horizons) {
  stopifnot(length(horizons)>0,all(is.finite(horizons)),all(horizons>=0),all(horizons<=model$max_time))
  if(!requireNamespace("randomForestSRC",quietly=TRUE)) stop("Install randomForestSRC")
  x <- apply_preprocessor(newdata,model$prep)
  p <- stats::predict(model$model,newdata=x)
  s0 <- if(is.null(dim(p$survival))) matrix(p$survival,nrow=nrow(x)) else as.matrix(p$survival)
  stopifnot(nrow(s0)==nrow(x),ncol(s0)==length(p$time.interest))
  ix <- findInterval(horizons,p$time.interest)
  s <- cbind(1,s0)[,ix+1L,drop=FALSE]
  colnames(s) <- as.character(horizons)
  list(score=as.numeric(p$predicted),risk=1-s,survival=s)
}
