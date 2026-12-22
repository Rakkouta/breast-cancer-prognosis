fit_cox <- function(train,spec) {
  check_outcomes(train)
  prep <- fit_preprocessor(train,spec)
  x <- apply_preprocessor(train,prep)
  d <- data.frame(time=train$time,event=train$event,x,check.names=FALSE)
  warnings <- character()
  model <- withCallingHandlers(survival::coxph(survival::Surv(time,event)~.,data=d,
    ties="efron",x=TRUE,y=TRUE,model=TRUE,singular.ok=FALSE),warning=function(w) {
      warnings <<- c(warnings,conditionMessage(w)); invokeRestart("muffleWarning")
    })
  if(any(!is.finite(coef(model)))) stop("Cox fit has nonfinite coefficients")
  bh <- survival::basehaz(model,centered=TRUE)
  list(model=model,prep=prep,baseline=bh,max_time=max(train$time),warnings=warnings)
}
predict_cox <- function(model,newdata,horizons) {
  stopifnot(length(horizons)>0,all(is.finite(horizons)),all(horizons>=0),all(horizons<=model$max_time))
  if(!requireNamespace("survival",quietly=TRUE)) stop("Install survival")
  x <- apply_preprocessor(newdata,model$prep)
  score <- as.numeric(stats::predict(model$model,newdata=x,type="lp",reference="sample"))
  stopifnot(all(is.finite(score)))
  h <- step_at(model$baseline$time,model$baseline$hazard,horizons)
  # Centered baseline hazard and sample-centered linear predictor use the same reference.
  cumhaz <- outer(score,h,function(lp,h0) {
    out <- exp(lp+log(h0)); out[h0==0] <- 0; out
  })
  s <- exp(-cumhaz)
  colnames(s) <- as.character(horizons)
  list(score=score,risk=1-s,survival=s)
}
cox_coefficients <- function(model) {
  z <- summary(model$model)$coefficients
  ci <- summary(model$model)$conf.int
  data.frame(term=rownames(z),coefficient=z[,"coef"],HR=ci[,"exp(coef)"],
    lower=ci[,"lower .95"],upper=ci[,"upper .95"],row.names=NULL)
}
