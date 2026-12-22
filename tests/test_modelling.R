source("R/preprocessing.R")
source("R/validation.R")
source("R/model_cox.R")
library(testthat)
# Independent fictional fixture; no competition records.
set.seed(51)
n <- 180L
x <- rnorm(n); g <- sample(c(1,2,3),n,TRUE)
t <- rexp(n,exp(.5*x)/400)+10; ctime <- rexp(n,1/850)+10
fixture <- data.frame(patient_id=sprintf("demo%03d",seq_len(n)),time=pmin(t,ctime),event=as.integer(t<=ctime),x=x,g=g,z=1,duplicate=x)
fixture$x[1:5] <- NA; fixture$duplicate <- fixture$x
spec <- data.frame(variable=c("x","g","z","duplicate"),type=c("numeric","categorical","numeric","numeric"))
test_that("preprocessing is fitted and applied without changing training statistics",{
  pp <- fit_preprocessor(fixture,spec)
  expect_false("z" %in% pp$columns)
  expect_true(length(pp$dropped_encoded)==1)
  med <- pp$rules$x$median
  new <- fixture[1:3,]; new$x <- c(NA,1e4,0); new$g <- c(99,NA,2)
  new$duplicate <- new$x
  a <- apply_preprocessor(new,pp)
  expect_equal(a$x[1],(med-pp$rules$x$mean)/pp$rules$x$sd)
  expect_equal(pp$rules$x$median,med)
  expect_true(all(is.finite(as.matrix(a))))
  expect_identical(names(a),pp$columns)
})
test_that("fold assignment is deterministic, patient level and stratified",{
  f <- make_folds(fixture); expect_identical(f,make_folds(fixture))
  expect_true(all(table(f$fold,fixture$event[match(f$patient_id,fixture$patient_id)])>0))
  expect_equal(nrow(f),nrow(fixture))
})
test_that("step function and Brier score handle censoring and event ties",{
  expect_equal(step_at(c(2,5),c(.8,.5),c(0,2,3,5),initial=1),c(1,.8,.8,.5))
  expect_equal(step_at(c(2,5),c(.8,.5),c(0,2,3,5),left=TRUE,initial=1),c(1,1,.8,.8))
  d <- data.frame(time=c(2,3,8,10),event=c(1,1,1,1))
  expect_equal(ipcw_brier(d,d,c(.9,.8,.1,.2),5),mean(c(.1,.2,.1,.2)^2))
  expect_equal(harrell_c(d,c(4,3,2,1)),1)
})
test_that("Cox absolute risks agree with survfit and do not require outcomes",{
  m <- fit_cox(fixture,spec)
  h <- c(0,100,200)
  new <- fixture[10:12,c("x","g","z","duplicate")]
  p <- predict_cox(m,new,h)
  expect_equal(dim(p$risk),c(3L,3L))
  expect_equal(unname(p$risk[,1]),rep(0,3))
  expect_true(all(p$risk[,3]>=p$risk[,2]))
  sx <- apply_preprocessor(new,m$prep)
  sf <- survival::survfit(m$model,newdata=sx)
  expected <- summary(sf,times=h[-1],extend=TRUE)$surv
  expect_equal(unname(p$survival[,-1]),unname(t(expected)),tolerance=1e-7)
})
test_that("cross-validation returns one prediction per patient and horizon",{
  f <- make_folds(fixture)
  cv <- run_cv(fixture,f,spec,c(100,200),fit_cox,predict_cox,"Cox PH")
  expect_equal(nrow(cv$oof),2*nrow(fixture))
  expect_false(anyDuplicated(cv$oof[c("patient_id","horizon")])>0)
  expect_equal(nrow(cv$metrics),25)
  expect_equal(sum(cv$metrics$metric=="Time-dependent AUC"),10)
  expect_true(nrow(cv$roc)>0)
  expect_true(all(cv$roc$fpr>=0 & cv$roc$fpr<=1 & cv$roc$tpr>=0 & cv$roc$tpr<=1))
  expect_true(all(is.finite(cv$metrics$value)))
})

test_that("IPCW ROC handles censoring, ties, direction and unavailable horizons",{
  d <- data.frame(time=c(2,3,8,10),event=rep(1L,4))
  expect_equal(ipcw_roc(d,d,c(.9,.8,.1,.2),5)$auc,1)
  expect_equal(ipcw_roc(d,d,c(.1,.2,.9,.8),5)$auc,0)
  expect_equal(ipcw_roc(d,d,rep(.5,4),5)$auc,.5)
  expect_equal(ipcw_roc(d,d,c(.9,.4,.4,.2),5)$auc,.875)
  tr <- data.frame(time=c(1,2,4,6),event=c(0L,1L,0L,1L))
  va <- data.frame(time=c(.5,2,6,7,3),event=c(1L,1L,1L,0L,0L))
  r <- ipcw_roc(tr,va,c(.9,.2,.4,.1,.99),5)
  expect_equal(r$auc,5/7)
  expect_equal(r$curve$fpr[c(1,nrow(r$curve))],c(0,1))
  expect_equal(r$curve$tpr[c(1,nrow(r$curve))],c(0,1))
  expect_true(all(diff(r$curve$fpr)>=0 & diff(r$curve$tpr)>=0))
  expect_true(is.na(ipcw_roc(tr,va,c(.9,.2,.4,.1,.99),5,min_g=.5)$auc))
  expect_true(is.na(ipcw_roc(d,d,rep(.5,4),1)$auc))
  expect_true(is.na(ipcw_roc(d,d,rep(.5,4),10)$auc))
})
