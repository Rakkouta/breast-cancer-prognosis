source("R/model_registry.R")
source("R/evaluation.R")
source("R/interpretation.R")
source("R/load_data.R")
source("R/audit_data.R")
source("R/clean_data.R")
source("R/features.R")
source("R/synthetic_data.R")
library(testthat)
set.seed(76); n <- 180L
x <- rnorm(n); g <- sample(1:3,n,TRUE); t <- rexp(n,exp(.5*x)/400)+10; ctime <- rexp(n,1/1000)+10
fixture <- data.frame(patient_id=sprintf("fake%03d",seq_len(n)),time=pmin(t,ctime),event=as.integer(t<=ctime),x=x,g=g)
fixture$x[1:5] <- NA
spec <- data.frame(variable=c("x","g"),type=c("numeric","categorical"))
test_that("Breslow loss and analytic score gradient match the explicit risk sets",{
  time <- c(5,2,2,4,7); event <- c(1,1,1,0,0); z <- c(.1,.7,-.5,.4,.2)
  idx <- cox_risk_index(time,event)
  brute <- function(z) mean(vapply(which(event==1),function(i) log(sum(exp(z[time>=time[i]])))-z[i],numeric(1)))
  a <- cox_loss_gradient(z,idx)
  expect_equal(a$loss,brute(z),tolerance=1e-10)
  num <- vapply(seq_along(z),function(i) {d<-z*0;d[i]<-1e-5;(brute(z+d)-brute(z-d))/2e-5},numeric(1))
  expect_equal(a$gradient,num,tolerance=1e-7)
})
test_that("Network backpropagation matches finite differences",{
  set.seed(12); x <- matrix(rnorm(18),6,3); layout <- net_layout(3,c(4,2)); idx <- cox_risk_index(c(1,3,3,5,6,9),c(1,1,0,0,1,0))
  w <- net_pack(lapply(layout,function(d) list(w=matrix(rnorm(prod(d),sd=.15),d[1],d[2]),b=rep(0,d[2]))))
  f <- function(w) net_objective(w,x,layout,idx,.01)$value
  num <- vapply(seq_along(w),function(i) {d<-w*0;d[i]<-1e-5;(f(w+d)-f(w-d))/2e-5},numeric(1))
  expect_equal(net_objective(w,x,layout,idx,.01)$gradient,num,tolerance=1e-6)
})
check_prediction <- function(p,n,h) {
  expect_equal(dim(p$risk),c(n,length(h))); expect_true(all(is.finite(p$score)))
  expect_true(all(p$risk>=0&p$risk<=1)); expect_equal(unname(p$risk[,1]),rep(0,n))
  expect_true(all(apply(p$risk,1,function(z) all(diff(z)>=-1e-8))))
  expect_true(all(abs(p$risk+p$survival-1)<1e-8))
}
test_that("Neural Cox trains and predicts without outcome fields",{
  m <- fit_deepsurv(fixture,spec,hidden=c(6,3),maxit=50)
  expect_true(m$optimization$final<=m$optimization$initial+1e-8)
  new <- fixture[1:4,c("x","g")]; h <- c(0,100,200)
  p <- predict_deepsurv(m,new,h); check_prediction(p,4L,h)
  # Check the estimated centered baseline against direct Breslow risk sets.
  z <- predict_deepsurv(m,fixture,0)$score
  bh <- m$baseline
  expected <- cumsum(vapply(bh$time,function(t) sum(fixture$time==t&fixture$event==1)/sum(exp(z[fixture$time>=t])),numeric(1)))
  expect_equal(bh$hazard,expected,tolerance=1e-8)
  check_prediction(predict_deepsurv(m,new[1,,drop=FALSE],h),1L,h)
})
test_that("Forest predicts a valid survival matrix for single and batch inputs",{
  skip_if_not_installed("randomForestSRC")
  m <- fit_rsf(fixture,spec,ntree=30); h <- c(0,100,200)
  check_prediction(predict_rsf(m,fixture[1:4,c("x","g")],h),4L,h)
  check_prediction(predict_rsf(m,fixture[1,c("x","g"),drop=FALSE],h),1L,h)
})
test_that("IPCW DCA reduces to ordinary DCA without censoring",{
  d <- data.frame(time=c(2,3,8,10),event=rep(1L,4)); z <- ipcw_status(d,d,5)
  b <- net_benefit(z,c(.9,.8,.2,.1),c(.5))
  expect_equal(b$model_nb,.5); expect_equal(b$all,0); expect_equal(b$none,0)
  expect_equal(calibration_groups(d,rep(.5,4),5)$observed,.5)
  expect_true(is.na(calibration_parameters(z,rep(.5,4))[2]))
})
test_that("Independent reference satisfies the modelling contract",{
  sc <- read_schema(); s <- simulate_reference_data(sc,n=150)
  expect_identical(names(s),unique(sc$table))
  for(tab in names(s)) expect_identical(names(s[[tab]]),sc$variable[sc$table==tab])
  a <- audit_cohort(s); expect_false(any(a$checks$severity=="error"&a$checks$flagged>0))
  f <- make_features(clean_cohort(s)$data); expect_equal(nrow(f),150L)
  expect_true(all(read_predictors()$variable %in% names(f)))
  expect_true(all(f$time>0)); expect_false(anyDuplicated(f$patient_id)>0)
})
