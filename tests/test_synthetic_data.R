source("R/reference_data.R")
source("R/model_registry.R")
source("R/evaluation.R")
source("R/assess_synthetic_data.R")
library(testthat)
sc <- read_schema()
r <- simulate_reference_data(sc,n=260,seed=5)
rs <- reference_split(r)
test_that("Reference split happens before synthesis and preserves linked tables",{
  a <- rs$development$main$USUBJID; b <- rs$holdout$main$USUBJID
  expect_false(any(a %in% b)); expect_setequal(c(a,b),r$main$USUBJID)
  for(tab in names(r)) {
    expect_true(all(rs$development[[tab]]$USUBJID %in% a))
    expect_true(all(rs$holdout[[tab]]$USUBJID %in% b))
    expect_equal(nrow(rs$development[[tab]])+nrow(rs$holdout[[tab]]),nrow(r[[tab]]))
  }
  expect_identical(rs$split,reference_split(r)$split)
})
test_that("Conditional draws retain support and handle missing or constant columns",{
  skip_if_not_installed("rpart")
  x <- data.frame(a=rep(0:1,each=100),b=NA_real_)
  y <- c(rep(NA_real_,100),rep(c(2,5),50))
  m <- fit_conditional(x,y,categorical=TRUE); set.seed(6); z <- draw_conditional(m,x)
  expect_true(all(z[!is.na(z)] %in% c(2,5)))
  expect_true(mean(is.na(z[x$a==0]))>mean(is.na(z[x$a==1])))
  expect_true(all(is.na(draw_conditional(fit_conditional(x,rep(NA_real_,200)),x))))
  expect_true(all(draw_conditional(fit_conditional(x,rep(3,200)),x)==3))
})
test_that("Relational engine consumes the supplied reference and is deterministic",{
  skip_if_not_installed("synthpop"); skip_if_not_installed("rpart")
  d <- rs$development
  a <- generate_synthetic_data(d,n=120,seed=9)
  b <- generate_synthetic_data(d,n=120,seed=9)
  expect_identical(a,b)
  expect_identical(names(a),names(d))
  expect_equal(nrow(a$main),120L)
  expect_false(any(a$main$USUBJID %in% r$main$USUBJID))
  for(tab in names(a)) {
    expect_identical(names(a[[tab]]),sc$variable[sc$table==tab])
    expect_true(all(a[[tab]]$USUBJID %in% a$main$USUBJID))
  }
  audit <- audit_cohort(a); expect_false(any(audit$checks$severity=="error"&audit$checks$flagged>0))
  f <- reference_features(a); expect_equal(nrow(f),120L)
  expect_true(all(read_predictors()$variable %in% names(f)))
  # Change the reference itself, not any simulation coefficients. The engine
  # must learn these supported values, not recreate the original simulated profile.
  d$main$AGEGROUP <- 4; d$main$PROGRESSDAY <- 499
  d$ECOG$ECOG <- 2
  d$PriorRAD <- d$PriorRAD[FALSE,,drop=FALSE]
  c <- generate_synthetic_data(d,n=120,seed=9)
  expect_true(all(c$main$AGEGROUP==4)); expect_true(all(c$main$PROGRESSDAY==499))
  expect_true(all(c$ECOG$ECOG==2)); expect_equal(nrow(c$PriorRAD),0L)
  expect_true(nrow(reference_features(c))==120L)
  tmp <- tempfile(); dir.create(tmp)
  write_synthetic_cohort(a,tmp)
  z <- read_cohort(tmp,sc,require_synthetic=TRUE)
  expect_equal(nrow(z$main),120L)
  unlink(tmp,recursive=TRUE)
})
test_that("Fidelity and disclosure distances are well defined on small examples",{
  expect_equal(ks_distance(1:3,1:3),0)
  expect_equal(tv_distance(c(1,NA),c(1,NA)),0)
  expect_equal(tv_distance(c(1,1),c(2,2)),1)
  a <- data.frame(x=c(0,10),g=c(1,2)); b <- data.frame(x=c(0,5),g=c(1,2))
  s <- data.frame(variable=c("x","g"),type=c("numeric","categorical"))
  expect_equal(nearest_feature_distance(a,b,s),c(0,.25))
  expect_equal(exact_table_matches(list(main=a),list(main=a))$fraction,1)
})
test_that("Real-reference adapter refuses unapproved access",{
  old <- Sys.getenv("BCP_REFERENCE_AUTHORIZED",unset=NA_character_)
  Sys.unsetenv("BCP_REFERENCE_AUTHORIZED")
  tryCatch(expect_error(load_synthesis_reference(list(source="synthetic_private")),"Authorization"),finally={
    if(!is.na(old)) Sys.setenv(BCP_REFERENCE_AUTHORIZED=old)
  })
})
