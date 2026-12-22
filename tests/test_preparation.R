source("R/load_data.R")
source("R/clean_data.R")
source("R/features.R")
library(testthat)
# Small fictional fixture; no patient records from the competition.
schema <- read_schema()
fixture <- setNames(lapply(unique(schema$table),function(tab) {
  s <- schema[schema$table==tab,]
  as.data.frame(setNames(lapply(s$type,function(t) if(t=="character") paste0("demo",1:4) else rep(NA_real_,4)),s$variable))
}),unique(schema$table))
fixture$main$PROGRESS <- c(1,1,0,0)
fixture$main$PROGRESSDAY <- c(120,250,400,700)
fixture$main$STUDYTYPE <- rep(2,4)
fixture$main$SAECOUNT <- c(0,1,0,2)
fixture$ECOG <- data.frame(USUBJID=c("demo1","demo1","demo1","demo2"),ECOGDAY=c(0,20,20,30),ECOG=c(0,1,2,1))
fixture$VS <- fixture$VS[FALSE,]
fixture$PriorMED$PTMEDSTARTDAY[1] <- -20
fixture$PriorMED$PTMEDENDDAY[1] <- -30

test_that("structural zero is distinct from positive total with unknown classification",{
  z <- clean_cohort(fixture)
  expect_equal(z$data$main$SAESOC_1[1],0)
  expect_true(is.na(z$data$main$SAESOC_1[2]))
  expect_true(is.na(fixture$main$SAESOC_1[1]))
  expect_true(is.na(z$data$PriorMED$PTMEDENDDAY[1]))
  expect_equal(z$data$PriorMED$PTMEDSTARTDAY[1],-20)
})
test_that("same-day aggregation and absent records are handled without dropping patients",{
  z <- clean_cohort(fixture)$data
  expect_equal(z$ECOG$ECOG[z$ECOG$USUBJID=="demo1" & z$ECOG$ECOGDAY==20],2)
  f <- make_features(z)
  expect_identical(f$patient_id,fixture$main$USUBJID)
  expect_equal(f$ECOG_ECOG_change,c(2,NA,NA,NA))
  expect_equal(f$VS_visit_count,rep(0,4))
  expect_true(all(is.na(f$VS_WEIGHT_latest)))
  expect_false(any(c("PROGRESS","PROGRESSDAY") %in% names(f)))
  expect_equal(f$time,c(21,151,301,601))
  expect_identical(make_features(z,outcomes=FALSE),f[setdiff(names(f),c("time","event"))])
})
test_that("split is deterministic and includes both outcome strata",{
  f <- make_features(clean_cohort(fixture)$data)
  a <- make_split(f); b <- make_split(f)
  expect_identical(a,b)
  expect_true(all(table(a$partition,f$event)==1))
})
test_that("post-landmark data and inconsistent zero totals are rejected",{
  x <- fixture; x$ECOG$ECOGDAY[1] <- 100
  expect_error(clean_cohort(x),"Post-landmark")
  x <- fixture; x$main$SAESOC_1[1] <- 1
  expect_error(clean_cohort(x),"contradicts")
})
