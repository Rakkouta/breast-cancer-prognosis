source("R/load_data.R")
source("R/audit_data.R")
library(testthat)
schema <- read_schema()
# Entirely fictional fixture, not sampled from competition data.
fixture <- setNames(lapply(unique(schema$table), function(tab) {
  s <- schema[schema$table==tab,]
  d <- as.data.frame(setNames(lapply(s$type,function(t) if(t=="character") c("demo1","demo2") else c(NA_real_,NA_real_)),s$variable))
  d
}),unique(schema$table))
fixture$main$PROGRESS <- c(1,0)
fixture$main$PROGRESSDAY <- c(120,400)
fixture$main$STUDYTYPE <- c(2,2)
test_that("landmark time is measured from day 99", {
  expect_equal(make_outcomes(fixture$main)$time,c(21,301))
  bad <- fixture$main; bad$PROGRESSDAY[1] <- 99
  expect_error(make_outcomes(bad),"Invalid")
})
test_that("audit detects orphan IDs and post-landmark observations", {
  bad <- fixture; bad$VS$USUBJID[1] <- "orphan"; bad$VS$VSTESTDAY[1] <- 100
  a <- audit_cohort(bad)
  expect_equal(subset(a$checks,table=="VS" & rule=="ID not in main")$flagged,1L)
  expect_equal(subset(a$checks,table=="VS" & rule=="VSTESTDAY after landmark")$flagged,1L)
  expect_equal(a$tables$coverage[a$tables$table=="VS"],0.5)
})
test_that("structural missingness is not modified", {
  x <- fixture; x$main$SAECOUNT <- c(0,1)
  a <- audit_cohort(x)
  expect_equal(a$structural$positive_all_blank[a$structural$group=="SAE"],1L)
  expect_true(is.na(x$main$SAESOC_1[1]))
})
