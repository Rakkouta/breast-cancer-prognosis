source('shiny/R/prediction_engine.R')
for(f in c('preprocessing','validation','model_cox','model_rsf','model_deepsurv')) source(file.path('shiny/R',paste0(f,'.R')))
b <- load_bundle('shiny/assets/bundle.rds')
d <- as.data.frame(lapply(b$limits,function(l) l$example),stringsAsFactors=FALSE)
testthat::test_that('All exported models support individual and batch prediction',{
  for(k in names(b$models)) {
    p <- app_predict(b,k,d,curve_days)
    q <- app_predict(b,k,rbind(d,d),fixed_days)
    testthat::expect_equal(as.numeric(p$risk[,match(fixed_days,curve_days)]),as.numeric(q$risk[1,]),tolerance=1e-8)
    testthat::expect_equal(q$risk[1,],q$risk[2,],tolerance=1e-8)
  }
})
testthat::test_that('Invalid inputs are rejected',{
  testthat::expect_error(validate_inputs(d[,-1],b$spec,b$limits),'Missing columns')
  x <- d;x$AGEGROUP <- 'invalid';testthat::expect_error(validate_inputs(x,b$spec,b$limits),'AGEGROUP')
  x <- d;x$VS_BMI_latest <- 'Inf';testthat::expect_error(validate_inputs(x,b$spec,b$limits),'VS_BMI_latest')
  x <- d;x[] <- NA;testthat::expect_error(validate_inputs(x,b$spec,b$limits),'at least one')
  x <- d;x$VS_BMI_latest <- NA;testthat::expect_true(is.na(validate_inputs(x,b$spec,b$limits)$VS_BMI_latest))
})
