# Breast cancer progression prediction

Standalone Shiny research demonstration. No training or evaluation occurs in the app.

From the project root, after successful simulated-reference analysis:

```r
source('scripts/setup_shiny.R')
source('scripts/14_prepare_shiny.R')
source('tests/test_shiny.R')
shiny::runApp('shiny')
```

The exporter accepts only the simulated-reference synthetic experiment, checks its input manifest, locked development signatures, fit warnings and saved holdout prediction consistency. It refuses to export models with warnings. No private model export option exists. The bundle may contain synthetic training records inside fitted model objects. Do not substitute real or real-derived models. Input bounds reflect observed synthetic development ranges. Missing values use saved preprocessing. Excel files use predictor codes and one row per patient; maximum 1,000 rows. No identifiers are needed. No uploaded files are intentionally persisted by the application.

After local testing and review of the entire deployment directory, configure your shinyapps.io account using rsconnect (keep credentials outside source control). From the project root:

```r
rsconnect::deployApp(appDir='shiny', appName='breast-cancer-progression', appFiles=c('app.R','R','www','assets'))
```

Deploy only the synthetic demonstration. Check package versions, hosting logs and online predictions after deployment. The app is not a medical device or validated clinical tool. Do not enter real patient information.
