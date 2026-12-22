packages <- c("survival", "ggplot2", "knitr", "rmarkdown", "testthat", "randomForestSRC", "synthpop", "rpart")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) install.packages(missing, repos="https://cloud.r-project.org")
stopifnot(all(vapply(packages, requireNamespace, logical(1), quietly=TRUE)))
