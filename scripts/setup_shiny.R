pkgs <- c('shiny','ggplot2','survival','randomForestSRC','readxl','writexl','testthat','rsconnect')
missing <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) install.packages(missing,repos='https://cloud.r-project.org')
stopifnot(all(vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)))
