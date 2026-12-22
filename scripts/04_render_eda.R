source("config/project.R")
stopifnot(file.exists(file.path(project_config$result_dir,"preparation/features.rds")))
rmarkdown::render("reports/02_data_preparation.Rmd",knit_root_dir=normalizePath("."),
  output_dir=normalizePath(file.path(project_config$result_dir,"preparation")),envir=new.env(parent=globalenv()))
