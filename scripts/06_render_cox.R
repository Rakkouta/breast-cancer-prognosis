source("config/project.R")
stopifnot(file.exists(file.path(project_config$model_dir,"cox.rds")))
rmarkdown::render("reports/03_cox_model.Rmd",knit_root_dir=normalizePath("."),
  output_dir=normalizePath(file.path(project_config$result_dir,"modelling")),envir=new.env(parent=globalenv()))
