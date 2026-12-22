source("config/project.R")
out <- file.path(project_config$result_dir,"modelling")
rmarkdown::render("reports/04_rsf_deepsurv.Rmd",knit_root_dir=normalizePath("."),
  output_dir=normalizePath(out),envir=new.env(parent=globalenv()))
