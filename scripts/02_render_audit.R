source("config/project.R")
dir.create(file.path(project_config$result_dir,"audit"), recursive=TRUE, showWarnings=FALSE)
rmarkdown::render("reports/01_data_understanding.Rmd", knit_root_dir=normalizePath("."),
  output_dir=normalizePath(file.path(project_config$result_dir,"audit")), envir=new.env(parent=globalenv()))
