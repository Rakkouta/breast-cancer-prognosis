source("config/project.R")
render_to <- function(report,subdir) {
  out <- file.path(project_config$result_dir,subdir); dir.create(out,recursive=TRUE,showWarnings=FALSE)
  rmarkdown::render(file.path("reports",report),knit_root_dir=normalizePath("."),output_dir=normalizePath(out),envir=new.env(parent=globalenv()))
}
render_to("04_rsf_deepsurv.Rmd","modelling")
render_to("05_model_evaluation.Rmd","evaluation")
render_to("06_model_interpretation.Rmd","interpretation")
if(project_config$source %in% c("synthetic","synthetic_private")) render_to("07_synthetic_data.Rmd","synthetic")
