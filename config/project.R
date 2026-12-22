source_name <- Sys.getenv("BCP_DATA_SOURCE", unset="novartis")
stopifnot(source_name %in% c("novartis","synthetic","synthetic_private"))
public_run <- source_name == "synthetic"
synthesis_run <- source_name != "novartis"
# Versioned paths keep the earlier simulation, splits and fitted models intact.
expected <- switch(source_name,novartis="data/raw",synthetic="data/synthetic/v2",
                   synthetic_private="data/private/synthetic_v2")
project_config <- list(source=source_name,
  data_dir=Sys.getenv("BCP_DATA_DIR",unset=expected),landmark_day=99L,
  horizons_days=c(183L,365L,730L),
  result_dir=switch(source_name,novartis="results/private",synthetic="results/public/synthesis_v2",synthetic_private="results/private/synthesis_v2"),
  model_dir=switch(source_name,novartis="models/private",synthetic="models/public/synthesis_v2",synthetic_private="models/private/synthesis_v2"))
project_config$output_dir <- file.path(project_config$result_dir,"audit")
if(synthesis_run && normalizePath(project_config$data_dir,mustWork=FALSE)!=normalizePath(expected,mustWork=FALSE))
  stop("Synthetic run requires its dedicated input directory; unset BCP_DATA_DIR")
if(source_name=="synthetic_private" && Sys.getenv("BCP_REFERENCE_AUTHORIZED")!="yes")
  stop("Confirm authorization for reference-data synthesis before using synthetic_private mode")
