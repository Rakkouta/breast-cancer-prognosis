source("R/load_data.R")
source("R/audit_data.R")
source("R/clean_data.R")
source("R/features.R")
source("R/synthetic_data.R")
# Only this adapter knows where the reference data originate.
load_synthesis_reference <- function(config=project_config,n=4000L,seed=3101L) {
  schema <- read_schema()
  if(config$source=="synthetic") {
    ref <- simulate_reference_data(schema,n,seed)
  } else if(config$source=="synthetic_private") {
    if(Sys.getenv("BCP_REFERENCE_AUTHORIZED")!="yes") stop("Authorization required")
    ref <- read_cohort(Sys.getenv("BCP_REFERENCE_DIR",unset="data/raw"),schema,require_synthetic=FALSE)
  } else stop("Choose a synthesis mode")
  a <- audit_cohort(ref,config$landmark_day)
  if(any(a$checks$severity=="error" & a$checks$flagged>0)) stop("Blocking reference audit findings")
  ref
}
reference_features <- function(ref,landmark=99L) make_features(clean_cohort(ref,landmark)$data,landmark)
object_hash <- function(x) {
  p <- tempfile(); on.exit(unlink(p)); saveRDS(x,p,version=2,compress=FALSE); unname(tools::md5sum(p))
}
