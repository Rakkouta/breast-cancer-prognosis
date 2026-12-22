source("config/project.R")
source("R/reference_data.R")
if(!project_config$source %in% c("synthetic","synthetic_private")) stop("Select a synthesis mode")
n <- as.integer(Sys.getenv("BCP_SYNTHETIC_N",unset="1600"))
nref <- as.integer(Sys.getenv("BCP_REFERENCE_N",unset="4000"))
stopifnot(is.finite(n),n>=100L,n<=999999L,is.finite(nref),nref>=100L)
reference <- load_synthesis_reference(project_config,nref)
rs <- reference_split(reference)
# Hash the actual development input, not only IDs or sample size. No ref rows
# or fitted synthesis trees are serialized by the generator.
meta <- list(version="relational-v2",source=project_config$source,n=n,nref=nref,
  reference_seed=3101L,split_seed=2026L,synthesis_seed=3102L,
  reference_development_n=nrow(rs$development$main),reference_holdout_n=nrow(rs$holdout$main),
  reference_signature=object_hash(rs$development),
  method="Sequential synthpop CART for main and table counts; conditional CART draws for sparse counts and ordered child records")
out <- file.path(project_config$result_dir,"synthetic")
meta_path <- file.path(out,"generation.rds")
# A new synthesis configuration requires a fresh experiment directory.
if(file.exists(meta_path) && !identical(readRDS(meta_path)$configuration,meta))
  stop("Synthesis settings/reference changed. Archive this v2 run's data, results and models before rerunning.")
if(!file.exists(meta_path) && file.exists(file.path(project_config$result_dir,"preparation/split.csv")))
  stop("Existing v2 split without generation metadata. Archive v2 outputs first.")
syn <- generate_synthetic_data(rs$development,n=n,seed=meta$synthesis_seed,landmark=project_config$landmark_day)
tmp <- tempfile("synthesis-"); dir.create(tmp)
write_synthetic_cohort(syn,tmp)
rel <- sort(list.files(tmp,pattern="\\.csv$",recursive=TRUE)); stopifnot(length(rel)==9L)
hashes <- unname(tools::md5sum(file.path(tmp,rel)))
manifest <- data.frame(file=rel,md5=hashes)
if(file.exists(meta_path) && !identical(readRDS(meta_path)$manifest,manifest)) {
  unlink(tmp,recursive=TRUE); stop("Generated data changed. Archive this v2 run's data, results and models before rerunning.")
}
write_synthetic_cohort(syn,project_config$data_dir); unlink(tmp,recursive=TRUE)
# Verify persisted data can be loaded by the actual pipeline.
loaded <- read_cohort(project_config$data_dir,read_schema())
stopifnot(nrow(loaded$main)==n,identical(names(loaded),names(syn)))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
saveRDS(list(configuration=meta,manifest=manifest),meta_path)
cat("Synthetic training cohort:",n,"patients; reference development:",meta$reference_development_n,"\n")
rm(reference,rs,syn,loaded)
