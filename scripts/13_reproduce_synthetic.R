# Run in a clean R session. Restore environment on exit. Default uses simulated reference only.
 (function() {
  vars <- c("BCP_DATA_SOURCE","BCP_DATA_DIR","BCP_ACCEPT_FIT_WARNINGS")
  old <- Sys.getenv(vars,unset=NA_character_)
  on.exit({
    for(i in seq_along(vars)) if(is.na(old[i])) Sys.unsetenv(vars[i]) else do.call(Sys.setenv,setNames(list(old[i]),vars[i]))
    source("config/project.R")
  },add=TRUE)
  mode <- Sys.getenv("BCP_REFERENCE_MODE",unset="simulated")
  stopifnot(mode %in% c("simulated","novartis"))
  if(mode=="novartis" && Sys.getenv("BCP_REFERENCE_AUTHORIZED")!="yes") stop("Authorization required for Novartis synthesis")
  Sys.setenv(BCP_DATA_SOURCE=if(mode=="simulated") "synthetic" else "synthetic_private")
  Sys.unsetenv(c("BCP_DATA_DIR","BCP_ACCEPT_FIT_WARNINGS"))
  if(Sys.getenv("BCP_ACCEPT_SYNTHETIC_WARNINGS")=="yes") Sys.setenv(BCP_ACCEPT_FIT_WARNINGS="yes")
  # Avoid invalidating an existing split silently: use the same seed and size.
  source("scripts/11_generate_synthetic.R")
  for(f in c("01_data_audit","02_render_audit","03_prepare_features","04_render_eda","05_fit_cox","06_render_cox","07_fit_rsf","08_fit_deepsurv","08b_render_development","10_interpret_models","09_compare_models","12_render_reports")) {
    message("Running ",f); source(file.path("scripts",paste0(f,".R")))
  }
  # Regenerate inputs separately and compare CSV hashes under the same seed.
  source("R/reference_data.R")
  tmp <- tempfile("synthetic-check-"); dir.create(tmp); on.exit(unlink(tmp,recursive=TRUE),add=TRUE)
  g <- readRDS(file.path(project_config$result_dir,"synthetic/generation.rds"))$configuration
  ref <- load_synthesis_reference(project_config,g$nref,g$reference_seed)
  rs <- reference_split(ref,g$split_seed)
  stopifnot(identical(object_hash(rs$development),g$reference_signature))
  regenerated <- generate_synthetic_data(rs$development,n=g$n,seed=g$synthesis_seed,landmark=project_config$landmark_day)
  write_synthetic_cohort(regenerated,tmp)
  rel <- list.files(tmp,pattern="\\.csv$",recursive=TRUE)
  first <- unname(tools::md5sum(file.path(project_config$data_dir,rel)))
  second <- unname(tools::md5sum(file.path(tmp,rel)))
  gc <- data.frame(file=rel,original_md5=first,regenerated_md5=second,pass=!is.na(first)&!is.na(second)&first==second)
  write.csv(gc,file.path(project_config$result_dir,"generation_checks.csv"),row.names=FALSE)
  stopifnot(length(rel)==9L,all(gc$pass))
  # Record package versions and hashes of the generated inputs and configuration.
  paths <- c(list.files(project_config$data_dir,pattern="\\.csv$",recursive=TRUE,full.names=TRUE),
    list.files("R",pattern="\\.R$",full.names=TRUE),list.files("config",full.names=TRUE))
  hashes <- tools::md5sum(paths)
  write.csv(data.frame(file=names(hashes),md5=unname(hashes)),file.path(project_config$result_dir,"input_code_manifest.csv"),row.names=FALSE)
  # Check persisted model objects can be reloaded and reproduce saved predictions.
  source("R/model_registry.R"); source("R/evaluation.R")
  pdir <- file.path(project_config$result_dir,"preparation")
  dev <- read_development(pdir); va <- read_holdout(pdir); m <- load_locked_models(dev,project_config)
  saved <- readRDS(file.path(project_config$result_dir,"evaluation","holdout_predictions.rds"))
  stopifnot(identical(saved$patient_id,va$patient_id))
  reg <- model_registry()
  checks <- do.call(rbind,lapply(names(m),function(k) {
    p <- reg[[k]]$predict(m[[k]],va,saved$grid)
    data.frame(model=k,maximum_absolute_difference=max(abs(p$risk-saved$predictions[[k]]$risk)),
      pass=isTRUE(all.equal(p$risk,saved$predictions[[k]]$risk,tolerance=1e-8)))
  }))
  write.csv(checks,file.path(project_config$result_dir,"reproducibility.csv"),row.names=FALSE)
  capture.output(sessionInfo(),file=file.path(project_config$result_dir,"session_info.txt"))
  stopifnot(all(checks$pass)); print(checks)
  rm(ref,rs,regenerated)
  source("scripts/13b_assess_synthetic.R",local=new.env(parent=globalenv()))
})()
