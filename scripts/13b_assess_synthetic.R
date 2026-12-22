source("config/project.R")
source("R/reference_data.R")
source("R/model_registry.R")
source("R/evaluation.R")
source("R/assess_synthetic_data.R")
if(!project_config$source %in% c("synthetic","synthetic_private")) stop("Select the synthesis mode used for generation")
out <- file.path(project_config$result_dir,"synthetic")
g <- readRDS(file.path(out,"generation.rds")); meta <- g$configuration
stopifnot(identical(meta$source,project_config$source))
ref <- load_synthesis_reference(project_config,meta$nref,meta$reference_seed)
rs <- reference_split(ref,meta$split_seed)
stopifnot(identical(object_hash(rs$development),meta$reference_signature))
# Verify generated inputs and models belong to this exact experiment.
stopifnot(identical(unname(tools::md5sum(file.path(project_config$data_dir,g$manifest$file))),g$manifest$md5))
syn <- read_cohort(project_config$data_dir,read_schema())
rd <- reference_features(rs$development); rv <- reference_features(rs$holdout)
pdir <- file.path(project_config$result_dir,"preparation")
stopifnot(file.exists(file.path(project_config$result_dir,"evaluation","holdout_predictions.rds")))
sd <- read_development(pdir); sv <- read_holdout(pdir)
stopifnot(!any(rd$patient_id %in% rv$patient_id),!any(sd$patient_id %in% sv$patient_id),
  !any(c(sd$patient_id,sv$patient_id) %in% c(rd$patient_id,rv$patient_id)))
spec <- read_predictors(); h <- project_config$horizons_days
write_table <- function(x,name) write.csv(x,file.path(out,paste0(name,".csv")),row.names=FALSE,na="")
catvars <- c("AGEGROUP","MENOSTAT","HISTGRAD","ETHNIC","STAGEINIT","STAGEBSL","STUDYTYPE","AEACNRIB","PROGRESS","ECOG","QTINTERCAT","PTMEDNAM","PTMEDSET","PTMEDBRESP","PTMEDREAS","RADIOSET","RADIOLOC","SURGERYRESIDIS","META","LOC",paste0("METALOC",1:6),paste0("RECSTATUS",1:3),paste0("THERAPY",1:5))
# Distributional fidelity uses the actual synthesis training partition and
# entire generated cohort, not the unseen reference holdout.
raw <- do.call(rbind,lapply(names(syn),function(t) variable_fidelity(rs$development[[t]],syn[[t]],catvars,t)))
write_table(raw,"variable_fidelity")
write_table(relational_fidelity(rs$development,syn),"relational_fidelity")
write_table(longitudinal_fidelity(rs$development,syn),"longitudinal_fidelity")
sf <- reference_features(syn)
write_table(variable_fidelity(rd[c(spec$variable,"time","event")],sf[c(spec$variable,"time","event")],c(spec$variable[spec$type=="categorical"],"event")),"feature_fidelity")
num <- spec$variable[spec$type=="numeric"]
write_table(correlation_fidelity(rd,sf,num),"correlation_fidelity")
write_table(correlation_fidelity(rd,sf,spec$variable,missing=TRUE),"missingness_fidelity")
km <- list(survival_summary(rd,"Reference development",h),survival_summary(sf,"Synthetic cohort",h))
for(k in c("summary","curve","horizons")) write_table(do.call(rbind,lapply(km,`[[`,k)),paste0("survival_",k))
write_table(association_fidelity(rd,sd,spec),"association_fidelity")
# Report only aggregate distance diagnostics, never nearest IDs or matches.
d <- rbind(distance_summary(nearest_feature_distance(rd,sf,spec),"Synthetic to reference development"),
           distance_summary(nearest_feature_distance(rd,rv,spec),"Reference holdout to reference development"))
write_table(d,"disclosure_diagnostics")
write_table(exact_table_matches(rs$development,syn),"exact_table_matches")
# Fixed models and four train/test combinations. Fit reference development
# only, with the same model registry/specification as the synthetic models.
reg <- model_registry(); sm <- load_locked_models(sd,project_config)
rm_models <- lapply(names(reg),function(k) { message("Reference fit: ",k); reg[[k]]$fit(rd,spec) }); names(rm_models) <- names(reg)
warns <- do.call(rbind,lapply(names(reg),function(k) {
  data.frame(model=k,reference_warning=paste(rm_models[[k]]$warnings,collapse=" | "),synthetic_warning=paste(sm[[k]]$warnings,collapse=" | "))
}))
write_table(warns,"transfer_fit_warnings")
if(any(nzchar(warns$reference_warning)|nzchar(warns$synthetic_warning)) && Sys.getenv("BCP_ACCEPT_TRANSFER_WARNINGS")!="yes")
  stop("Review synthetic/transfer_fit_warnings.csv. Resolve serious issues; explicitly set BCP_ACCEPT_TRANSFER_WARNINGS=yes only if acceptable.")
# No model tuning on either holdout. Censoring weights come from the target
# development population for both models compared on the same holdout.
runs <- list(TRTR=list(m=rm_models,train="Reference",target="Reference",censor=rd,valid=rv),
             TSTS=list(m=sm,train="Synthetic",target="Synthetic",censor=sd,valid=sv),
             TSTR=list(m=sm,train="Synthetic",target="Reference",censor=rd,valid=rv),
             TRTS=list(m=rm_models,train="Reference",target="Synthetic",censor=sd,valid=sv))
all_eval <- list()
for(run in names(runs)) for(k in names(reg)) {
  z <- runs[[run]]
  e <- transfer_evaluate(z$m[[k]],reg[[k]]$predict,z$censor,z$valid,h)
  for(v in names(e)) if(!is.null(e[[v]])) e[[v]] <- cbind(comparison=run,model=k,training=z$train,evaluation=z$target,e[[v]])
  all_eval[[paste(run,k)]] <- e
}
for(v in c("metrics","dca","calibration","roc")) {
  x <- do.call(rbind,lapply(all_eval,`[[`,v)); if(!is.null(x)) write_table(x,paste0("transfer_",v))
}
# Paired-target differences (point estimates only); comparisons between
# different targets have a different case mix and are not paired contrasts.
x <- do.call(rbind,lapply(all_eval,`[[`,"metrics")); x$horizon_key <- ifelse(is.na(x$horizon),"overall",as.character(x$horizon))
contrasts <- lapply(c("Reference","Synthetic"),function(t) {
  z <- x[x$evaluation==t,]; a <- z[z$training=="Reference",c("model","metric","horizon_key","value")]; b <- z[z$training=="Synthetic",c("model","metric","horizon_key","value")]
  d <- merge(a,b,by=c("model","metric","horizon_key"),suffixes=c("_reference_train","_synthetic_train")); d$difference <- d$value_synthetic_train-d$value_reference_train
  cbind(target=t,d)
})
write_table(do.call(rbind,contrasts),"transfer_differences")
write_table(data.frame(partition=c("Reference development","Reference holdout","Synthetic development","Synthetic holdout"),n=c(nrow(rd),nrow(rv),nrow(sd),nrow(sv)),events=c(sum(rd$event),sum(rv$event),sum(sd$event),sum(sv$event))),"assessment_partitions")
# Remove reference patient data and transient reference model objects from the
# script environment; no reference model is saved to a public model directory.
rm(ref,rs,rd,rv,rm_models,runs,sf,syn,sd,sv,sm)
rmarkdown::render("reports/08_synthetic_data_assessment.Rmd",knit_root_dir=normalizePath("."),output_dir=normalizePath(out),envir=new.env(parent=globalenv()))
