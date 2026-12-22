# Patient-level features, calculated independently for each patient.
# Retain a wide feature bank; final model inputs are selected later in development.
visit_summary <- function(x, day, value) {
  ok <- !is.na(x[[day]]) & !is.na(x[[value]])
  t <- x[[day]][ok]; v <- x[[value]][ok]
  o <- order(t); t <- t[o]; v <- v[o]; n <- length(v)
  before <- which(t <= 0); after <- which(t > 0)
  baseline <- if(length(before)) v[tail(before,1)] else NA_real_
  latest <- if(n) tail(v,1) else NA_real_
  change <- if(length(before) && length(after)) latest-baseline else NA_real_
  c(n=n, baseline=baseline, latest=latest,
    mean=if(n) mean(v) else NA_real_, min=if(n) min(v) else NA_real_,
    max=if(n) max(v) else NA_real_, change=change,
    latest_day=if(n) tail(t,1) else NA_real_)
}
# Count records with known category; no records means no documented history,
# not proof of no treatment. Keep a separate coverage indicator.
category_count <- function(x, level) {
  if (!length(x)) return(0)
  if (all(is.na(x))) return(NA_real_)
  sum(x == level,na.rm=TRUE)
}
make_features <- function(data, landmark_day=99L, outcomes=TRUE) {
  main <- data$main; ids <- main$USUBJID
  if (anyNA(ids) || anyDuplicated(ids)) stop("Invalid IDs")
  f <- main[,setdiff(names(main),c("PROGRESS","PROGRESSDAY")),drop=FALSE]
  names(f)[names(f)=="USUBJID"] <- "patient_id"
  f$metastatic_sites <- rowSums(f[paste0("METALOC",1:6)],na.rm=FALSE)
  # STAGEINITDAY may be negative; do not treat positive values as history length.
  f$days_since_initial_staging <- ifelse(f$STAGEINITDAY <= 0,-f$STAGEINITDAY,NA_real_)
  f$STAGEINITDAY <- NULL
  for (tab in c("ECG","ECOG","VS","QS1","QS2")) {
    x <- data[[tab]]; day <- grep("DAY$",names(x),value=TRUE)
    if (anyNA(x[[day]]) || any(x[[day]] > landmark_day)) stop("Invalid visit days: ",tab)
    if (anyDuplicated(x[c("USUBJID",day)])) stop("Clean repeated visits first: ",tab)
    # BMI uses measurements at the same visit only.
    if(tab=="VS") x$BMI <- ifelse(x$HEIGHT>0 & x$WEIGHT>0,x$WEIGHT/(x$HEIGHT/100)^2,NA_real_)
    groups <- split(seq_len(nrow(x)),factor(x$USUBJID,levels=ids),drop=FALSE)
    f[[paste0(tab,"_visit_count")]] <- as.numeric(lengths(groups))
    for (v in setdiff(names(x),c("USUBJID",day))) {
      mat <- t(vapply(groups,function(i) visit_summary(x[i,,drop=FALSE],day,v),c(n=0, baseline=0, latest=0, mean=0, min=0, max=0, change=0, latest_day=0)))
      # A coded ordinal category should not have a numerical mean or change here.
      keep <- if(v=="QTINTERCAT") c("n","baseline","latest","max","latest_day") else colnames(mat)
      for (k in keep) f[[paste(tab,v,k,sep="_")]] <- unname(mat[,k])
    }
  }
  specs <- list(PriorMED=list(PTMEDNAM=1:6,PTMEDSET=1:3,PTMEDBRESP=1:4,PTMEDREAS=1:2),
                PriorRAD=list(RADIOSET=1:3,RADIOLOC=1:6),PriorSUR=list(SURGERYRESIDIS=c(0,1,98,99)))
  for (tab in names(specs)) {
    x <- data[[tab]]
    groups <- split(seq_len(nrow(x)),factor(x$USUBJID,levels=ids),drop=FALSE)
    f[[paste0(tab,"_record_count")]] <- as.numeric(lengths(groups))
    for (v in names(specs[[tab]])) {
      f[[paste(tab,v,"known_count",sep="_")]] <- vapply(groups,function(i) sum(!is.na(x[[v]][i])),integer(1))
      for (k in specs[[tab]][[v]]) f[[paste(tab,v,k,sep="_")]] <- vapply(groups,function(i) category_count(x[[v]][i],k),numeric(1))
    }
    if(tab != "PriorSUR") {
      d <- if(tab=="PriorMED") c("PTMEDSTARTDAY","PTMEDENDDAY") else c("RADIOSTARTDAY","RADIOENDDAY")
      duration <- x[[d[2]]]-x[[d[1]]]
      f[[paste0(tab,"_mean_duration")]] <- vapply(groups,function(i) {
        a <- duration[i]; if(all(is.na(a))) NA_real_ else mean(a,na.rm=TRUE)
      },numeric(1))
    }
  }
  if(outcomes) {
    y <- make_outcomes(main,landmark_day)
    stopifnot(identical(f$patient_id,y$patient_id))
    f$time <- y$time; f$event <- y$event
  }
  stopifnot(nrow(f)==length(ids),!anyDuplicated(names(f)),!anyDuplicated(f$patient_id))
  f
}

# Split once; use only the development cohort for detailed EDA and subsequent tuning.
make_split <- function(features, seed=2026L, fraction=.8) {
  stopifnot(fraction>0,fraction<1,!anyNA(features$event),all(features$event %in% 0:1))
  set.seed(seed)
  groups <- split(sort(features$patient_id),features$event[match(sort(features$patient_id),features$patient_id)])
  if(any(lengths(groups)<2L)) stop("Too few patients in an outcome stratum")
  development <- unlist(lapply(groups,function(x) sample(x,max(1L,min(length(x)-1L,floor(length(x)*fraction))))),use.names=FALSE)
  data.frame(patient_id=features$patient_id,partition=ifelse(features$patient_id %in% development,"development","holdout"))
}
