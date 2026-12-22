# Audit only: never mutates the source cohort or exports patient-level rows.
audit_cohort <- function(data, landmark_day = 99L, expected_domain = 2L) {
  main <- data$main
  ids <- unique(main$USUBJID[!is.na(main$USUBJID) & nzchar(main$USUBJID)])
  checks <- list()
  add <- function(tab, rule, n, severity = "review") {
    checks[[length(checks) + 1L]] <<- data.frame(table = tab, rule = rule,
      severity = severity, flagged = as.integer(n), stringsAsFactors = FALSE)
  }
  bad_id <- function(x) is.na(x) | !nzchar(x)
  add("main", "missing ID", sum(bad_id(main$USUBJID)), "error")
  add("main", "duplicate nonmissing ID (excess rows)", sum(duplicated(main$USUBJID) & !bad_id(main$USUBJID)), "error")
  add("main", "invalid event", sum(is.na(main$PROGRESS) | !main$PROGRESS %in% 0:1), "error")
  add("main", "invalid landmark follow-up", sum(is.na(main$PROGRESSDAY) | !is.finite(main$PROGRESSDAY) | main$PROGRESSDAY <= landmark_day, na.rm = TRUE), "error")
  if (!is.null(expected_domain)) add("main", "unexpected study type", sum(is.na(main$STUDYTYPE) | main$STUDYTYPE != expected_domain), "error")
  summaries <- list(); profiles <- list(); distributions <- list()
  for (tab in names(data)) {
    x <- data[[tab]]
    counts <- table(factor(x$USUBJID, levels = ids))
    summaries[[tab]] <- data.frame(table = tab, rows = nrow(x), columns = ncol(x),
      patients = sum(counts > 0), coverage = if(length(ids)) mean(counts > 0) else NA_real_,
      median_records_if_present = if(any(counts > 0)) median(counts[counts > 0]) else NA_real_)
    add(tab, "exact duplicate rows (excess)", sum(duplicated(x)))
    if (tab != "main") {
      add(tab, "missing ID", sum(bad_id(x$USUBJID)), "error")
      add(tab, "ID not in main", sum(!bad_id(x$USUBJID) & !x$USUBJID %in% ids), "error")
      distributions[[tab]] <- data.frame(table = tab, records = as.integer(names(table(counts))), patients = as.integer(table(counts)))
    }
    for (v in names(x)) {
      a <- x[[v]]; present <- a[!is.na(a)]; num <- is.numeric(a)
      finite <- if (num) present[is.finite(present)] else numeric()
      profiles[[length(profiles) + 1L]] <- data.frame(table = tab, variable = v,
        rows = length(a), missing = sum(is.na(a)), missing_pct = if(length(a)) 100*mean(is.na(a)) else NA_real_,
        distinct_observed = length(unique(present)), zeros = if(num) sum(present == 0) else NA_integer_,
        minimum = if(length(finite)) min(finite) else NA_real_,
        median = if(length(finite)) median(finite) else NA_real_, maximum = if(length(finite)) max(finite) else NA_real_)
      if (num) add(tab, paste(v, "nonfinite (excluding NA)"), sum(!is.na(a) & !is.finite(a)), "error")
      if (endsWith(v, "DAY") && v != "PROGRESSDAY") add(tab, paste(v, "after landmark"), sum(a > landmark_day, na.rm = TRUE), "error")
    }
  }
  allowed <- list(main = list(STUDYTYPE=1:2, ETHNIC=c(1:3,97,98), MENOSTAT=1:2, AGEGROUP=1:5,
      STAGEINIT=0:8, STAGEBSL=0:8, HISTGRAD=c(1:4,99), AEACNRIB=1:2),
    ECOG=list(ECOG=0:4), ECG=list(QTINTERCAT=1:3), PriorMED=list(PTMEDNAM=1:6,PTMEDSET=1:3,PTMEDBRESP=1:4,PTMEDREAS=1:2),
    PriorRAD=list(RADIOSET=1:3,RADIOLOC=1:6), PriorSUR=list(SURGERYRESIDIS=c(0,1,98,99)))
  binary <- grep("^(META$|LOC$|METALOC[1-6]$|RECSTATUS[1-3]$|THERAPY[1-5]$)", names(main), value=TRUE)
  for(v in binary) allowed$main[[v]] <- 0:1
  for(tab in names(allowed)) for(v in names(allowed[[tab]])) {
    a <- data[[tab]][[v]]
    add(tab, paste(v, "undocumented code"), sum(!is.na(a) & !a %in% allowed[[tab]][[v]]))
  }
  for(tab in c("QS1","QS2")) for(v in grep("^SCORE", names(data[[tab]]), value=TRUE)) {
    a <- data[[tab]][[v]]; add(tab,paste(v,"outside 0–100"),sum(a < 0 | a > 100,na.rm=TRUE))
  }
  for(tab in c("VS","ECG")) {
    for(v in setdiff(names(data[[tab]]), c("USUBJID","VSTESTDAY","ECGDAY","QTINTERCAT")))
      add(tab,paste(v,"nonpositive measurement"),sum(data[[tab]][[v]] <= 0,na.rm=TRUE))
  }
  add("VS","systolic below diastolic",sum(data$VS$SYSBP < data$VS$DIABP,na.rm=TRUE))
  # Same-day records can be genuine repeats; flag, do not delete.
  for(tab in c("VS","ECG","ECOG","QS1","QS2")) {
    day <- grep("DAY$",names(data[[tab]]),value=TRUE)
    k <- data[[tab]][c("USUBJID",day)]
    add(tab,"missing assessment day",sum(is.na(k[[day]])))
    add(tab,"repeated patient/day (excess)",sum(duplicated(k) & complete.cases(k)))
  }
  add("PriorMED","end before start",sum(data$PriorMED$PTMEDENDDAY < data$PriorMED$PTMEDSTARTDAY,na.rm=TRUE))
  add("PriorRAD","end before start",sum(data$PriorRAD$RADIOENDDAY < data$PriorRAD$RADIOSTARTDAY,na.rm=TRUE))
  for(v in grep("^(SAECOUNT|CTCCOUNT|MHCOUNT|CMCOUNT|SAESOC_|SAEHLG_|CTCSOC_|CTCHLG_|MHSOC_|MHHLG_|CMATC_)",names(main),value=TRUE)) {
    a <- main[[v]]; add("main",paste(v,"negative or fractional count"),sum(a<0 | a!=floor(a),na.rm=TRUE))
  }
  # Structural missingness: inspect rather than blindly impute.
  structural <- do.call(rbind,lapply(c("SAE","CTC","MH","CM"), function(prefix) {
    total <- main[[paste0(prefix,"COUNT")]]
    cols <- grep(paste0("^",prefix,"(SOC_|HLG_|ATC_)"), names(main), value=TRUE)
    all_blank <- rowSums(!is.na(main[cols])) == 0
    data.frame(group=prefix,total_zero=sum(total==0,na.rm=TRUE),
      zero_all_blank=sum(total==0 & all_blank,na.rm=TRUE),
      positive_all_blank=sum(total>0 & all_blank,na.rm=TRUE), total_missing=sum(is.na(total)))
  }))
  list(tables=do.call(rbind,summaries), variables=do.call(rbind,profiles),
       checks=do.call(rbind,checks), structural=structural,
       record_counts=do.call(rbind,distributions))
}
write_audit <- function(audit, directory) {
  dir.create(directory, recursive=TRUE, showWarnings=FALSE)
  for(n in names(audit)) write.csv(audit[[n]],file.path(directory,paste0(n,".csv")),row.names=FALSE,na="")
  invisible(audit)
}
