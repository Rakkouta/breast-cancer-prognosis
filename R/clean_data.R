# Deterministic cleaning only. No fitted transformations or outcome-based rules.
clean_cohort <- function(data, landmark_day = 99L, outcomes = TRUE) {
  ids <- data$main$USUBJID
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) stop("Invalid main IDs")
  if (outcomes) make_outcomes(data$main, landmark_day)
  log <- list()
  note <- function(table, rule, n) {
    log[[length(log) + 1L]] <<- data.frame(table=table, rule=rule, changed=as.integer(n))
  }
  for (tab in names(data)) {
    x <- data[[tab]]
    if (anyNA(x$USUBJID) || any(!x$USUBJID %in% ids)) stop("Invalid linkage: ", tab)
    for (v in names(x)) {
      z <- x[[v]]
      if (is.numeric(z) && any(!is.na(z) & !is.finite(z))) stop("Nonfinite values: ",tab,"/",v)
      if (endsWith(v,"DAY") && v != "PROGRESSDAY" && any(z > landmark_day, na.rm=TRUE)) stop("Post-landmark data: ",tab,"/",v)
    }
    if (tab != "main") {
      dup <- duplicated(x)
      note(tab,"exact duplicate rows removed",sum(dup))
      x <- x[!dup,,drop=FALSE]
    }
    data[[tab]] <- x
  }
  for (g in c("SAE","CTC","MH","CM")) {
    x <- data$main
    cols <- grep(paste0("^",g,"(SOC_|HLG_|ATC_)"),names(x),value=TRUE)
    zero <- !is.na(x[[paste0(g,"COUNT")]]) & x[[paste0(g,"COUNT")]] == 0
    n <- 0L
    for (v in cols) {
      # Do not silently override an inconsistent observed positive count.
      if (any(zero & !is.na(x[[v]]) & x[[v]] != 0)) stop("Count contradicts zero total: ",v)
      change <- zero & is.na(x[[v]])
      n <- n + sum(change); x[[v]][change] <- 0
    }
    note("main",paste(g,"structural blanks set to zero"),n)
    data$main <- x
  }
  dates <- list(PriorMED=c("PTMEDSTARTDAY","PTMEDENDDAY"),PriorRAD=c("RADIOSTARTDAY","RADIOENDDAY"))
  for (tab in names(dates)) {
    x <- data[[tab]]; d <- dates[[tab]]
    bad <- !is.na(x[[d[1]]]) & !is.na(x[[d[2]]]) & x[[d[2]]] < x[[d[1]]]
    x[[d[2]]][bad] <- NA_real_
    note(tab,"inconsistent end dates set to NA",sum(bad))
    data[[tab]] <- x
  }
  # Preserve original rows until same-day aggregation; never use undated visits.
  for (tab in c("ECG","ECOG","VS","QS1","QS2")) {
    x <- data[[tab]]; day <- grep("DAY$",names(x),value=TRUE)
    note(tab,"undated visits excluded from feature construction",sum(is.na(x[[day]])))
    x <- x[!is.na(x[[day]]),,drop=FALSE]
    groups <- split(seq_len(nrow(x)),interaction(x$USUBJID,x[[day]],drop=TRUE))
    rows <- lapply(groups,function(i) {
      r <- x[i[1],,drop=FALSE]
      for (v in setdiff(names(x),c("USUBJID",day))) {
        a <- x[[v]][i]; a <- a[!is.na(a)]
        r[[v]] <- if (!length(a)) NA_real_ else if(v %in% c("ECOG","QTINTERCAT")) max(a) else median(a)
      }
      r
    })
    y <- if(length(rows)) do.call(rbind,rows) else x
    rownames(y) <- NULL
    note(tab,"same-day excess rows consolidated",nrow(x)-nrow(y))
    data[[tab]] <- y
  }
  list(data=data, log=do.call(rbind,log))
}
