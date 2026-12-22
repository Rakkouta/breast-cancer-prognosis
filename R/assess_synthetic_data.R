# Fidelity summaries; all reported data are aggregate, not a release guarantee.
finite_quantile <- function(x,p=.5) {
  x <- x[is.finite(x)]; if(length(x)) unname(quantile(x,p)) else NA_real_
}
ks_distance <- function(a,b) {
  a <- a[is.finite(a)]; b <- b[is.finite(b)]
  if(!length(a)||!length(b)) return(NA_real_)
  z <- sort(unique(c(a,b))); max(abs(ecdf(a)(z)-ecdf(b)(z)))
}
tv_distance <- function(a,b) {
  if(!length(a)||!length(b)) return(NA_real_)
  a <- ifelse(is.na(a),"(missing)",as.character(a)); b <- ifelse(is.na(b),"(missing)",as.character(b))
  lev <- union(unique(a),unique(b))
  sum(abs(as.numeric(table(factor(a,levels=lev)))/length(a)-as.numeric(table(factor(b,levels=lev)))/length(b)))/2
}
variable_fidelity <- function(a,b,catvars=character(),table="features") {
  cols <- setdiff(intersect(names(a),names(b)),c("USUBJID","patient_id"))
  do.call(rbind,lapply(cols,function(v) {
    x <- a[[v]]; y <- b[[v]]; cat <- v %in% catvars || !is.numeric(x)
    mx <- if(length(x)) mean(is.na(x)) else NA_real_; my <- if(length(y)) mean(is.na(y)) else NA_real_
    data.frame(table=table,variable=v,type=if(cat) "categorical" else "numeric",
      reference_missing=mx,synthetic_missing=my,missing_difference=my-mx,
      reference_median=if(!cat) finite_quantile(x) else NA_real_,synthetic_median=if(!cat) finite_quantile(y) else NA_real_,
      KS=if(!cat) ks_distance(x,y) else NA_real_,TV=if(cat) tv_distance(x,y) else NA_real_)
  }))
}
relational_fidelity <- function(ref,syn) {
  ids <- ref$main$USUBJID; sid <- syn$main$USUBJID
  do.call(rbind,lapply(setdiff(names(ref),"main"),function(t) {
    a <- record_counts(ref[[t]],ids); b <- record_counts(syn[[t]],sid)
    data.frame(table=t,reference_coverage=mean(a>0),synthetic_coverage=mean(b>0),
      reference_mean_count=mean(a),synthetic_mean_count=mean(b),count_KS=ks_distance(a,b))
  }))
}
longitudinal_fidelity <- function(ref,syn) {
  tabs <- c("ECOG","VS","ECG","QS1","QS2")
  summary <- function(x,tab,v) {
    day <- grep("DAY$",names(x),value=TRUE)[1L]; z <- split(x,x$USUBJID)
    stat <- lapply(z,function(a) {
      a <- a[!is.na(a[[day]]) & !is.na(a[[v]]),,drop=FALSE]; a <- a[order(a[[day]]),,drop=FALSE]
      if(nrow(a)<2L) return(c(change=NA,within_sd=NA,gap=NA))
      c(change=tail(a[[v]],1)-a[[v]][1],within_sd=sd(a[[v]]),gap=median(diff(a[[day]])))
    })
    if(length(stat)) do.call(rbind,stat) else matrix(NA_real_,0,3,dimnames=list(NULL,c("change","within_sd","gap")))
  }
  rows <- list()
  for(t in tabs) for(v in setdiff(names(ref[[t]]),c("USUBJID",grep("DAY$",names(ref[[t]]),value=TRUE),"QTINTERCAT"))) {
    a <- summary(ref[[t]],t,v); b <- summary(syn[[t]],t,v)
    for(k in colnames(a)) rows[[length(rows)+1L]] <- data.frame(table=t,variable=v,statistic=k,
      reference_n=sum(is.finite(a[,k])),synthetic_n=sum(is.finite(b[,k])),reference_median=finite_quantile(a[,k]),synthetic_median=finite_quantile(b[,k]),KS=ks_distance(a[,k],b[,k]))
  }
  do.call(rbind,rows)
}
correlation_fidelity <- function(a,b,vars,missing=FALSE) {
  x <- a[vars]; y <- b[vars]
  if(missing) { x[] <- lapply(x,function(z) as.numeric(is.na(z))); y[] <- lapply(y,function(z) as.numeric(is.na(z))) }
  m1 <- suppressWarnings(cor(x,use="pairwise.complete.obs",method="spearman")); m2 <- suppressWarnings(cor(y,use="pairwise.complete.obs",method="spearman"))
  ij <- which(upper.tri(m1),arr.ind=TRUE)
  data.frame(x=rownames(m1)[ij[,1]],y=colnames(m1)[ij[,2]],reference=m1[ij],synthetic=m2[ij],difference=m2[ij]-m1[ij])
}
survival_summary <- function(d,label,horizons) {
  km <- survival::survfit(survival::Surv(time,event)~1,data=d)
  reverse <- survival::survfit(survival::Surv(time,1-event)~1,data=d)
  s <- vapply(horizons,function(t) if(t<=max(d$time)||tail(km$surv,1)==0) step_at(km$time,km$surv,t,initial=1) else NA_real_,numeric(1))
  med <- unname(summary(reverse)$table["median"])
  list(summary=data.frame(sample=label,n=nrow(d),events=sum(d$event),event_fraction=mean(d$event),median_observed=median(d$time),median_followup_reverse_KM=med),
    curve=data.frame(sample=label,time=c(0,km$time),survival=c(1,km$surv)),
    horizons=data.frame(sample=label,horizon=horizons,survival=s))
}
# Common univariable effect scale: continuous terms are per one reference-dev SD,
# categorical terms use one shared reference level. These are associations, not
# adjusted effects and not evidence of clinical validity.
association_fidelity <- function(a,b,spec) {
  fit <- function(d,x) {
    good <- !is.na(x); d <- data.frame(time=d$time[good],event=d$event[good],x=x[good])
    if(nrow(d)<20L||sum(d$event)<5L||length(unique(d$x))<2L) return(NULL)
    warn <- FALSE
    f <- tryCatch(withCallingHandlers(survival::coxph(survival::Surv(time,event)~x,data=d),warning=function(w) {warn<<-TRUE;invokeRestart("muffleWarning")}),error=function(e) NULL)
    if(is.null(f)||warn||any(!is.finite(coef(f)))) return(NULL)
    data.frame(term=names(coef(f)),logHR=unname(coef(f)))
  }
  rows <- list()
  for(i in seq_len(nrow(spec))) {
    v <- spec$variable[i]; x <- a[[v]]; y <- b[[v]]
    if(spec$type[i]=="numeric") { s <- sd(x,na.rm=TRUE); if(!is.finite(s)||s<=0) next; x <- x/s; y <- y/s }
    else { lev <- sort(unique(as.character(x[!is.na(x)]))); if(length(lev)<2L) next; x <- factor(x,levels=lev); y <- factor(y,levels=lev) }
    p <- fit(a,x); q <- fit(b,y)
    if(is.null(p)||is.null(q)) next
    z <- merge(p,q,by="term",suffixes=c("_reference","_synthetic"),all=TRUE)
    rows[[length(rows)+1L]] <- cbind(variable=v,z)
  }
  if(length(rows)) do.call(rbind,rows) else data.frame(variable=character(),term=character(),logHR_reference=numeric(),logHR_synthetic=numeric())
}
# Distance uses reference-development ranges for numerical fields, categorical
# mismatch, and missingness mismatch. Equal missing pairs contribute zero.
# Only the fixed predictor set is checked; this is not an anonymity test.
nearest_feature_distance <- function(ref,query,spec) {
  ans <- rep(Inf,nrow(query)); p <- nrow(spec)
  for(i in seq_len(nrow(query))) {
    d <- numeric(nrow(ref))
    for(j in seq_len(p)) {
      v <- spec$variable[j]; a <- ref[[v]]; b <- query[[v]][i]
      both <- !is.na(a)&!is.na(b); diff <- as.numeric(xor(is.na(a),is.na(b)))
      if(spec$type[j]=="numeric") {
        rg <- if(any(is.finite(a))) base::diff(range(a,na.rm=TRUE)) else 0
        diff[both] <- if(rg>0) pmin(1,abs(a[both]-b)/rg) else as.numeric(a[both]!=b)
      } else diff[both] <- as.numeric(as.character(a[both])!=as.character(b))
      d <- d+diff
    }
    ans[i] <- min(d/p)
  }
  ans
}
distance_summary <- function(x,label) data.frame(sample=label,n=length(x),exact_selected_feature_match=mean(x<=1e-12),p01=finite_quantile(x,.01),p05=finite_quantile(x,.05),median=finite_quantile(x))
# Cross-domain scoring uses censoring from the target development partition,
# not the source training partition. Skip unsupported time horizons.
transfer_evaluate <- function(model,predict,train_target,valid,horizons) {
  p0 <- predict(model,valid,0)
  metrics <- data.frame(metric="Harrell C",horizon=NA_real_,value=harrell_c(valid,p0$score))
  dca <- list(); cal <- list(); roc <- list()
  for(t in horizons) {
    val <- rep(NA_real_,4L)
    if(t<=model$max_time) {
      p <- predict(model,valid,t); risk <- p$risk[,1]; z <- ipcw_status(train_target,valid,t)
      a <- ipcw_roc(train_target,valid,risk,t)
      val <- c(a$auc,ipcw_brier(train_target,valid,risk,t),calibration_parameters(z,risk))
      if(nrow(a$curve)) roc[[length(roc)+1L]] <- data.frame(horizon=t,a$curve)
      dca[[length(dca)+1L]] <- data.frame(horizon=t,net_benefit(z,risk,seq(.05,.60,.025)))
      cal[[length(cal)+1L]] <- data.frame(horizon=t,calibration_groups(valid,risk,t))
    }
    metrics <- rbind(metrics,data.frame(metric=c("Time-dependent AUC","IPCW Brier","Calibration intercept","Calibration slope"),horizon=t,value=unname(val)))
  }
  grid <- sort(unique(c(0,seq(30,max(horizons),by=30),horizons)))
  ibs <- NA_real_
  if(max(grid)<=model$max_time) {
    p <- predict(model,valid,grid); b <- vapply(seq_along(grid),function(j) if(!grid[j]) mean(p$risk[,j]^2) else ipcw_brier(train_target,valid,p$risk[,j],grid[j]),numeric(1))
    if(all(is.finite(b))) ibs <- sum(diff(grid)*(head(b,-1)+tail(b,-1))/2)/max(grid)
  }
  list(metrics=rbind(metrics,data.frame(metric="Integrated Brier",horizon=max(grid),value=ibs)),
       dca=if(length(dca)) do.call(rbind,dca) else NULL,calibration=if(length(cal)) do.call(rbind,cal) else NULL,
       roc=if(length(roc)) do.call(rbind,roc) else NULL)
}

# Exact row matches exclude linkage identifiers. A match in a low-dimensional
# coded table is not by itself evidence that a patient was copied.
exact_table_matches <- function(ref,syn) {
  row_key <- function(d) {
    d <- d[setdiff(names(d),"USUBJID")]
    if(!nrow(d)) return(character())
    a <- lapply(d,function(x) ifelse(is.na(x),"<NA>",if(is.numeric(x)) sprintf("%.17g",x) else as.character(x)))
    do.call(paste,c(a,sep="|"))
  }
  do.call(rbind,lapply(names(ref),function(t) {
    a <- row_key(ref[[t]]); b <- row_key(syn[[t]])
    data.frame(table=t,synthetic_rows=length(b),exact_row_matches=sum(b %in% a),fraction=if(length(b)) mean(b %in% a) else NA_real_)
  }))
}
