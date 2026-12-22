source("R/simulate_reference_data.R")
# All learned synthesis functions accept a nine-table reference cohort.
# IDs are never used as predictors. Outcome and observed time are jointly
# synthesized; no latent event/censoring times are reconstructed.
subset_cohort <- function(cohort, ids) {
  stopifnot(!anyDuplicated(ids),all(ids %in% cohort$main$USUBJID))
  lapply(cohort,function(x) x[x$USUBJID %in% ids,,drop=FALSE])
}
reference_split <- function(cohort,seed=2026L) {
  y <- make_outcomes(cohort$main)
  s <- make_split(y,seed=seed)
  list(development=subset_cohort(cohort,s$patient_id[s$partition=="development"]),
       holdout=subset_cohort(cohort,s$patient_id[s$partition=="holdout"]),split=s)
}
record_counts <- function(x,ids) as.integer(table(factor(x$USUBJID,levels=ids)))
# CART with stochastic empirical sampling within fitted leaves (or groups of
# leaves sharing a fitted value). Separate trees for missingness and observed
# values. No complete source patient or trajectory is copied as a unit.
fit_draw_tree <- function(x,y,minbucket=15L,maxdepth=5L,categorical=FALSE) {
  keep <- vapply(x,function(z) length(unique(z[!is.na(z)]))>1L,logical(1))
  x <- x[,keep,drop=FALSE]; good <- !is.na(y)
  vals <- y[good]
  fit <- NULL; groups <- NULL
  if(length(vals)>=2L*minbucket && length(unique(vals))>1L && ncol(x)) {
    d <- data.frame(.response=if(categorical) factor(vals) else vals,x[good,,drop=FALSE],check.names=FALSE)
    fit <- rpart::rpart(.response~.,data=d,method=if(categorical) "class" else "anova",
      control=rpart::rpart.control(minbucket=minbucket,minsplit=2L*minbucket,
        maxdepth=maxdepth,cp=.01,xval=0,maxsurrogate=0))
    if(!categorical) groups <- split(vals,as.character(predict(fit,newdata=d)))
  }
  list(fit=fit,groups=groups,values=vals,columns=names(x),categorical=categorical)
}
draw_tree <- function(m,x) {
  n <- nrow(x); if(!n) return(numeric())
  if(!length(m$values)) return(rep(NA_real_,n))
  sample_values <- function(v,k) v[sample.int(length(v),k,replace=TRUE)]
  if(is.null(m$fit)) return(sample_values(m$values,n))
  new <- x[,m$columns,drop=FALSE]
  if(isTRUE(m$categorical)) {
    pr <- predict(m$fit,newdata=new,type="prob")
    if(is.null(dim(pr))) pr <- matrix(pr,nrow=n,dimnames=list(NULL,names(pr)))
    pr <- as.matrix(pr)
    lev <- as.numeric(colnames(pr))
    return(vapply(seq_len(n),function(i) {
      p <- pr[i,]; if(any(!is.finite(p))||sum(p)<=0) return(sample_values(m$values,1L))
      lev[sample.int(length(lev),1L,prob=p)]
    },numeric(1)))
  }
  key <- as.character(predict(m$fit,newdata=new)); out <- sample_values(m$values,n)
  for(k in unique(key[!is.na(key)])) {
    i <- which(key==k); pool <- m$groups[[k]]
    if(is.null(pool)) pool <- m$values
    out[i] <- sample_values(pool,length(i))
  }
  out
}
fit_conditional <- function(x,y,categorical=FALSE) list(missing=fit_draw_tree(x,as.numeric(is.na(y))),
                                     value=fit_draw_tree(x,y,categorical=categorical))
draw_conditional <- function(m,x) {
  a <- draw_tree(m$value,x); miss <- draw_tree(m$missing,x)
  a[!is.na(miss)&miss==1] <- NA_real_; a
}
# Numeric encodings are preserved in output. The low-cardinality main fields
# are explicitly factors in synthpop, including the event indicator.
synthesize_main <- function(ref,n,seed) {
  ids <- ref$main$USUBJID
  tabnames <- setdiff(names(ref),"main")
  counts <- setNames(as.data.frame(lapply(tabnames,function(t) record_counts(ref[[t]],ids))),paste0("records_",tabnames))
  x <- cbind(ref$main[,setdiff(names(ref$main),c("USUBJID","STUDYTYPE")),drop=FALSE],counts)
  sparse <- grep("^(SAE|CTC|MH)(SOC_|HLG_)|^CMATC_",names(x),value=TRUE)
  core <- setdiff(names(x),sparse)
  # Remove constants/all-missing columns from the fit, then restore them.
  varies <- vapply(x[core],function(z) length(unique(z))>1L,logical(1))
  vars <- core[varies]; d <- x[vars]
  catvars <- names(d)[vapply(d,function(z) length(unique(z[!is.na(z)]))<=5L,logical(1))]
  catvars <- union(catvars,intersect(c("AGEGROUP","MENOSTAT","HISTGRAD","ETHNIC","STAGEINIT","STAGEBSL","PROGRESS"),vars))
  for(v in catvars) d[[v]] <- factor(ifelse(is.na(d[[v]]),"(missing)",as.character(d[[v]])))
  # Time follows event; both are synthesized conditionally on baseline fields.
  vars <- c(setdiff(vars,c("PROGRESS","PROGRESSDAY")),intersect(c("PROGRESS","PROGRESSDAY"),vars))
  d <- d[vars]
  stopifnot(ncol(d)>=2L)
  a <- synthpop::syn(d,method="cart",k=n,m=1,seed=seed,print.flag=FALSE,cart.minbucket=15)$syn
  for(v in catvars) { z <- as.character(a[[v]]); z[which(z=="(missing)")] <- NA_character_; a[[v]] <- as.numeric(z) }
  for(v in setdiff(core,vars)) a[[v]] <- rep(x[[v]][1L],n)
  a <- a[core]
  # Fit each sparse count conditional on core and the preceding count in its
  # group. This avoids a dense 295-column synthesis matrix.
  anchors <- intersect(c("AGEGROUP","MENOSTAT","HISTGRAD","META",paste0("METALOC",1:6),"PROGRESS","PROGRESSDAY"),core)
  for(g in c("SAE","CTC","MH","CM")) {
    cols <- grep(paste0("^",g,"(SOC_|HLG_|ATC_)"),sparse,value=TRUE)
    prev <- character()
    for(v in cols) {
      p <- unique(c(anchors,paste0(g,"COUNT"),prev))
      a[[v]] <- draw_conditional(fit_conditional(x[p],x[[v]]),a[p])
      zero <- !is.na(a[[paste0(g,"COUNT")]]) & a[[paste0(g,"COUNT")]]==0
      # Preserve structural blanks, but never generate positive counts for zero total.
      a[[v]][zero & !is.na(a[[v]])] <- 0
      prev <- v
    }
  }
  main <- a[setdiff(names(ref$main),c("USUBJID","STUDYTYPE"))]
  main$USUBJID <- sprintf("SYN%06d",seq_len(n)); main$STUDYTYPE <- 2
  list(main=main[names(ref$main)],ref_core=x[core],syn_core=a[core],tables=tabnames)
}
# Order each patient's records by the first time field, with undated rows last.
ordered_rows <- function(x,ids,day) {
  i <- match(x$USUBJID,ids); stopifnot(!anyNA(i))
  o <- order(i,x[[day]],seq_len(nrow(x)),na.last=TRUE)
  x <- x[o,,drop=FALSE]; i <- i[o]
  rank <- if(length(i)) as.integer(ave(seq_along(i),i,FUN=seq_along)) else integer()
  list(data=x,i=i,rank=rank)
}
# Pooled conditional row models share information across record positions.
# Generate one rank at a time; previous same-patient values are used as predictors.
synthesize_child <- function(ref,ref_ids,syn_ids,ref_anchor,syn_anchor,tab,count,landmark=99L) {
  day <- grep("DAY$",names(ref),value=TRUE)[1L]
  cols <- c(day,setdiff(names(ref),c("USUBJID",day)))
  r <- ordered_rows(ref,ref_ids,day); x <- r$data
  n <- length(syn_ids); stopifnot(length(count)==n,all(is.finite(count)),all(count>=0),all(count==floor(count)))
  if(!nrow(x) || !sum(count)) return(ref[FALSE,,drop=FALSE])
  old <- seq_len(nrow(x))-1L; old[r$rank==1L] <- NA_integer_
  ra <- data.frame(ref_anchor[r$i,,drop=FALSE],record_rank=r$rank,
    record_count=record_counts(ref,ref_ids)[r$i],row.names=NULL)
  # Each model sees earlier columns of the current row and previous values
  # of the same column, plus previous time. The count is learned in the main fit.
  fits <- list(); earlier <- character()
  for(v in cols) {
    p <- unique(c(day,v)); past <- x[old,p,drop=FALSE]; names(past) <- paste0("prev_",p)
    cur <- x[, earlier, drop = FALSE]
    if (length(earlier)) names(cur) <- paste0("cur_", earlier)
    xx <- cbind(ra,past,cur)
    fits[[v]] <- fit_conditional(xx,x[[v]],categorical=v %in% c("ECOG","QTINTERCAT","PTMEDNAM","PTMEDSET","PTMEDBRESP","PTMEDREAS","RADIOSET","RADIOLOC","SURGERYRESIDIS"))
    earlier <- c(earlier,v)
  }
  previous <- as.data.frame(setNames(lapply(cols,function(v) rep(NA_real_,n)),cols))
  rows <- list()
  for(j in seq_len(max(count))) {
    i <- which(count>=j); if(!length(i)) next
    sa <- data.frame(syn_anchor[i,,drop=FALSE],record_rank=j,record_count=count[i],row.names=NULL)
    cur <- data.frame(USUBJID=syn_ids[i]); earlier <- character()
    for(v in cols) {
      p <- unique(c(day,v)); past <- previous[i,p,drop=FALSE]; names(past) <- paste0("prev_",p)
      cc <- cur[, earlier, drop = FALSE]
      if (length(earlier)) names(cc) <- paste0("cur_", earlier)
      cur[[v]] <- draw_conditional(fits[[v]],cbind(sa,past,cc))
      earlier <- c(earlier,v)
    }
    # Enforce the temporal contract without inventing post-landmark observations.
    cur[[day]] <- pmin(cur[[day]],landmark)
    known <- !is.na(cur[[day]]) & !is.na(previous[[day]][i])
    cur[[day]][known] <- pmax(cur[[day]][known],previous[[day]][i][known])
    dates <- switch(tab,PriorMED=c("PTMEDSTARTDAY","PTMEDENDDAY"),PriorRAD=c("RADIOSTARTDAY","RADIOENDDAY"),NULL)
    if(length(dates)) { bad <- !is.na(cur[[dates[1]]]) & !is.na(cur[[dates[2]]]) & cur[[dates[2]]]<cur[[dates[1]]]; cur[[dates[2]]][bad] <- NA_real_ }
    if(tab=="VS") { bad <- !is.na(cur$SYSBP)&!is.na(cur$DIABP)&cur$SYSBP<cur$DIABP; cur$SYSBP[bad] <- cur$DIABP[bad] }
    previous[i,cols] <- cur[cols]; rows[[j]] <- cur[names(ref)]
  }
  ans <- do.call(rbind,rows); rownames(ans) <- NULL; ans
}
latest_anchor <- function(x,ids,v) {
  day <- grep("DAY$",names(x),value=TRUE)[1L]
  z <- ordered_rows(x,ids,day); good <- !is.na(z$data[[v]]) & !is.na(z$data[[day]])
  out <- rep(NA_real_,length(ids)); out[z$i[good]] <- z$data[[v]][good]; out
}
generate_synthetic_data <- function(reference_data,n=1600L,seed=3102L,landmark=99L) {
  stopifnot(n>=100L,n<=999999L,all(vapply(reference_data,is.data.frame,logical(1))))
  a <- audit_cohort(reference_data,landmark)
  stopifnot(!any(a$checks$severity=="error" & a$checks$flagged>0))
  set.seed(seed)
  m <- synthesize_main(reference_data,n,seed)
  set.seed(seed+1L)
  refids <- reference_data$main$USUBJID; synids <- m$main$USUBJID
  # Use a compact set of patient anchors, including all table counts, and
  # update with earlier tables' latest values to retain cross-table dependence.
  keys <- intersect(c("AGEGROUP","MENOSTAT","HISTGRAD","META",paste0("METALOC",1:6),"STAGEINITDAY","SAECOUNT","CTCCOUNT","MHCOUNT","CMCOUNT","PROGRESS","PROGRESSDAY",paste0("records_",m$tables)),names(m$ref_core))
  ra <- m$ref_core[keys]; sa <- m$syn_core[keys]
  out <- list(main=m$main)
  order_tabs <- c("ECOG","VS","QS1","QS2","ECG","PriorMED","PriorRAD","PriorSUR")
  for(tab in order_tabs) {
    message("Synthesizing ",tab)
    count <- m$syn_core[[paste0("records_",tab)]]
    out[[tab]] <- synthesize_child(reference_data[[tab]],refids,synids,ra,sa,tab,count,landmark)
    for(v in intersect(c("ECOG","HEIGHT","WEIGHT","SCORE1","SCORE2","SCORE3","SCORE4","SCORE5","QTCFTIME"),names(out[[tab]]))) {
      nm <- paste(tab,v,"latest",sep="_")
      ra[[nm]] <- latest_anchor(reference_data[[tab]],refids,v)
      sa[[nm]] <- latest_anchor(out[[tab]],synids,v)
    }
  }
  out <- out[names(reference_data)]
  a <- audit_cohort(out,landmark); stopifnot(!any(a$checks$severity=="error" & a$checks$flagged>0))
  stopifnot(!any(synids %in% refids))
  out
}
write_synthetic_cohort <- function(cohort,dir) {
  dir.create(file.path(dir,"train"),recursive=TRUE,showWarnings=FALSE)
  for(tab in names(cohort)) {
    path <- if(tab=="main") file.path(dir,"train.csv") else file.path(dir,"train",paste0(tab,".csv"))
    write.csv(cohort[[tab]],path,row.names=FALSE,na="")
  }
}
