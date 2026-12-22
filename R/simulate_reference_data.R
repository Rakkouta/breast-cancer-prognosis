# Independent reference simulation: never reads competition records or fitted models.
# Parameters are illustrative, not estimates of clinical distributions or treatment effects.
make_reference <- function(n=4000L,seed=3101L) {
  set.seed(seed)
  age <- sample(1:5,n,TRUE,prob=c(.07,.20,.31,.30,.12))
  grade <- sample(1:3,n,TRUE,prob=c(.15,.55,.30))
  severity <- rnorm(n,.35*(grade-2)+.10*(age-3),1)
  data.frame(AGEGROUP=age,MENOSTAT=ifelse(runif(n)<plogis(1.2*(age-2)),2,1),
    HISTGRAD=grade,burden=pmin(6L,1L+rpois(n,exp(.35+.35*severity))),
    stage_days=round(rlnorm(n,6.6+.15*severity,.65)),
    ecog=pmin(3L,pmax(0L,round(.8+.65*severity+rnorm(n,0,.5)))),
    height=round(rnorm(n,164,6),1),bmi=round(pmin(42,pmax(17,rnorm(n,25+.4*(age-3),4))),1),
    severity=severity)
}
empty_table <- function(schema,tab,n) {
  s <- schema[schema$table==tab,]; out <- lapply(s$type,function(t) if(t=="numeric") rep(NA_real_,n) else rep(NA_character_,n))
  as.data.frame(setNames(out,s$variable),check.names=FALSE,stringsAsFactors=FALSE)
}
simulate_reference_data <- function(schema, n=4000L, seed=3101L) {
  stopifnot(n>=100)
  base <- make_reference(n,seed)
  set.seed(seed+1L)
  ids <- sprintf("REF%06d",seq_len(n)); severity <- base$severity
  main <- empty_table(schema,"main",n); main$USUBJID <- ids; main$STUDYTYPE <- 2
  main$AGEGROUP <- base$AGEGROUP; main$MENOSTAT <- base$MENOSTAT; main$HISTGRAD <- base$HISTGRAD
  main$ETHNIC <- sample(c(1:3,97,98),n,TRUE); main$STAGEINIT <- sample(1:4,n,TRUE)
  main$STAGEBSL <- 4; main$STAGEINITDAY <- -base$stage_days; main$META <- 1; main$LOC <- rbinom(n,1,.2)
  sites <- t(vapply(base$burden,function(k) as.numeric(seq_len(6) %in% sample.int(6,k)),numeric(6)))
  main[paste0("METALOC",1:6)] <- as.data.frame(sites)
  for(v in c(paste0("RECSTATUS",1:3),paste0("THERAPY",1:5))) main[[v]] <- rbinom(n,1,.5)
  main$AEACNRIB <- sample(1:2,n,TRUE)
  # Populate sparse coded count blocks. SOC and HLG are illustrative separate
  # margins, not an asserted MedDRA hierarchy; all unspecified cells stay missing.
  for(g in c("SAE","CTC","MH","CM")) {
    rate <- switch(g,SAE=.20,CTC=.45,MH=1.5,CM=2)
    total <- rpois(n,rate*exp(.15*severity)); main[[paste0(g,"COUNT")]] <- total
    for(prefix in c("SOC_","HLG_","ATC_")) {
      cols <- grep(paste0("^",g,prefix),names(main),value=TRUE)
      if(length(cols)) {
        block <- matrix(0,n,length(cols))
        for(i in which(total>0)) block[i,] <- tabulate(sample.int(length(cols),total[i],replace=TRUE),nbins=length(cols))
        block[total==0,] <- NA_real_
        main[cols] <- as.data.frame(block)
      }
    }
  }
  # Longitudinal measurements conditional on the same simulated patient profile.
  visit_table <- function(tab,coverage=.85) {
    rows <- expand.grid(i=seq_len(n),day=c(-5,28,56,91)); rows <- rows[runif(nrow(rows))<coverage,,drop=FALSE]
    i <- rows$i; day <- rows$day; m <- nrow(rows); u <- severity[i]
    x <- empty_table(schema,tab,m); x$USUBJID <- ids[i]
    x[[grep("DAY$",names(x),value=TRUE)]] <- day
    z <- pmax(0,pmin(3,round(base$ecog[i]+.003*pmax(day,0)*u+rnorm(m,0,.5))))
    clip <- function(y) pmax(0,pmin(100,round(y,1)))
    if(tab=="ECOG") x$ECOG <- z
    if(tab=="VS") {
      x$HEIGHT <- base$height[i]; x$WEIGHT <- round(base$bmi[i]*(x$HEIGHT/100)^2-.025*pmax(day,0)*u+rnorm(m,0,1.3),1)
      x$DIABP <- round(pmax(45,rnorm(m,76,8))); x$SYSBP <- x$DIABP+round(pmax(15,rnorm(m,45,9)))
      x$HRTRATE <- round(pmax(45,rnorm(m,76+3*u,8)))
    }
    if(tab=="ECG") {
      x$QTCFTIME <- round(rnorm(m,425,20)); x$QTINTERV <- round(rnorm(m,410,20)); x$QTINTERCAT <- ifelse(x$QTCFTIME>480,3,ifelse(x$QTCFTIME>450,2,1))
      x$QRSINTERV <- round(rnorm(m,90,8)); x$PRINTERV <- round(rnorm(m,160,12)); x$EGHEARTRAT <- round(rnorm(m,76,8)); x$RRINTERV <- round(60000/x$EGHEARTRAT)
    }
    if(tab=="QS1") { x$SCORE1 <- clip(72-9*u-3*z+rnorm(m,0,8)); x$SCORE2 <- clip(78-8*u-4*z+rnorm(m,0,8)); x$SCORE3 <- clip(26+9*u+3*z+rnorm(m,0,8)) }
    if(tab=="QS2") { x$SCORE4 <- clip(60-7*u+rnorm(m,0,10)); x$SCORE5 <- clip(30+7*u+rnorm(m,0,10)) }
    for(v in setdiff(names(x),c("USUBJID",grep("DAY$",names(x),value=TRUE)))) x[[v]][runif(m)<.06] <- NA
    x
  }
  out <- list(main=main,ECG=visit_table("ECG",.55),ECOG=visit_table("ECOG"),VS=visit_table("VS"),QS1=visit_table("QS1",.68),QS2=visit_table("QS2",.65))
  for(tab in c("PriorMED","PriorRAD","PriorSUR")) {
    count <- rpois(n,switch(tab,PriorMED=1.7,PriorRAD=.6,PriorSUR=.7)*exp(.15*severity))
    i <- rep(seq_len(n),count); m <- length(i); x <- empty_table(schema,tab,m); x$USUBJID <- ids[i]
    end <- -sample(1:900,m,TRUE); start <- end-sample(15:365,m,TRUE)
    if(tab=="PriorMED") { x$PTMEDSTARTDAY <- start; x$PTMEDENDDAY <- end; x$PTMEDNAM <- sample(1:6,m,TRUE); x$PTMEDSET <- sample(1:3,m,TRUE); x$PTMEDBRESP <- sample(1:4,m,TRUE); x$PTMEDREAS <- sample(1:2,m,TRUE) }
    if(tab=="PriorRAD") { x$RADIOSTARTDAY <- start; x$RADIOENDDAY <- end; x$RADIOSET <- sample(1:3,m,TRUE); x$RADIOLOC <- sample(1:6,m,TRUE) }
    if(tab=="PriorSUR") { x$SURGERYDAY <- end; x$SURGERYRESIDIS <- sample(c(0,1,98,99),m,TRUE) }
    out[[tab]] <- x
  }
  # Event time after landmark; nonlinear and interaction terms, independent censoring.
  lp <- .35*severity+.20*(base$burden-2)+.22*base$ecog+.025*(base$bmi-25)^2/4+.18*(base$HISTGRAD-2)*severity
  t <- 900*(-log(runif(n))/exp(lp))^(1/1.2); ctime <- pmin(runif(n,400,2200),rexp(n,1/3500))
  event_day <- pmax(1,ceiling(t)); censor_day <- pmax(1,ceiling(ctime))
  out$main$PROGRESS <- as.integer(event_day<=censor_day)
  out$main$PROGRESSDAY <- 99+pmin(event_day,censor_day)
  out <- out[unique(schema$table)]
  out
}
