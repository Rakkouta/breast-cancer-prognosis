# Fit all data-dependent transformations on the analysis partition only.
read_predictors <- function(path = "config/predictors.csv") {
  spec <- read.csv(path, stringsAsFactors = FALSE)
  stopifnot(!anyDuplicated(spec$variable), all(spec$type %in% c("numeric", "categorical")))
  forbidden <- c("patient_id", "USUBJID", "STUDYTYPE", "PROGRESS", "PROGRESSDAY", "time", "event")
  if (any(spec$variable %in% forbidden)) stop("Identifier, domain or outcome in predictor list")
  spec
}
check_predictors <- function(data, spec) {
  missing <- setdiff(spec$variable, names(data))
  if (length(missing)) stop("Missing predictors: ", paste(missing, collapse = ", "))
  if (!nrow(data)) stop("No patients supplied")
  for (v in spec$variable[spec$type == "numeric"]) {
    if (!is.numeric(data[[v]]) || any(!is.na(data[[v]]) & !is.finite(data[[v]])))
      stop("Invalid numeric input: ", v)
  }
}
encode_predictors <- function(data, prep) {
  check_predictors(data, prep$spec)
  columns <- list()
  for (v in names(prep$rules)) {
    r <- prep$rules[[v]]
    z <- data[[v]]
    if (r$type == "numeric") {
      z[is.na(z)] <- r$median
      columns[[v]] <- (z - r$mean) / r$sd
    } else {
      z <- as.character(z)
      z[is.na(z) | !nzchar(z)] <- "(missing)"
      z[!z %in% r$levels] <- r$reference
      for (lev in setdiff(r$levels, r$reference))
        columns[[paste(v, lev, sep = "__")]] <- as.numeric(z == lev)
    }
  }
  x <- as.data.frame(columns, check.names = FALSE)
  if (!ncol(x)) stop("No usable predictors")
  names(x) <- make.names(names(x), unique = TRUE)
  x
}
fit_preprocessor <- function(data, spec, min_category_n = 10L) {
  check_predictors(data, spec)
  rules <- list(); notes <- list()
  note <- function(v, action, detail) {
    notes[[length(notes)+1L]] <<- data.frame(variable=v, action=action, detail=detail)
  }
  for (i in seq_len(nrow(spec))) {
    v <- spec$variable[i]; z <- data[[v]]
    if (spec$type[i] == "numeric") {
      if (all(is.na(z))) { note(v,"drop","all missing"); next }
      med <- median(z, na.rm=TRUE); n_missing <- sum(is.na(z)); z[is.na(z)] <- med
      s <- sd(z)
      if (!is.finite(s) || s < 1e-10) { note(v,"drop","constant after imputation"); next }
      rules[[v]] <- list(type="numeric",median=med,mean=mean(z),sd=s)
      note(v,"numeric",paste("median imputation; missing:",n_missing,"; scaled by training SD"))
    } else {
      z <- as.character(z); z[is.na(z) | !nzchar(z)] <- "(missing)"
      counts <- sort(table(z), decreasing=TRUE)
      ref <- names(counts)[1L]
      levels <- unique(c(ref,names(counts)[counts >= min_category_n]))
      if (length(levels)<2L) { note(v,"drop","no second sufficiently frequent category"); next }
      rules[[v]] <- list(type="categorical",levels=levels,reference=ref)
      note(v,"categorical",paste("reference:",ref,"; rare/unseen mapped to reference; kept:",paste(levels,collapse=", ")))
    }
  }
  prep <- list(spec=spec,rules=rules,log=do.call(rbind,notes))
  x <- encode_predictors(data,prep)
  # Remove exact linear dependencies with an intercept in the design.
  q <- qr(cbind(intercept=1,as.matrix(x)), tol=1e-8)
  retained <- sort(q$pivot[seq_len(q$rank)])
  prep$columns <- names(x)[retained[retained>1L]-1L]
  if (!length(prep$columns)) stop("No independent predictors")
  prep$dropped_encoded <- setdiff(names(x),prep$columns)
  prep
}
apply_preprocessor <- function(data, prep) {
  x <- encode_predictors(data,prep)
  x <- x[,prep$columns,drop=FALSE]
  stopifnot(nrow(x)==nrow(data),all(is.finite(as.matrix(x))))
  x
}
