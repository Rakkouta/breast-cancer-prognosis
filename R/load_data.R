# Shared contract: main + eight named tables; original columns retained.
read_schema <- function(path = "data/schema.csv") {
  read.csv(path, stringsAsFactors = FALSE)
}
read_cohort <- function(data_dir, schema, split = "train", outcomes = TRUE, require_synthetic = Sys.getenv("BCP_DATA_SOURCE") %in% c("synthetic","synthetic_private")) {
  stopifnot(split %in% c("train", "test"))
  tables <- unique(schema$table)
  out <- setNames(vector("list", length(tables)), tables)
  for (tab in tables) {
    spec <- schema[schema$table == tab, , drop = FALSE]
    if (!outcomes) spec <- spec[spec$role != "outcome", , drop = FALSE]
    path <- if (tab == "main") file.path(data_dir, paste0(split, ".csv")) else
      file.path(data_dir, split, paste0(tab, ".csv"))
    if (!file.exists(path)) stop("Missing required file: ", path)
    x <- read.csv(path, colClasses = "character", na.strings = c("", "NA"),
                  check.names = FALSE, strip.white = TRUE, stringsAsFactors = FALSE)
    if (anyDuplicated(names(x))) stop("Duplicate column names: ", tab)
    absent <- setdiff(spec$variable, names(x))
    extra <- setdiff(names(x), spec$variable)
    if (length(absent) || length(extra)) stop("Schema mismatch in ", tab,
      "; missing: ", paste(absent, collapse = ", "), "; extra: ", paste(extra, collapse = ", "))
    x <- x[spec$variable]
    for (v in spec$variable[spec$type == "numeric"]) {
      y <- suppressWarnings(as.numeric(x[[v]]))
      bad <- !is.na(x[[v]]) & is.na(y)
      if (any(bad)) stop("Non-numeric input in ", tab, "/", v, ": ", sum(bad), " rows")
      x[[v]] <- y
    }
    out[[tab]] <- x
  }
  if (isTRUE(require_synthetic) &&
      any(!grepl("^SYN[0-9]{6}$",out$main$USUBJID))) stop("Synthetic source requires generated SYN IDs")
  out
}

make_outcomes <- function(main, landmark_day = 99L) {
  if (anyNA(main$PROGRESSDAY) || any(!is.finite(main$PROGRESSDAY)) ||
      any(main$PROGRESSDAY <= landmark_day) || anyNA(main$PROGRESS) ||
      any(!main$PROGRESS %in% c(0, 1))) stop("Invalid outcome or risk set")
  data.frame(patient_id = main$USUBJID,
             time = main$PROGRESSDAY - landmark_day, event = main$PROGRESS)
}
