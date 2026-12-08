# Internal helpers for ctmaPRaw: primary raw data input and export of
# synthesized data (wide or long format).

.ctmaPRawFlag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x))
    stop(name, " must be TRUE or FALSE.", call.=FALSE)
  x
}

.ctmaPRawCheckExportArgs <- function(export, exportFormat, includeTimePoints,
                                     includeTimeIntervals, activeDirectory,
                                     primaryRawData, includeTIPreds) {
  includeTimePoints <- .ctmaPRawFlag(includeTimePoints, "includeTimePoints")
  includeTimeIntervals <- .ctmaPRawFlag(includeTimeIntervals, "includeTimeIntervals")
  exporting <- !(is.null(export) || identical(export, FALSE))
  if (exporting && (!is.character(export) || length(export) != 1L ||
                    is.na(export) || !nzchar(export)))
    stop("export must be NULL or a file name, e.g. export = \"synthesized.csv\".",
         call.=FALSE)
  if (!exporting && (includeTimePoints || includeTimeIntervals))
    warning("Time points and time intervals can only be added if the synthesized ",
            "data are exported to a file specified with export = \"filename\". ",
            "includeTimePoints and includeTimeIntervals are ignored.", call.=FALSE)
  if (!is.null(primaryRawData) &&
      (!is.character(primaryRawData) || length(primaryRawData) != 1L ||
       is.na(primaryRawData) || !nzchar(primaryRawData)))
    stop("primaryRawData must be NULL or a file name in activeDirectory.", call.=FALSE)
  if ((exporting || !is.null(primaryRawData)) && is.null(activeDirectory))
    stop("No active directory has been specified! Supply activeDirectory when ",
         "using export or primaryRawData.", call.=FALSE)
  if (!is.null(includeTIPreds) && is.null(primaryRawData))
    stop("includeTIPreds can only be used together with primaryRawData.", call.=FALSE)
  exporting
}

.ctmaPRawDirectory <- function(activeDirectory) {
  if (is.null(activeDirectory)) return(NULL)
  if (!is.character(activeDirectory) || length(activeDirectory) != 1L ||
      is.na(activeDirectory) || !nzchar(activeDirectory))
    stop("activeDirectory must be a single directory path.", call.=FALSE)
  if (!grepl("[/\\\\]$", activeDirectory))
    activeDirectory <- paste0(activeDirectory, "/")
  activeDirectory
}

.ctmaPRawFileType <- function(file) {
  ext <- tolower(sub(".*\\.", "", basename(file)))
  if (!grepl(".", basename(file), fixed=TRUE)) ext <- ""
  if (ext == "rds") "rds" else if (ext == "csv") "csv" else "table"
}

.ctmaPRawReadFile <- function(file) {
  if (!file.exists(file))
    stop("primaryRawData file not found: ", file, call.=FALSE)
  d <- switch(.ctmaPRawFileType(file),
    rds = readRDS(file),
    csv = utils::read.csv(file, check.names=FALSE, stringsAsFactors=FALSE),
    table = utils::read.table(file, header=TRUE, check.names=FALSE,
                              stringsAsFactors=FALSE))
  if (is.matrix(d)) d <- as.data.frame(d, stringsAsFactors=FALSE)
  if (!is.data.frame(d) || !ncol(d) || is.null(colnames(d)) ||
      anyNA(colnames(d)) || any(!nzchar(colnames(d))))
    stop("primaryRawData must contain a data frame or matrix with column names.",
         call.=FALSE)
  dup <- unique(colnames(d)[duplicated(colnames(d))])
  if (length(dup))
    stop("primaryRawData contains duplicated column names: ",
         paste(dup, collapse=", "), call.=FALSE)
  d
}

# Reads the primary raw data (CoTiMA wide format: <variable>_T<k>, optional
# dT<k>, optional id and time-independent predictors) and computes all moments
# needed for missingness-pattern synthesis. The original values never leave
# this function; only aggregate moments are returned.
.ctmaPRawPrepareRawData <- function(primaryRawData, activeDirectory, missingValues,
                                    includeTIPreds, binaries, delta_t) {
  d <- .ctmaPRawReadFile(paste0(activeDirectory, primaryRawData))
  nm <- colnames(d)

  tv <- grep("^.+_T[0-9]+$", nm, value=TRUE)
  if (!length(tv))
    stop("primaryRawData must contain time-varying variables named ",
         "<variable>_T<k>, e.g. V1_T0, V2_T0, V1_T1, V2_T1.", call.=FALSE)
  base <- sub("_T[0-9]+$", "", tv)
  wave <- as.integer(sub("^.+_T", "", tv))
  vars <- unique(base)
  waves <- sort(unique(wave))
  if (!identical(waves, seq.int(0L, max(waves))))
    stop("Time points in primaryRawData must be numbered T0, T1, ... without gaps.",
         call.=FALSE)
  tvNames <- unlist(lapply(waves, function(k) paste0(vars, "_T", k)))
  if (!all(tvNames %in% tv))
    stop("primaryRawData must contain every variable at every time point; missing: ",
         paste(setdiff(tvNames, tv), collapse=", "), call.=FALSE)
  Tpoints <- length(waves); n.var <- length(vars)

  dTNames <- grep("^dT[0-9]+$", nm, value=TRUE)
  if (is.null(delta_t) && length(dTNames)) {
    expected <- paste0("dT", seq_len(Tpoints - 1L))
    if (!all(expected %in% dTNames))
      stop("primaryRawData must contain the interval columns ",
           paste(expected, collapse=", "), ".", call.=FALSE)
    dTvalues <- as.matrix(d[, expected, drop=FALSE])
    if (!is.null(missingValues)) dTvalues[dTvalues %in% missingValues] <- NA
    delta_t <- unname(colMeans(dTvalues, na.rm=TRUE))
  }
  if (!is.null(delta_t)) {
    if (!is.numeric(delta_t) || length(delta_t) != Tpoints - 1L ||
        any(!is.finite(delta_t)) || any(delta_t <= 0))
      stop("delta_t must contain ", Tpoints - 1L, " positive time interval(s).",
           call.=FALSE)
  }

  if (!is.null(includeTIPreds)) {
    if (!is.character(includeTIPreds) || anyNA(includeTIPreds) ||
        anyDuplicated(includeTIPreds))
      stop("includeTIPreds must be a character vector of column names.", call.=FALSE)
    absent <- setdiff(includeTIPreds, nm)
    if (length(absent))
      stop("Time-independent predictor(s) not found in primaryRawData: ",
           paste(absent, collapse=", "), call.=FALSE)
    clash <- intersect(includeTIPreds, c(tv, dTNames, "id"))
    if (length(clash))
      stop("includeTIPreds must not name time-varying, dT or id columns: ",
           paste(clash, collapse=", "), call.=FALSE)
  }
  tiNames <- as.character(includeTIPreds)

  columnNames <- c(tvNames, tiNames)
  X <- d[, columnNames, drop=FALSE]
  nonNumeric <- columnNames[!vapply(X, is.numeric, logical(1))]
  if (length(nonNumeric))
    stop("Synthesized columns must be numeric; recode: ",
         paste(nonNumeric, collapse=", "), call.=FALSE)
  X <- as.matrix(X)
  if (!is.null(missingValues)) X[X %in% missingValues] <- NA
  X[!is.finite(X)] <- NA
  keep <- rowSums(!is.na(X[, tvNames, drop=FALSE])) > 0
  X <- X[keep, , drop=FALSE]
  if (!nrow(X)) stop("primaryRawData contains no observed time-varying values.",
                     call.=FALSE)

  if (is.null(binaries)) binaries <- 0
  if (!is.numeric(binaries) || !length(binaries) || anyNA(binaries) ||
      any(!binaries %in% c(0, 1)) || n.var %% length(binaries) != 0)
    stop("binaries must be a 0/1 family vector whose length divides the number ",
         "of time-varying variables (", n.var, ").", call.=FALSE)
  tiBinary <- vapply(tiNames, function(v) {
    x <- X[, v]; x <- x[!is.na(x)]
    length(x) > 0L && all(x %in% c(0, 1))
  }, logical(1))
  fam <- c(rep(binaries, length.out=length(tvNames)), as.numeric(tiBinary))

  observed <- !is.na(X)
  key <- apply(observed, 1L, function(r) paste(as.integer(r), collapse=""))
  groups <- split(seq_len(nrow(X)), factor(key, levels=unique(key)))
  summaries <- lapply(groups, function(rows) {
    cols <- which(observed[rows[1L], ])
    Y <- X[rows, cols, drop=FALSE]
    S <- if (length(rows) > 1L) stats::cov(Y) else matrix(0, length(cols), length(cols))
    list(N=length(rows), columns=cols, mean=unname(colMeans(Y)), covariance=unname(S))
  })
  names(summaries) <- NULL
  N <- crossprod(1 * observed)
  R <- suppressWarnings(stats::cor(X, use="pairwise.complete.obs"))
  R[N < 2] <- NA
  diag(R)[is.finite(diag(R))] <- 1
  dimnames(N) <- dimnames(R) <- list(columnNames, columnNames)

  list(correlation=R, N=N, binaries=fam, patternSummaries=summaries,
       columnNames=columnNames,
       layout=list(tvNames=tvNames, vars=vars, n.var=n.var, Tpoints=Tpoints,
                   tiNames=tiNames, delta_t=delta_t,
                   columnOrder=seq_along(columnNames)))
}

# Layout of data synthesized from supplied moments (no primary raw data).
# If all columns of empCovMat are named <variable>_T<k>, the names define the
# variable/wave assignment and the synthesized columns are reordered wave-major
# accordingly. Without such names, columns are assumed to be wave-major
# (V1_T0, V2_T0, ..., V1_T1, ...), as in ctmaInit. Partly recognizable or
# inconsistent names are rejected rather than silently reinterpreted.
.ctmaPRawMomentLayout <- function(empCovMat, delta_t, needTime) {
  p <- ncol(empCovMat)
  cn <- colnames(empCovMat)
  if (!is.null(cn) && anyDuplicated(cn))
    stop("empCovMat contains duplicated column names.", call.=FALSE)
  named <- !is.null(cn) && all(grepl("^.+_T[0-9]+$", cn))
  if (!is.null(cn) && !named && any(grepl("^.+_T[0-9]+$", cn)))
    stop("Either all or none of the empCovMat column names must follow the ",
         "<variable>_T<k> convention.", call.=FALSE)
  if (needTime && is.null(delta_t))
    stop("Without primaryRawData, supply delta_t (the time intervals between ",
         "measurement occasions) for exportFormat = \"long\" or when time points ",
         "or time intervals are requested.", call.=FALSE)
  if (!is.null(delta_t) && (!is.numeric(delta_t) || !length(delta_t) ||
                            any(!is.finite(delta_t)) || any(delta_t <= 0)))
    stop("delta_t must contain positive time intervals.", call.=FALSE)

  if (named) {
    base <- sub("_T[0-9]+$", "", cn)
    wave <- as.integer(sub("^.+_T", "", cn))
    vars <- unique(base)
    waves <- sort(unique(wave))
    Tpoints <- length(waves); n.var <- length(vars)
    tvNames <- unlist(lapply(waves, function(k) paste0(vars, "_T", k)))
    if (!identical(waves, seq.int(0L, max(waves))) || n.var * Tpoints != p ||
        !setequal(tvNames, cn))
      stop("empCovMat column names must contain every variable at every time ",
           "point T0, T1, ... without gaps.", call.=FALSE)
    if (!is.null(delta_t) && length(delta_t) != Tpoints - 1L)
      stop("delta_t must contain ", Tpoints - 1L, " interval(s) for the ",
           Tpoints, " time points named in empCovMat.", call.=FALSE)
    return(list(tvNames=tvNames, vars=vars, n.var=n.var, Tpoints=Tpoints,
                tiNames=character(0), delta_t=delta_t,
                columnOrder=match(tvNames, cn)))
  }
  if (is.null(delta_t)) {
    tvNames <- if (is.null(cn)) paste0("V", seq_len(p)) else cn
    return(list(tvNames=tvNames, vars=NULL, n.var=NULL, Tpoints=NULL,
                tiNames=character(0), delta_t=NULL, columnOrder=seq_len(p)))
  }
  Tpoints <- length(delta_t) + 1L
  if (p %% Tpoints != 0)
    stop("The number of variables (", p, ") must be a multiple of the number ",
         "of time points (", Tpoints, ").", call.=FALSE)
  n.var <- p / Tpoints
  vars <- paste0("V", seq_len(n.var))
  tvNames <- unlist(lapply(seq_len(Tpoints) - 1L, function(k) paste0(vars, "_T", k)))
  list(tvNames=tvNames, vars=vars, n.var=n.var, Tpoints=Tpoints,
       tiNames=character(0), delta_t=delta_t, columnOrder=seq_len(p))
}

# Builds the export data set. Wide: time-varying variables, TI predictors,
# then T0..Tk and dT1..dTk (last). When time columns are requested, waves
# missing entirely for a case are skipped, as in ctmaInit, so that the time
# columns describe the observed occasions. Long: id, time, [dT], variables,
# TI predictors (one row per observed occasion), as required by ctsem.
.ctmaPRawExportData <- function(data, layout, exportFormat, includeTimePoints,
                                includeTimeIntervals) {
  X <- as.matrix(data)[, layout$columnOrder, drop=FALSE]
  colnames(X) <- c(layout$tvNames, layout$tiNames)
  tvNames <- layout$tvNames; tiNames <- layout$tiNames
  .ctmaPRawCheckExportNames(layout, exportFormat, includeTimePoints,
                            includeTimeIntervals)
  keep <- rowSums(!is.na(X[, tvNames, drop=FALSE])) > 0
  X <- X[keep, , drop=FALSE]
  n <- nrow(X)
  ids <- seq_len(n)

  addTime <- isTRUE(includeTimePoints) || isTRUE(includeTimeIntervals)
  if (exportFormat == "wide" && !addTime) return(as.data.frame(X))

  Tpoints <- layout$Tpoints; n.var <- layout$n.var
  if (is.null(layout$delta_t))
    stop("Time intervals are unknown. Supply delta_t or dT columns in primaryRawData.",
         call.=FALSE)
  times <- c(0, cumsum(layout$delta_t))
  waveCols <- lapply(seq_len(Tpoints), function(k)
    tvNames[((k - 1L) * n.var + 1L):(k * n.var)])
  observedWave <- vapply(waveCols, function(cols)
    rowSums(!is.na(X[, cols, drop=FALSE])) > 0, logical(n))
  if (n == 1L) observedWave <- matrix(observedWave, nrow=1L)

  if (exportFormat == "wide") {
    tv <- matrix(NA_real_, n, length(tvNames), dimnames=list(NULL, tvNames))
    Tm <- matrix(NA_real_, n, Tpoints, dimnames=list(NULL, paste0("T", seq_len(Tpoints) - 1L)))
    for (i in seq_len(n)) {
      w <- which(observedWave[i, ])
      for (s in seq_along(w)) {
        tv[i, waveCols[[s]]] <- X[i, waveCols[[w[s]]]]
        Tm[i, s] <- times[w[s]]
      }
    }
    out <- cbind(tv, X[, tiNames, drop=FALSE])
    if (isTRUE(includeTimePoints)) out <- cbind(out, Tm)
    if (isTRUE(includeTimeIntervals)) {
      dTm <- Tm[, -1L, drop=FALSE] - Tm[, -Tpoints, drop=FALSE]
      colnames(dTm) <- paste0("dT", seq_len(Tpoints - 1L))
      out <- cbind(out, dTm)
    }
    return(as.data.frame(out))
  }

  rows <- which(observedWave, arr.ind=TRUE)
  rows <- rows[order(rows[, 1L], rows[, 2L]), , drop=FALSE]
  person <- rows[, 1L]; wave <- rows[, 2L]
  vals <- t(vapply(seq_along(person), function(j)
    X[person[j], waveCols[[wave[j]]]], numeric(n.var)))
  if (n.var == 1L && nrow(vals) == 1L && ncol(vals) != 1L) vals <- t(vals)
  vals <- matrix(vals, ncol=n.var, dimnames=list(NULL, layout$vars))
  out <- data.frame(id=ids[person], time=times[wave])
  if (isTRUE(includeTimeIntervals)) {
    first <- !duplicated(person)
    out$dT <- c(0, diff(out$time))
    out$dT[first] <- 0  # first occasion of each person, as in ctsem long data
  }
  out <- cbind(out, vals, X[person, tiNames, drop=FALSE])
  rownames(out) <- NULL
  out
}

# Rejects exports whose column names would be ambiguous.
.ctmaPRawCheckExportNames <- function(layout, exportFormat, includeTimePoints,
                                      includeTimeIntervals) {
  if (exportFormat == "long") {
    if (is.null(layout$vars)) return(invisible(TRUE))
    reserved <- c("id", "time", if (isTRUE(includeTimeIntervals)) "dT")
    outNames <- c(reserved, layout$vars, layout$tiNames)
  } else {
    Tpoints <- layout$Tpoints
    timeNames <- c(
      if (isTRUE(includeTimePoints) && !is.null(Tpoints)) paste0("T", seq_len(Tpoints) - 1L),
      if (isTRUE(includeTimeIntervals) && !is.null(Tpoints)) paste0("dT", seq_len(Tpoints - 1L)))
    outNames <- c(layout$tvNames, layout$tiNames, timeNames)
  }
  dup <- unique(outNames[duplicated(outNames)])
  if (length(dup))
    stop("The export would contain duplicated column names (", paste(dup, collapse=", "),
         "). Rename the variable(s) or predictor(s); id, time, dT, T<k> and dT<k> ",
         "are reserved for the exported time and id columns.", call.=FALSE)
  invisible(TRUE)
}

.ctmaPRawSamePath <- function(a, b) {
  na <- normalizePath(a, mustWork=FALSE); nb <- normalizePath(b, mustWork=FALSE)
  if (identical(na, nb)) return(TRUE)
  if (file.exists(a) && file.exists(b)) {
    ia <- file.info(a, extra_cols=FALSE); ib <- file.info(b, extra_cols=FALSE)
    # same file reached through different spellings (e.g. case-insensitive file systems)
    if (identical(tolower(na), tolower(nb)) && ia$size == ib$size &&
        identical(ia$mtime, ib$mtime)) return(TRUE)
  }
  FALSE
}

.ctmaPRawWriteExport <- function(data, file, protect=NULL) {
  dir <- dirname(file)
  if (!dir.exists(dir))
    stop("Export directory does not exist: ", dir, call.=FALSE)
  if (!is.null(protect) && .ctmaPRawSamePath(file, protect))
    stop("export must not name the primaryRawData file; the original data ",
         "would be overwritten.", call.=FALSE)
  if (file.exists(file))
    message("Overwriting existing file ", file)
  switch(.ctmaPRawFileType(file),
    rds = saveRDS(data, file),
    csv = utils::write.csv(data, file, row.names=FALSE),
    table = utils::write.table(data, file, row.names=FALSE, quote=FALSE))
  file
}
