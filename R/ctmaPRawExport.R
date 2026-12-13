# Internal helpers for ctmaPRaw: primary raw data input and export of
# synthesized data (wide or long format).

# An interval of 0.001 marks a missing (later) time point; 0 cannot be used.
.ctmaPRawMissingInterval <- 0.001
.ctmaPRawIsMissingInterval <- function(x)
  !is.na(x) & abs(x - .ctmaPRawMissingInterval) < 1e-10
# 1-based wave indices (2 = T1, ...) whose preceding interval in delta_t is 0.001
.ctmaPRawMissingWaves <- function(delta_t)
  if (is.null(delta_t)) integer(0) else which(.ctmaPRawIsMissingInterval(delta_t)) + 1L

# Most frequent value of an integer interval; ties go to the value closest to
# the mean (then the smaller value). NA if no interval is observed.
.ctmaPRawIntegerMode <- function(x, meanValue) {
  x <- x[!is.na(x)]
  if (!length(x)) return(if (is.finite(meanValue)) meanValue else NA_real_)
  tab <- table(x)
  cand <- as.numeric(names(tab)[tab == max(tab)])
  cand <- cand[order(abs(cand - meanValue), cand)]
  cand[1L]
}

# Rounds synthesized values of integer-valued source columns to integers.
# Rounding is controlled within each missingness pattern: values are floored
# and the largest fractional parts are rounded up until the pattern sum is
# restored, so pattern means remain unchanged and each value moves by < 1.
.ctmaPRawRoundIntegers <- function(data, columns) {
  X <- as.matrix(data)
  before <- X
  key <- apply(!is.na(X), 1L, function(r) paste(as.integer(r), collapse=""))
  for (v in columns) {
    for (rows in split(seq_len(nrow(X)), key)) {
      x <- X[rows, v]
      if (all(is.na(x))) next
      fl <- floor(x + 1e-9)
      up <- round(sum(x) - sum(fl))
      if (up > 0) {
        frac <- x - fl
        fl[order(-frac)[seq_len(min(up, length(x)))]] <-
          fl[order(-frac)[seq_len(min(up, length(x)))]] + 1
      }
      X[rows, v] <- fl
    }
  }
  covB <- suppressWarnings(stats::cov(before, use="pairwise.complete.obs"))
  covA <- suppressWarnings(stats::cov(X, use="pairwise.complete.obs"))
  diagnostics <- data.frame(column=columns,
    mean_change=vapply(columns, function(v)
      mean(X[, v], na.rm=TRUE) - mean(before[, v], na.rm=TRUE), numeric(1)),
    variance_before=diag(covB)[columns], variance_after=diag(covA)[columns],
    max_abs_covariance_change=vapply(columns, function(v)
      max(abs((covA - covB)[v, setdiff(colnames(X), v)]), 0, na.rm=TRUE), numeric(1)),
    max_abs_correlation_change=vapply(columns, function(v) {
      d <- suppressWarnings(stats::cov2cor(covA) - stats::cov2cor(covB))[v, ]
      max(abs(d[setdiff(colnames(X), v)]), 0, na.rm=TRUE) }, numeric(1)),
    row.names=NULL)
  data[] <- as.data.frame(X)
  list(data=data, diagnostics=diagnostics)
}

# Symmetric matrix square root and pseudo-inverse square root.
.ctmaPRawSqrtm <- function(S, inverse=FALSE, tol=1e-10) {
  e <- eigen((S + t(S)) / 2, symmetric=TRUE)
  v <- e$values
  keep <- v > tol * max(1, max(abs(v)))
  d <- numeric(length(v))
  d[keep] <- if (inverse) 1 / sqrt(v[keep]) else sqrt(v[keep])
  e$vectors %*% (d * t(e$vectors))
}

# Re-imposes exact moments on block Y (rows = cases) for the columns in `free`,
# keeping the other (fixed, e.g. binary or constant) columns unchanged.
# Target: mean mu and covariance S of the full block.
.ctmaPRawRematch <- function(Y, free, mu, S) {
  fixed <- setdiff(seq_len(ncol(Y)), free)
  n <- nrow(Y)
  F <- cbind(1, Y[, fixed, drop=FALSE])
  Fc <- sweep(Y[, fixed, drop=FALSE], 2, colMeans(Y[, fixed, drop=FALSE]))
  # residual of the free columns on (1, fixed columns)
  E <- Y[, free, drop=FALSE] - F %*% (MASS::ginv(F) %*% Y[, free, drop=FALSE])
  Sff <- S[fixed, fixed, drop=FALSE]; Sfc <- S[fixed, free, drop=FALSE]
  B <- if (length(fixed)) MASS::ginv(Sff) %*% Sfc else matrix(0, 0, length(free))
  target <- S[free, free, drop=FALSE] - t(Sfc) %*% B
  current <- crossprod(E) / (n - 1)
  E <- E %*% .ctmaPRawSqrtm(current, inverse=TRUE) %*% .ctmaPRawSqrtm(target)
  Y[, free] <- sweep(Fc %*% B + E, 2, mu[free], "+")
  Y
}

# Keeps synthesized values of continuous columns within the observed range of
# the original data. Within each missingness pattern, values outside the range
# are clipped and the pattern moments are restored exactly; this is repeated
# until all values lie within the range (or maxIter is reached, after which the
# values are clipped and the remaining moment deviations are reported).
.ctmaPRawKeepRange <- function(data, ranges, columns, maxIter=200L, tol=1e-9) {
  X <- as.matrix(data)
  key <- apply(!is.na(X), 1L, function(r) paste(as.integer(r), collapse=""))
  audit <- list()
  for (rows in split(seq_len(nrow(X)), key)) {
    obs <- which(!is.na(X[rows[1L], ]))
    cols <- intersect(columns, colnames(X)[obs])
    if (!length(cols) || length(rows) < 3L) next
    Y <- X[rows, obs, drop=FALSE]
    lo <- ranges[colnames(Y), "min"]; hi <- ranges[colnames(Y), "max"]
    lo[!colnames(Y) %in% cols] <- -Inf; hi[!colnames(Y) %in% cols] <- Inf
    free <- which(colnames(Y) %in% cols & apply(Y, 2, stats::var) > 0)
    outside <- function(Y) sum(sweep(Y, 2, lo - tol, "<") | sweep(Y, 2, hi + tol, ">"))
    initial <- outside(Y)
    if (!initial || !length(free)) next
    mu <- colMeans(Y); S <- stats::cov(Y)
    clip <- function(Y) pmin(pmax(Y, rep(lo, each=nrow(Y))), rep(hi, each=nrow(Y)))
    iter <- 0L
    while (outside(Y) > 0L && iter < maxIter) {
      iter <- iter + 1L
      Y <- .ctmaPRawRematch(clip(Y), free, mu, S)
    }
    converged <- outside(Y) == 0L
    Y <- clip(Y)  # after convergence this only removes rounding noise (< tol)
    X[rows, obs] <- Y
    audit[[length(audit) + 1L]] <- data.frame(
      pattern=paste(colnames(Y), collapse=";"), N=length(rows),
      values_outside_before=initial, iterations=iter, converged=converged,
      max_mean_error=max(abs(colMeans(Y) - mu)),
      max_covariance_error=max(abs(stats::cov(Y) - S)))
  }
  data[] <- as.data.frame(X)
  list(data=data, audit=if (length(audit)) do.call(rbind, audit) else NULL)
}

# CoTiMA-style console note (standard CoTiMA frame via .ctma_print_message)
.ctmaPRawNote <- function(text) {
  if (exists(".ctma_print_message", mode="function"))
    .ctma_print_message(text, prefix="Note: ") else message("Note: ", text)
}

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
# needed for legacy missingness-pattern synthesis. The joint path instead
# returns cleaned analysis values to the private empirical-calibration engine.
.ctmaPRawPrepareRawData <- function(primaryRawData, activeDirectory, missingIn,
                                    includeTIPreds, binaries, delta_t,
                                    keepIntegerTime=TRUE, joint=FALSE) {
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
  dTmissing <- NULL
  integerTime <- NULL
  if (length(dTNames) && Tpoints > 1L) {
    expected <- paste0("dT", seq_len(Tpoints - 1L))
    if (!all(expected %in% dTNames))
      stop("primaryRawData must contain the interval columns ",
           paste(expected, collapse=", "), ".", call.=FALSE)
    dTvalues <- as.matrix(d[, expected, drop=FALSE])
    dTvalues[dTvalues %in% missingIn] <- NA
    # an interval of 0.001 marks a missing time point (ctsem/CoTiMA convention)
    dTmissing <- .ctmaPRawIsMissingInterval(dTvalues)
    dTvalues[dTmissing] <- NA
    if (is.null(delta_t)) {
      delta_t <- unname(colMeans(dTvalues, na.rm=TRUE))
      observedDT <- dTvalues[!is.na(dTvalues)]
      if (isTRUE(keepIntegerTime) && length(observedDT) &&
          all(abs(observedDT - round(observedDT)) < 1e-8)) {
        meanDelta_t <- delta_t
        delta_t <- vapply(seq_len(ncol(dTvalues)), function(k)
          .ctmaPRawIntegerMode(dTvalues[, k], delta_t[k]), numeric(1))
        integerTime <- data.frame(interval=paste0("dT", seq_along(delta_t)),
                                  mean=meanDelta_t, used=delta_t)
      }
      # an interval missing for every case marks a time point missing for all
      delta_t[!is.finite(delta_t)] <- .ctmaPRawMissingInterval
    }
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
  # Text readers infer logical type for a column containing only NA.
  for (v in columnNames) if (is.logical(X[[v]]) && all(is.na(X[[v]])))
    X[[v]] <- as.numeric(X[[v]])
  nonNumeric <- columnNames[!vapply(X, is.numeric, logical(1))]
  if (length(nonNumeric))
    stop("Synthesized columns must be numeric; recode: ",
         paste(nonNumeric, collapse=", "), call.=FALSE)
  X <- as.matrix(X)
  X[X %in% missingIn] <- NA
  X[!is.finite(X)] <- NA
  if (joint) rawObservedBeforeTime <- sum(!is.na(X))
  # time point k is missing for cases whose interval dT<k> is 0.001 ...
  if (!is.null(dTmissing)) for (k in seq_len(Tpoints - 1L))
    X[which(dTmissing[, k]), paste0(vars, "_T", k)] <- NA
  # ... and for all cases if delta_t[k] is 0.001
  for (k in .ctmaPRawMissingWaves(delta_t)) X[, paste0(vars, "_T", k - 1L)] <- NA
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

  if (joint) return(list(data=X, binaries=fam, columnNames=columnNames,
    integerTime=integerTime, timeMaskedCells=rawObservedBeforeTime-sum(!is.na(X)),
    layout=list(tvNames=tvNames, vars=vars, n.var=n.var, Tpoints=Tpoints,
      tiNames=tiNames, delta_t=delta_t, columnOrder=seq_along(columnNames))))

  observed <- !is.na(X)
  key <- apply(observed, 1L, function(r) paste(as.integer(r), collapse=""))
  groups <- split(seq_len(nrow(X)), factor(key, levels=unique(key)))
  summaries <- lapply(groups, function(rows) {
    cols <- which(observed[rows[1L], ])
    Y <- X[rows, cols, drop=FALSE]
    S <- if (length(rows) > 1L && length(cols)) stats::cov(Y) else matrix(0, length(cols), length(cols))
    list(N=length(rows), columns=cols, mean=unname(colMeans(Y)), covariance=unname(S))
  })
  names(summaries) <- NULL
  N <- crossprod(1 * observed)
  R <- suppressWarnings(stats::cor(X, use="pairwise.complete.obs"))
  R[N < 2] <- NA
  diag(R)[is.finite(diag(R))] <- 1
  dimnames(N) <- dimnames(R) <- list(columnNames, columnNames)

  integerColumns <- columnNames[fam == 0 & vapply(columnNames, function(v) {
    x <- X[, v]; x <- x[!is.na(x)]
    length(x) > 0L && all(abs(x - round(x)) < 1e-8)
  }, logical(1))]

  ranges <- t(vapply(columnNames, function(v)
    suppressWarnings(range(X[, v], na.rm=TRUE)), numeric(2)))
  colnames(ranges) <- c("min", "max")

  list(correlation=R, N=N, binaries=fam, patternSummaries=summaries,
       columnNames=columnNames, integerColumns=integerColumns, ranges=ranges,
       integerTime=integerTime,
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
# then T0..Tk and dT1..dTk (last), on a fixed wave grid. Missing waves
# are never shifted into earlier columns. Long: id, time, [dT], variables,
# TI predictors (one row per observed occasion), as required by ctsem.
.ctmaPRawExportData <- function(data, layout, exportFormat, includeTimePoints,
                                includeTimeIntervals) {
  X <- as.matrix(data)[, layout$columnOrder, drop=FALSE]
  colnames(X) <- c(layout$tvNames, layout$tiNames)
  tvNames <- layout$tvNames; tiNames <- layout$tiNames
  .ctmaPRawCheckExportNames(layout, exportFormat, includeTimePoints,
                            includeTimeIntervals)
  # time points announced as missing by an interval of 0.001 are exported as missing
  for (k in .ctmaPRawMissingWaves(layout$delta_t))
    X[, tvNames[((k - 1L) * layout$n.var + 1L):(k * layout$n.var)]] <- NA
  n <- nrow(X)
  ids <- seq_len(n)

  addTime <- isTRUE(includeTimePoints) || isTRUE(includeTimeIntervals)
  if (exportFormat == "wide" && !addTime) return(as.data.frame(X))

  Tpoints <- layout$Tpoints; n.var <- layout$n.var
  if (is.null(layout$delta_t) && Tpoints>1L)
    stop("Time intervals are unknown. Supply delta_t or dT columns in primaryRawData.",
         call.=FALSE)
  times <- c(0, cumsum(layout$delta_t))
  waveCols <- lapply(seq_len(Tpoints), function(k)
    tvNames[((k - 1L) * n.var + 1L):(k * n.var)])
  observedWave <- vapply(waveCols, function(cols)
    rowSums(!is.na(X[, cols, drop=FALSE])) > 0, logical(n))
  if (n == 1L) observedWave <- matrix(observedWave, nrow=1L)

  if (exportFormat == "wide") {
    # Fixed wave grid: missing T0/T1 must never relabel T2 as an earlier wave.
    # Times describe the common schedule; dT contains adjacent scheduled gaps.
    out <- as.data.frame(X)
    if (isTRUE(includeTimePoints)) for (k in seq_len(Tpoints))
      out[[paste0("T", k-1L)]] <- rep(times[k], n)
    if (isTRUE(includeTimeIntervals) && Tpoints>1L) for (k in seq_len(Tpoints-1L))
      out[[paste0("dT", k)]] <- rep(layout$delta_t[k], n)
    return(out)
  }
  if (any(rowSums(observedWave)==0L))
    stop("Long export cannot represent persons with no observed time-varying values. Use wide export or include an observed presence indicator; no persons were removed from the synthesized data.", call.=FALSE)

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

.ctmaPRawCheckMissing <- function(missingIn, missingOut) {
  if (is.null(missingIn)) missingIn <- NA
  if (!is.atomic(missingIn) || !length(missingIn) ||
      !(is.numeric(missingIn) || all(is.na(missingIn))))
    stop("missingIn must be NA or a numeric vector of missing-value codes, e.g. c(-99, -999).",
         call.=FALSE)
  if (is.null(missingOut) || !is.atomic(missingOut) || length(missingOut) != 1L ||
      !(is.numeric(missingOut) || is.na(missingOut)))
    stop("missingOut must be NA or a single numeric missing-value code, e.g. -99.",
         call.=FALSE)
  list(missingIn=missingIn, missingOut=missingOut)
}

.ctmaPRawWriteExport <- function(data, file, protect=NULL, missingOut=NA) {
  dir <- dirname(file)
  if (!dir.exists(dir))
    stop("Export directory does not exist: ", dir, call.=FALSE)
  if (!is.null(protect) && .ctmaPRawSamePath(file, protect))
    stop("export must not name the primaryRawData file; the original data ",
         "would be overwritten.", call.=FALSE)
  if (!is.na(missingOut)) {
    values <- as.matrix(data)
    if (any(!is.na(values) & values == missingOut))
      stop("missingOut = ", missingOut, " also occurs as a valid value in the ",
           "synthesized data; choose a different missing-value code.", call.=FALSE)
    data[is.na(data)] <- missingOut
  }
  if (file.exists(file))
    message("Overwriting existing file ", file)
  switch(.ctmaPRawFileType(file),
    rds = saveRDS(data, file),
    csv = utils::write.csv(data, file, row.names=FALSE),
    table = utils::write.table(data, file, row.names=FALSE, quote=FALSE))
  file
}
