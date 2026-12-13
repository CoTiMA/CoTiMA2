#' ctmaPRaw
#'
#' @description Synthesizes pseudo raw data from empirical moments, with optional binary outcomes and aggregate missingness-pattern summaries.
#'
#' @param empCovMat empirical primary study covariance matrix
#' @param empNMat matrix of (possibly pairwise) N
#' @param empN N (in case of listwise N)
#' @param studyNumber internal number
#' @param empMeanVector vector of means for all variables, usually 0
#' @param empVarVector vector of variances for all variables, usually 1
#'
#' @param binaries Optional family vector: 0 for continuous and 1 for binary.
#' @param matrixType For mixed synthesis, whether empCovMat is a covariance or
#'   correlation matrix. Pattern synthesis requires "correlation".
#' @param seed Optional local random seed for mixed synthesis.
#' @param timeout Positive integer solver timeout in seconds per group.
#' @param maxBinary Maximum varying binary columns per group (default 8, at most 12).
#' @param tolerance Positive numerical tolerance for moment verification.
#' @param countTolerance Tolerance for integer binary counts (positive and below 0.1).
#' @param patternSummaries Optional list of aggregate missingness-pattern summaries.
#'   Each entry contains N, columns (unique integer column indices), mean, and
#'   covariance (sample covariance in the order of columns).
#' @param minGroupN Minimum pattern size to synthesize (integer at least 3).
#' @param activeDirectory Directory from which primaryRawData is read and to which
#'   export is written. ctmaInit passes its own activeDirectory. Required when
#'   primaryRawData or export is used; a trailing "/" is added if missing.
#' @param primaryRawData Optional file name (in activeDirectory) of an original raw
#'   data set (.rds, .csv, or a whitespace-delimited table with header). Only for
#'   direct calls. Time-varying variables must be named <variable>_T<k> (e.g. V1_T0,
#'   V2_T0, V1_T1, ...); optional columns dT1, dT2, ... and id. All moments are
#'   computed locally from this file and the data are synthesized by missingness
#'   pattern; empCovMat, empNMat, empN, empMeanVector, empVarVector and
#'   patternSummaries must then be omitted.
#' @param missingIn Value(s) coding missing data in primaryRawData (default NA;
#'   e.g. c(-99, -999)). Applied to time-varying variables, TI predictors and dT columns.
#' @param missingOut Code written for missing values in the exported file (default NA,
#'   e.g. -99). Must not occur among the synthesized values.
#' @param includeTIPreds Optional character vector naming time-independent predictors
#'   in primaryRawData (e.g. c("age", "sex")). They are synthesized jointly with the
#'   time-varying variables; 0/1 predictors are synthesized as binary.
#' @param delta_t Optional time intervals between measurement occasions. Taken from
#'   the mean dT columns of primaryRawData when omitted. Needed without
#'   primaryRawData for exportFormat = "long" or time columns.
#' @param export NULL (default, no export) or a file name; the synthesized data are
#'   written to activeDirectory (.rds via saveRDS, .csv via write.csv, otherwise
#'   write.table).
#' @param exportFormat "wide" (default) or "long". Wide: time-varying variables, TI
#'   predictors, then optional T0, T1, ... and dT1, dT2, ... as the last columns.
#'   Long (ctsem format): id, time, optional dT, variables, TI predictors.
#' @param includeTimePoints Add time points T0, T1, ... to a wide export.
#' @param keepIntegerVariables With primaryRawData, synthesize variables that have
#'   only integer values (e.g. age, Likert items) with integer values (default TRUE).
#'   Controlled rounding keeps the means per missingness pattern; variances and
#'   covariances change slightly (reported in integerRounding).
#' @param keepRangeOfVariables With primaryRawData, keep synthesized values of
#'   continuous variables within the range observed in primaryRawData (default
#'   TRUE). Per missingness pattern, values are clipped and the moments restored,
#'   iteratively; if this does not converge, values are clipped and remaining
#'   moment deviations are reported in rangeAudit.
#' @param keepIntegerTime With primaryRawData, use the most frequent value of each
#'   dT column instead of its mean when all intervals are integers (default TRUE).
#' @param includeTimeIntervals Add time intervals dT1, dT2, ... to a wide export
#'   (and a dT column to a long export). Both require export; otherwise a warning
#'   is issued and they are ignored.
#' @details
#' With binaries NULL or all zero and no patternSummaries, the historical Gaussian
#' algorithm and return values are unchanged; new mixed-synthesis controls are ignored.
#' A family vector is repeated across columns and must divide their number:
#' binaries = c(0, 1) describes C1, B1, C2, B2, ...; it is not a vector of indices.
#' Mixed listwise input requires full-precision means and sample covariances from the
#' same sample (denominator N - 1), with binary values coded 0/1. Correlation input
#' also requires sample variances for every column when any column is continuous.
#' Correlations are observed Pearson correlations (including point-biserial and
#' phi correlations), not latent polychoric or tetrachoric correlations.
#' Binary prevalences must be strictly between zero and one for listwise synthesis.
#' Counts must be integral and jointly feasible. One or two binary columns use a
#' direct solution; three or more require the optional lpSolve package. The method
#' matches moments, not the original distribution or individual observations.
#' Matching these moments does not generally preserve binary-model likelihoods
#' or fitted parameters. In particular, replacing a skewed continuous predictor
#' by synthesized values can substantially change logistic regression estimates.
#' Binary-model analyses require additional distributional assumptions and
#' sensitivity checks; equality of Gaussian fits does not extend automatically
#' to binary fits.
#' 
#' Pairwise correlations and sample sizes alone do not identify the required
#' moments. Supply patternSummaries and the original pairwise correlation matrix in
#' empCovMat, matrixType = "correlation", and pairwise counts in empNMat. Global
#' empN, empMeanVector and empVarVector must be omitted. Pattern totals must reproduce
#' empNMat. Within-pattern constant columns are supported. Small or unsuccessful
#' patterns are omitted, never replenished. Thus synthesized pairwise N cannot
#' exceed its target, but correlations can change after omissions. All omitted
#' patterns are recorded in audit; if none can be synthesized the call fails
#' with a ctma_synthesis_error carrying the audit.
#'
#' An explicit seed is local and restores the caller's RNG state. With seed NULL,
#' random draws advance the caller's RNG as usual. The mixed algorithms normalize
#' continuous variances internally to avoid rank decisions depending on units.
#' This is an explicit synthesis API; ctmaInit's automatic covariance-input route
#' retains its historical Gaussian behavior. For mixed analyses, synthesize first
#' and supply the resulting data through the raw-data workflow.
#'
#' In the legacy moment routes, no original rows or identifiers are copied; analysis variables are synthesized
#' from aggregate moments. Binary and constant values necessarily coincide with
#' original values, and moment synthesis is no formal privacy guarantee. Time points and intervals are
#' study-level values (one interval per pair of occasions), because individual
#' intervals cannot be synthesized from moments. If time columns are requested in
#' wide format, wave columns remain on their fixed grid. T columns contain
#' scheduled common times and dT columns adjacent scheduled intervals. Missing
#' waves are not shifted into earlier columns. Long export omits unobserved
#' occasions and uses gaps between observed occasions; it rejects persons with
#' no observed occasions rather than silently dropping them.
#' @param ... Reserved argument separator; additional arguments are rejected.
#'   This preserves partial matching of existing argument names while requiring
#'   exact names for the four new arguments.
#' @param method Synthesis engine. "legacy" (default) retains the established
#'   Gaussian/mixed moment routes. "joint" explicitly requests constrained
#'   joint synthesis from primaryRawData; supplied moments alone are insufficient.
#' @param categorical For method="joint", a named list of numeric category levels
#'   (NULL infers observed levels), or a character vector of variable names.
#'   Use base names across waves, e.g. occupation for occupation_T0, occupation_T1.
#'   TI predictors may also be named. A time-varying variable cannot be declared
#'   both binary via binaries and nominal via categorical.
#' @param constraints For method="joint", a list with preserveJoint: a list of
#'   disjoint variable-name vectors. Each group's observed joint tuples and
#'   availability patterns are preserved within each wave. All-TI groups are
#'   supported; groups mixing TI and time-varying variables are rejected.
#' @param synthesisControl For method="joint", named controls: missingness="preserve",
#'   calibration="pairwise", proposals=100000L, diagnostics="full" (or "summary"),
#'   minCategoryCount=10L, nominalWindow=1L, nominalWeight=0.15,
#'   maxFeatures=2000L, maxTargets=100000L. proposals=0 performs initialization
#'   only without loading the optional Rcpp engine. Unknown controls are errors.
#' @return A list containing data, problems, lostN, overallLostN and relativeLostN.
#' If export is used, exportFile contains the path of the written file.
#' Mixed listwise results additionally contain diagnostics, binary_patterns and
#'  target. Pattern results include N, correlation, original_N,
#'  original_correlation, correlation_difference, audit and diagnostics.
#' For mixed synthesis lostN is the nonnegative original minus synthesized N;
#' legacy Gaussian calls retain their historical signed convention.
#'
#' With method="joint", every input row and the complete multiset of missingness
#' patterns are retained after missing-code and 0.001-interval processing.
#' Pairwise N is exactly preserved. minGroupN, maxBinary and the legacy solver
#' controls do not govern this engine. Marginal empirical values are reassigned,
#' so integer supports and ranges are preserved even when their flags are FALSE.
#' A regularized Gaussian rank initialization is followed by constrained swaps
#' that improve a joint pairwise-correlation objective. Nominal variables enter
#' through mutually exclusive dummy indicators, not their arbitrary numeric codes.
#' The primary correlation matrices therefore contain NA for nominal rows/columns;
#' full diagnostics report the selected dummy targets in calibration$targets.
#' The optional Rcpp package and a C++ compiler are needed only for positive-budget
#' joint calibration. No source identifiers or source row permutation are returned.
#' Single values, within-wave tuples and rare missingness patterns are reused;
#' this is not formal anonymization or a guarantee of equivalent model estimates.
#' See docs/development/ctmaPRaw-joint-synthesis.md in the source repository.
#'
#' @examples
#' set.seed(12)
#' x <- cbind(C = rnorm(40), B = rep(0:1, 20))
#' syn <- ctmaPRaw(cov(x), empN = 40, empMeanVector = colMeans(x),
#'                 binaries = c(0, 1), seed = 7)
#' # Pattern summaries must be calculated locally from the source sample.
#' g <- list(list(N = 40, columns = 1:2, mean = colMeans(x), covariance = cov(x)))
#' synp <- ctmaPRaw(cor(x), empNMat = matrix(40, 2, 2), binaries = c(0, 1),
#'                  matrixType = "correlation", patternSummaries = g, seed = 7)
#'
#' @export
#' @importFrom stats rnorm
#' @importFrom MASS mvrnorm
#' @importFrom psych corr.test
#'
#'
ctmaPRaw <- function(empCovMat=NULL, empNMat=matrix(0,0,0), empN=NULL, studyNumber=NULL,
                     empMeanVector=NULL, empVarVector=NULL, binaries=NULL,
                     matrixType=c("covariance", "correlation"), seed=NULL,
                     timeout=30L, maxBinary=8L, tolerance=1e-8,
                     countTolerance=1e-6, patternSummaries=NULL, minGroupN=20L,
                     activeDirectory=NULL, primaryRawData=NULL, missingIn=NA,
                     missingOut=NA,
                     includeTIPreds=NULL, delta_t=NULL, export=NULL,
                     exportFormat=c("wide", "long"), includeTimePoints=FALSE,
                     includeTimeIntervals=FALSE, keepIntegerVariables=TRUE,
                     keepIntegerTime=TRUE, keepRangeOfVariables=TRUE,
                     ..., method="legacy", categorical=NULL, constraints=NULL,
                     synthesisControl=list())
{
  dots <- match.call(expand.dots=FALSE)$...
  if (length(dots))
    stop("Unused argument(s): ", paste(names(dots), collapse=", "),
         ". Use full names for method, categorical, constraints and synthesisControl.", call.=FALSE)
  method <- match.arg(method, c("legacy", "joint"))
  if (method == "legacy" && (!is.null(categorical) || !is.null(constraints) ||
      !identical(synthesisControl, list())))
    stop("categorical, constraints and synthesisControl require method='joint'.", call.=FALSE)
  if (method == "joint" && is.null(primaryRawData))
    stop("method='joint' requires primaryRawData; moments alone are insufficient.", call.=FALSE)
  exportFormat <- match.arg(exportFormat)
  exporting <- .ctmaPRawCheckExportArgs(export=export, exportFormat=exportFormat,
    includeTimePoints=includeTimePoints, includeTimeIntervals=includeTimeIntervals,
    activeDirectory=activeDirectory, primaryRawData=primaryRawData,
    includeTIPreds=includeTIPreds)
  activeDirectory <- .ctmaPRawDirectory(activeDirectory)
  missing <- .ctmaPRawCheckMissing(missingIn, missingOut)

  layout <- NULL
  if (!is.null(primaryRawData)) {
    supplied <- c(empCovMat=!is.null(empCovMat), empNMat=length(empNMat) > 0L,
                  empN=!is.null(empN), empMeanVector=!is.null(empMeanVector),
                  empVarVector=!is.null(empVarVector),
                  patternSummaries=!is.null(patternSummaries))
    if (any(supplied))
      stop("primaryRawData cannot be combined with ",
           paste(names(supplied)[supplied], collapse=", "),
           "; all moments are computed from the primary raw data.", call.=FALSE)
    if (method == "joint") {
      result <- .ctmaPRawJoint(primaryRawData, activeDirectory, missing$missingIn,
        includeTIPreds, binaries, delta_t, keepIntegerTime, keepIntegerVariables,
        keepRangeOfVariables, categorical, constraints, synthesisControl, seed)
      if (exporting) {
        out <- .ctmaPRawJointExport(result$data, result$layout, exportFormat,
          includeTimePoints, includeTimeIntervals)
        result$exportFile <- .ctmaPRawWriteExport(out,
          file=paste0(activeDirectory, export),
          protect=paste0(activeDirectory, primaryRawData), missingOut=missing$missingOut)
        message("Synthesized data exported to ", result$exportFile)
      }
      return(invisible(result))
    }
    prepared <- .ctmaPRawPrepareRawData(primaryRawData=primaryRawData,
      activeDirectory=activeDirectory, missingIn=missing$missingIn,
      includeTIPreds=includeTIPreds, binaries=binaries, delta_t=delta_t,
      keepIntegerTime=.ctmaPRawFlag(keepIntegerTime, "keepIntegerTime"))
    layout <- prepared$layout
    result <- .ctmaPRawSynthesize(empCovMat=prepared$correlation,
      empNMat=prepared$N, binaries=prepared$binaries, matrixType="correlation",
      seed=seed, timeout=timeout, maxBinary=maxBinary, tolerance=tolerance,
      countTolerance=countTolerance, patternSummaries=prepared$patternSummaries,
      minGroupN=minGroupN, studyNumber=studyNumber)
    colnames(result$data) <- prepared$columnNames
    if (.ctmaPRawFlag(keepRangeOfVariables, "keepRangeOfVariables")) {
      continuous <- prepared$columnNames[prepared$binaries == 0]
      ranged <- .ctmaPRawKeepRange(result$data, prepared$ranges, continuous)
      if (!is.null(ranged$audit)) {
        result$data <- ranged$data
        result$rangeAudit <- ranged$audit
        failed <- sum(!ranged$audit$converged)
        .ctmaPRawNote(paste0(
          "Synthesized values were kept within the observed range of each variable ",
          "in primaryRawData (keepRangeOfVariables = TRUE; ",
          nrow(ranged$audit), " missingness pattern(s) adjusted). ",
          if (failed) paste0("In ", failed, " pattern(s) the moments could not be ",
            "restored exactly after clipping; see $rangeAudit.")
          else "Means and covariances per pattern were restored exactly (see $rangeAudit)."))
      }
    }
    if (.ctmaPRawFlag(keepIntegerVariables, "keepIntegerVariables") &&
        length(prepared$integerColumns)) {
      rounded <- .ctmaPRawRoundIntegers(result$data, prepared$integerColumns)
      result$data <- rounded$data
      result$integerRounding <- rounded$diagnostics
      .ctmaPRawNote(paste0(
        "Variables with only integer values in primaryRawData (",
        paste(prepared$integerColumns, collapse=", "),
        ") were synthesized with integer values (keepIntegerVariables = TRUE). ",
        "Means per missingness pattern are preserved; variances and covariances ",
        "change slightly (see $integerRounding)."))
    }
    if (!is.null(prepared$integerTime)) {
      result$integerTime <- prepared$integerTime
      .ctmaPRawNote(paste0(
        "All time intervals in primaryRawData are integers. Each interval was set to ",
        "its most frequent value (", paste(prepared$integerTime$interval, "=",
        prepared$integerTime$used, collapse=", "), ") instead of its mean ",
        "(keepIntegerTime = TRUE)."))
    }
  } else {
    # without export, return exactly what the synthesis engine returns
    # (including the historical invisibility of Gaussian results)
    if (!exporting)
      return(.ctmaPRawSynthesize(empCovMat=empCovMat, empNMat=empNMat, empN=empN,
        studyNumber=studyNumber, empMeanVector=empMeanVector,
        empVarVector=empVarVector, binaries=binaries, matrixType=matrixType,
        seed=seed, timeout=timeout, maxBinary=maxBinary, tolerance=tolerance,
        countTolerance=countTolerance, patternSummaries=patternSummaries,
        minGroupN=minGroupN))
    result <- .ctmaPRawSynthesize(empCovMat=empCovMat, empNMat=empNMat, empN=empN,
      studyNumber=studyNumber, empMeanVector=empMeanVector,
      empVarVector=empVarVector, binaries=binaries, matrixType=matrixType,
      seed=seed, timeout=timeout, maxBinary=maxBinary, tolerance=tolerance,
      countTolerance=countTolerance, patternSummaries=patternSummaries,
      minGroupN=minGroupN)
    layout <- .ctmaPRawMomentLayout(empCovMat=empCovMat, delta_t=delta_t,
        needTime=(exportFormat == "long" || isTRUE(includeTimePoints) ||
                  isTRUE(includeTimeIntervals)))
  }

  if (exporting) {
    exportInput <- result$data
    # The historical Gaussian moment engine adds empty allocation placeholders.
    # They are not observed persons; retain the old return value but omit these
    # placeholders from export. Raw-data and explicit-pattern rows are retained.
    if (is.null(primaryRawData) && is.null(patternSummaries) &&
        (is.null(binaries) || all(binaries == 0)))
      exportInput <- exportInput[rowSums(!is.na(exportInput)) > 0L, , drop=FALSE]
    exportData <- .ctmaPRawExportData(data=exportInput, layout=layout,
      exportFormat=exportFormat, includeTimePoints=includeTimePoints,
      includeTimeIntervals=includeTimeIntervals)
    result$exportFile <- .ctmaPRawWriteExport(exportData,
      file=paste0(activeDirectory, export),
      protect=if (!is.null(primaryRawData)) paste0(activeDirectory, primaryRawData),
      missingOut=missing$missingOut)
    message("Synthesized data exported to ", result$exportFile)
    return(invisible(result))
  }
  invisible(result)
}

# Internal synthesis engine. The Gaussian body below is the historical
# ctmaPRaw implementation and is intentionally left unchanged.
.ctmaPRawSynthesize <- function(empCovMat=NULL, empNMat=matrix(0,0,0), empN=NULL, studyNumber=NULL,
                     empMeanVector=NULL, empVarVector=NULL, binaries=NULL,
                     matrixType=c("covariance", "correlation"), seed=NULL,
                     timeout=30L, maxBinary=8L, tolerance=1e-8,
                     countTolerance=1e-6, patternSummaries=NULL, minGroupN=20L)
{  # begin function definition (until end of file)

  synthesis_note <- paste0(
    "Note: These data are generated by moment-based synthesis. ",
    "Matching means and covariances does not guarantee that binary-outcome models ",
    "will yield estimates equivalent to those obtained from the original data."
  )

  if (!is.null(patternSummaries)) {
    if (is.null(binaries)) stop("Supply binaries with patternSummaries.")
    if (match.arg(matrixType) != "correlation")
      stop("patternSummaries requires matrixType = 'correlation' for empCovMat.")
    if (!is.null(empN) || !is.null(empMeanVector) || !is.null(empVarVector))
      stop("Supply N, means and covariances within patternSummaries, not global moments.")
    result <- .ctmaPRawPairwise(patternSummaries, empNMat, empCovMat,
      binaries=binaries, minGroupN=minGroupN, seed=seed, timeout=timeout,
      maxBinary=maxBinary, tolerance=tolerance, countTolerance=countTolerance)
    .ctmaPRawNote(sub("^Note: ", "", synthesis_note))
    return(result)
  }
  if (!is.null(binaries) &&
      !(length(binaries) > 0L && !anyNA(binaries) && all(binaries == 0))) {
    result <- .ctmaPRawMixed(empCovMat=empCovMat, empNMat=empNMat, empN=empN,
      empMeanVector=empMeanVector, empVarVector=empVarVector, binaries=binaries,
      matrixType=matrixType, seed=seed, timeout=timeout, maxBinary=maxBinary,
      tolerance=tolerance, countTolerance=countTolerance)
    .ctmaPRawNote(sub("^Note: ", "", synthesis_note))
    return(result)
  }


  if (is.null(empCovMat)) {

    ErrorMsg <- "\nNo empirical covariance matrix provided for synthesising data! \nGood luck for the next try!"
    stop(ErrorMsg)
  }

  if (!(isSymmetric(empCovMat))) {

    ErrorMsg <- "\nThe empirical covariance matrix provided is not symmetric! \nGood luck for the next try!"
    stop(ErrorMsg)
  }

  if (!(is.null(empNMat))) {
    if (!(isSymmetric(empNMat))) {

      ErrorMsg <- "\nThe pairwise N matrix provided is not symmetrix! \nGood luck for the next try!"
      stop(ErrorMsg)
    }
  }

  if ( (is.null(empNMat) & is.null(empN)) ) {

    ErrorMsg <- "\nEITHER a matrix with pairwise N OR an overall N has to be provided for synthesising data! \nGood luck for the next try!"
    stop(ErrorMsg)
  }

  if (empN != round(empN)) {

    Msg <- paste0("Sample size should be provided as integer values. I rounded ", empN, " to ", round(empN), " to synthesize data. \n")
    empN <- round(empN)
    message(Msg)
  }

  if ( (!(is.null(empMeanVector))) & (length(empMeanVector) != (dim(empCovMat)[1]) )  ){

    ErrorMsg <- "\nThe number of means provided does not match the number of variables in the empirical covariance matrix! \nGood luck for the next try!"
    stop(ErrorMsg)
  }

  rowNACounter <- colNACounter <- c()
  for (i in 1:(dim(empCovMat)[1])) {
    rowNACounter[i] <- length(which(is.na(empCovMat[i, ]) == TRUE))
    colNACounter[i] <- length(which(is.na(empCovMat[ ,i]) == TRUE))
  }
  if (any(rowNACounter != colNACounter)) {

    ErrorMsg <- "\nCurrently missing correlations can only be handled if a variable is entirely missing. \nThe NA-pattern provided implies this is not the case. \nConsider setting all correlations involving a critical variable to NA. \nGood luck for the next try!"
    stop(ErrorMsg)
  }

  # Define objects
  if (dim(empNMat)[1] == 0) currentN <- matrix(empN, dim(empCovMat)[1], dim(empCovMat)[1]) else  currentN <- empNMat
  currentR <- empCovMat; currentR
  if (is.null(studyNumber)) studyNumber <- 1

  ###### Handling of missing correlations (NA) ######
  origN <- currentN; origN
  eigenValueProblems <- "Congratulations! This covariance matrix is positive definite (no negative eigenvalues)."
  newMat <- currentR; newMat
  k <- which(is.na(newMat), arr.ind=TRUE); k
  if (dim(k)[1] > 0) {
    sortedK <-  t(apply(k,1,sort)); sortedK
    uniqueK <- unique(sortedK); uniqueK
    reversedK <- cbind(uniqueK[,2], uniqueK[,1]); reversedK
    k <- rbind(uniqueK, reversedK); k
    randomCors <- stats::rnorm(length(uniqueK)/2, 0, .0); randomCors
    randomCors <- c(randomCors, randomCors); randomCors
    newMat[k] <- randomCors
    diag(newMat) <- 1; newMat
  }

  ### solve problem with non-positive definite matrices (https://www.r-bloggers.com/fixing-non-positive-definite-correlation-matrices-using-r-2/)
  #counter <- 0
  ##eigen(newMat)$values
  #while(any(eigen(newMat)$values < 0)) {
  #  counter <- counter + 1
  #  print(cat("Study", studyNumber, "has negative eigenvalues. Try to fix this problem at iteration =", counter, "!"))
  #  newEig <- eigen(newMat); newEig
  #  newEig2 <- ifelse(newEig$values < 0, 0, newEig$values)
  #  newMat <- newEig$vectors %*% diag(newEig2) %*% t(newEig$vectors)
  #  newMat <- newMat/sqrt(diag(newMat) %*% t(diag(newMat)))
  #  eigenValueProblems <- paste0("The correlation matrix of Study ", i, "had negative Eigenvalues. I tried to fix this, but better check the matrix.")
  #}

  toBeMadeNA <- makeNAdueToNACors <- makeNAdueToZeroN <- NULL
  # store rows and cols with correlations == NA
  if (dim(k)[1] > 0) makeNAdueToNACors <- which(table(c(k[,2])) > dim(newMat)[2]/2); makeNAdueToNACors # which columns in the final data set should be made NA
  makeNAdueToNACors <- as.numeric(names(makeNAdueToNACors)); makeNAdueToNACors ##### CHECK!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  # store rows and cols with N == 0
  makeNAdueToZeroN <- which((apply(currentN, 1, sum) == 0) & (apply(currentN, 2, sum) == 0) == TRUE); makeNAdueToZeroN
  toBeMadeNA <- unique(c(makeNAdueToNACors, makeNAdueToZeroN)); toBeMadeNA

  currentR <- newMat; currentR
  currentN[currentN == 0] <- max(currentN[currentN > 0]); currentN #replace N=0 (missing correlations) by max N

  ###### Pairwise deletion ######
  {
    numberOfMatrices <- 2^(dim(currentN)[1]); numberOfMatrices
    if (numberOfMatrices > 10^6) numberOfMatrices <- 10^6     # prevent memory overflow
    matrixL <- lapply(1:numberOfMatrices, list); matrixL
    matrixL[[1]] <- list(r=currentR, n=currentN); matrixL[[1]]
    dimnames(matrixL[[1]]$r) <- dimnames(matrixL[[1]]$n) <- list(1:(dim(matrixL[[1]]$r)[1]), 1:(dim(matrixL[[1]]$n)[1]))
    whileCounter <- matCounter <- 1
    ncounter <- 0
    while(length(matrixL[[whileCounter]]) > 1) {
      minN <- min(matrixL[[whileCounter]]$n); minN
      matDim <- dim(matrixL[[whileCounter]]$n)[1]; matDim
      if (is.null(matDim)) matDim <- 1; matDim
      if ( (minN == 1 & matDim == 1) | (minN == 0) ) {
        matrixL[[whileCounter]]$data <- (matrix(NA, 1, matDim))
      } else {
        if (matDim > 1) minNcoord <- which(min(matrixL[[whileCounter]]$n) == matrixL[[whileCounter]]$n, arr.ind=TRUE)[1, ] else minNcoord <- c(1,1)
        # correction for minN < dimMat by deleting rows cols with N < dimMat
        while (minN <= matDim) {
          # retain submatrix with largest sum of N
          tmp1 <- matrixL[[whileCounter]]$n[-minNcoord[1], -minNcoord[1]]; tmp1
          tmp2 <- matrixL[[whileCounter]]$n[-minNcoord[2], -minNcoord[2]]; tmp2
          tmp1 <- sum(tmp1[lower.tri(tmp1)]); tmp1
          tmp2 <- sum(tmp2[lower.tri(tmp2)]); tmp2
          if (tmp1 >= tmp2) {
            matrixL[[whileCounter]]$r <- matrixL[[whileCounter]]$r[-minNcoord[1], -minNcoord[1]]; matrixL[[whileCounter]]$r
            matrixL[[whileCounter]]$n <- matrixL[[whileCounter]]$n[-minNcoord[1], -minNcoord[1]]; matrixL[[whileCounter]]$n
          } else {
            matrixL[[whileCounter]]$r <- matrixL[[whileCounter]]$r[-minNcoord[2], -minNcoord[2]]; matrixL[[whileCounter]]$r
            matrixL[[whileCounter]]$n <- matrixL[[whileCounter]]$n[-minNcoord[2], -minNcoord[2]]; matrixL[[whileCounter]]$n
          }
          minN <- min(matrixL[[whileCounter]]$n); minN
          if (is.null(dim(matrixL[[whileCounter]]$n)[1])) matDim <- 1 else matDim <- dim(matrixL[[whileCounter]]$n)[1]
          if (matDim > 1) minNcoord <- which(min(matrixL[[whileCounter]]$n) == matrixL[[whileCounter]]$n, arr.ind=TRUE)[1, ] else minNcoord <- c(1,1)
          if (minN == 1 & matDim == 1) break #leave while loop
        }
        if (!(minN == 1 & matDim == 1)) {
          r <- matrixL[[whileCounter]]$r; r
          n <- matrixL[[whileCounter]]$n; n
          # generate data
          matrixL[[whileCounter]]$data <- MASS::mvrnorm(n=minN, mu=rep(0, matDim), Sigma=r, empirical = TRUE); matrixL[[whileCounter]]$data
          ncounter <- ncounter + minN
        }
        if (matDim > 1) {
          matrixL[[matCounter + 1]] <- matrixL[[matCounter + 2]] <- list()
          # reduce correlation matrices
          matrixL[[matCounter + 1]]$r <- r[-minNcoord[1], -minNcoord[1]]; matrixL[[matCounter + 1]]$r
          matrixL[[matCounter + 2]]$r <- r[-minNcoord[2], -minNcoord[2]]; matrixL[[matCounter + 2]]$r
          # preserve names and make matrix if dim = NUL (only 1 element)
          if (is.null(dim(matrixL[[matCounter + 1]]$r))) {
            matrixL[[matCounter + 1]]$r <- matrix(matrixL[[matCounter + 1]]$r, 1, 1,
                                                  dimnames=list(unlist(dimnames(r)[1])[-minNcoord[1]], unlist(dimnames(r)[1])[-minNcoord[1]]))
          }
          if (is.null(dim(matrixL[[matCounter + 2]]$r))) {
            matrixL[[matCounter + 2]]$r <- matrix(matrixL[[matCounter + 2]]$r, 1, 1,
                                                  dimnames=list(unlist(dimnames(r)[1])[-minNcoord[2]], unlist(dimnames(r)[1])[-minNcoord[2]]))
          }
          ## reduce matrices with pairwise sample size and reduce sample sizes by n already created
          matrixL[[matCounter + 1]]$n <- n[-minNcoord[1], -minNcoord[1]] - minN; matrixL[[matCounter + 1]]$n
          matrixL[[matCounter + 2]]$n <- n[-minNcoord[2], -minNcoord[2]] - minN; matrixL[[matCounter + 2]]$n
          # preserve names
          if (is.null(dim(matrixL[[matCounter + 1]]$n))) {
            matrixL[[matCounter + 1]]$n <- matrix(matrixL[[matCounter + 1]]$n, 1, 1,
                                                  dimnames=list(unlist(dimnames(r)[1])[-minNcoord[1]], unlist(dimnames(r)[1])[-minNcoord[1]]))
          }
          if (is.null(dim(matrixL[[matCounter + 2]]$n))) {
            matrixL[[matCounter + 2]]$n <- matrix(matrixL[[matCounter + 2]]$n, 1, 1,
                                                  dimnames=list(unlist(dimnames(r)[1])[-minNcoord[2]], unlist(dimnames(r)[1])[-minNcoord[2]]))
          }
          # variables included in both matrices
          targets <- (colnames(matrixL[[matCounter + 1]]$n)[colnames(matrixL[[matCounter + 1]]$n)
                                                            %in% colnames(matrixL[[matCounter + 2]]$n)]);targets
          # take only half of n in overlapping variables
          matrixL[[matCounter + 1]]$n[targets, targets] <- round(matrixL[[matCounter + 1]]$n[targets, targets]/2 +.01); matrixL[[matCounter + 1]]$n
          matrixL[[matCounter + 2]]$n[targets, targets] <- round(matrixL[[matCounter + 2]]$n[targets, targets]/2 -.01); matrixL[[matCounter + 2]]$n
          matCounter <- matCounter + 2; matCounter
        }
      }
      whileCounter <- whileCounter + 1; whileCounter
    }

    # combine data
    newData <- as.data.frame(matrix(NA, ncounter, ncol=(dim(currentR)[1]) ) ); newData
    colnames(newData) <- 1:(dim(currentR)[1]); colnames(newData)
    rowCounter <- 1
    for (i in 1:(whileCounter-1)){
      if (!(is.null(dim(matrixL[[i]]$data)[1]))) tmpN <- dim(matrixL[[i]]$data)[1] else tmpN <- 1
      currentRows <- rowCounter:(rowCounter+tmpN-1); currentRows
      currentNames <- colnames(matrixL[[i]]$data); currentNames
      newData[currentRows, currentNames] <- matrixL[[i]]$data
      rowCounter <- max(currentRows) + 1; rowCounter
    }

    ### too small N in the diagonal can be corrected
    nDiff <- psych::corr.test(newData, ci=FALSE)$n - origN; nDiff
    rDiff <- round(psych::corr.test(newData, ci=FALSE)$r - currentR, 6); rDiff
    currentData <- list()
    counter <- 0
    for (i in 1:(dim(nDiff)[1])) {
      if (nDiff[i,i] <= -1) {
        counter <- counter +1
        currentData[[counter]] <- MASS::mvrnorm(n=-nDiff[i,i], mu=rep(0), Sigma=matrix(currentR[i,i], 1, 1), empirical = TRUE)
        #colnames(currentData[[counter]]) <- i; currentData[[counter]]
      } else {
        counter <- counter +1
        currentData[[counter]] <- matrix(NA, 1, 1)
      }
    }
    # add data
    if (counter > 0) {
      rowCounter <- dim(newData)[1]+1; rowCounter
      for (i in 1:counter) {
        if (!(is.null(dim(currentData[[i]])[1]))) tmpN <- dim(currentData[[i]])[1] else tmpN <- 1
        currentRows <- rowCounter:(rowCounter+tmpN-1); currentRows
        #currentNames <- colnames(currentData[[i]]); currentNames
        tmpMat <- as.data.frame(matrix(NA, tmpN, dim(newData)[2])); tmpMat
        colnames(tmpMat) <- colnames(newData)
        newData <- rbind(newData, tmpMat)
        #newData[currentRows, currentNames] <- currentData[[i]]
        newData[currentRows, i] <- currentData[[i]] # inserted
        rowCounter <- max(currentRows) + 1; rowCounter
      }
    }
    if (all(diag(currentR) == 1)) newData <- scale(newData)

  }


  # replace values which cannot exist
  if (!(is.null("toBeMadeNA"))) newData[,toBeMadeNA] <- NA


  # add means if they are provided
  if (!(is.null(empMeanVector))) {
    for (i in 1:(dim(newData)[2])) {
      newData[,i] <- newData[,i] + empMeanVector[i]
    }
  }

  nDiff <- psych::corr.test(newData, ci=FALSE)$n - origN; nDiff
  rDiff <- round(psych::corr.test(newData, ci=FALSE)$r - currentR, 6); rDiff
  overallNDiff <- sum(nDiff[lower.tri(nDiff, diag=TRUE)]); overallNDiff
  relativeNDiff <- overallNDiff/sum(origN[lower.tri(origN, diag=TRUE)]); relativeNDiff
  overallRDiff <- sum(rDiff[lower.tri(rDiff, diag=TRUE)], na.rm=TRUE); overallRDiff
  results <- list(newData, eigenValueProblems, nDiff, overallNDiff, relativeNDiff)
  names(results) <- c("data", "problems", "lostN", "overallLostN", "relativeLostN")

  invisible(results)
}
