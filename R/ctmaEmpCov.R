#' ctmaEmpCov
#'
#' @description changes a full correlation or covariance matrix by selecting target variables, recoding them, combining them
#' (compute the mean of two or more variables), and by adding rows/columns with NA if focal variables are not available.
#' By default (\code{compCov = TRUE}) the composites are computed analytically; \code{compCov = FALSE} restores the
#' original procedure, which synthesises data first.
#'
#' @param targetVariables (col-/row-) number or names of the target variables
#' @param recodeVariables (col-/row-) number or names of the target variables require inverse coding
#' @param combineVariables list of vectors, which put together the targeted variables that should be used for composite variables
#' @param combineVariablesNames new names for combined variables - not really important
#' @param missingVariables missing variables
#' @param n.latent number of (latent) variables - actually it is the number of all variables
#' @param Tpoints number of time points.
#' @param sampleSize sample size
#' @param pairwiseN matrix of same dimensions as empcov containing possible pairwiseN.
#' @param empcov empirical correlation or covariance matrix
#' @param compCov logical. If \code{TRUE} (default), composites are computed analytically from \code{empcov}: with a
#' weight matrix \eqn{W} that gives each of the \eqn{k} variables of a composite the weight \eqn{1/k}, the composite
#' covariance matrix is \eqn{C = W' S W}. A correlation matrix (unit diagonal) is returned as \code{cov2cor(C)}, a
#' covariance matrix as \eqn{C}, i.e. as the covariance matrix of the composite means. No data are synthesised, so the
#' result is exact and also available when \code{empcov} is not positive definite (a warning reports the smallest
#' eigenvalue in that case). If \code{FALSE}, the original procedure is used: data are synthesised with
#' \code{MASS::mvrnorm(empirical = TRUE)}, the composites are averaged and correlated, and the result is always a
#' correlation matrix. For a positive definite correlation matrix both procedures return the same matrix.
#'
#' @importFrom psych corr.test
#' @importFrom MASS mvrnorm
#' @importFrom crayon red blue
#'
#' @export ctmaEmpCov
#'
#' @examples
#' source17 <- c()
#' delta_t17 <- c(12)
#' sampleSize17 <- 440
#' empcov17 <- matrix(
#'   c( 1.00, -0.60, -0.36,  0.20,  0.62, -0.47, -0.18,  0.20,
#'     -0.60,  1.00,  0.55, -0.38, -0.43,  0.52,  0.27, -0.21,
#'     -0.36,  0.55,  1.00, -0.47, -0.26,  0.37,  0.51, -0.28,
#'      0.20, -0.38, -0.47,  1.00,  0.15, -0.28, -0.35,  0.56,
#'      0.62, -0.43, -0.26,  0.15,  1.00, -0.63, -0.30,  0.27,
#'     -0.47,  0.52,  0.37, -0.28, -0.63,  1.00,  0.55, -0.37,
#'     -0.18,  0.27,  0.51, -0.35, -0.30,  0.55,  1.00, -0.51,
#'      0.20, -0.21, -0.28,  0.56,  0.27, -0.37, -0.51,  1.00),
#'  nrow=8, ncol=8)
#' moderator17 <- c(3, 2)
#' rownames(empcov17) <- colnames(empcov17) <-
#'   c("Workload_1", "Exhaustion_1", "Cynicism_1", "Values_1",
#'     "Workload_2", "Exhaustion_2", "Cynicism_2", "Values_2")
#' targetVariables17 <-
#'   c("Workload_1", "Exhaustion_1", "Cynicism_1",
#'     "Workload_2", "Exhaustion_2", "Cynicism_2")
#' recodeVariables17 <- c("Workload_1", "Workload_2")
#' combineVariables17 <- list("Workload_1", c("Exhaustion_1", "Cynicism_1"),
#'                            "Workload_2", c("Exhaustion_2", "Cynicism_2"))
#' combineVariablesNames17 <- c("Demands_1",  "Burnout_1",
#'                              "Demands_2",  "Burnout_2")
#' missingVariables17 <- c();
#' results17 <- ctmaEmpCov(targetVariables = targetVariables17,
#'                         recodeVariables = recodeVariables17,
#'                         combineVariables = combineVariables17,
#'                         combineVariablesNames = combineVariablesNames17,
#'                         missingVariables = missingVariables17,
#'                         n.latent = 2, sampleSize = sampleSize17,
#'                         Tpoints = 2, empcov = empcov17)
#' empcov17 <- results17$r
#'
#' @return returns a list. The element results$r (identical to results$rNew) contains the adapted matrix, a correlation
#' matrix for correlation input or for \code{compCov = FALSE}, and a covariance matrix for covariance input with
#' \code{compCov = TRUE}. The element results$pairwiseNNew contains an adapted version of a matrix of pairwise N if
#' pairwiseN was provided for the original matrix supplied.
#'

ctmaEmpCov <- function(targetVariables=NULL, recodeVariables=c(), combineVariables=c(),
                             combineVariablesNames=c(), missingVariables=c(),
                             n.latent=NULL, Tpoints=NULL, sampleSize=NULL, pairwiseN=NULL, empcov=NULL,
                             compCov=TRUE) {

  # check
  if (is.null(sampleSize) & is.null(pairwiseN) ) {
    ErrorMsg <- "\nSample size (sampleSize) or pairwise N (pairwiseN) has to be provided! \nGood luck for the next try!"
    stop(ErrorMsg)
  }
  if (is.null(empcov)) {
    ErrorMsg <- "\nEmpirical correlation matrix has to be provided! \nGood luck for the next try!"
    stop(ErrorMsg)
  }

  if (!(is.logical(compCov) && length(compCov) == 1 && !is.na(compCov))) {
    stop("\ncompCov has to be TRUE or FALSE.")
  }

  # correct and then replace pairwise N (not required for data generation; only to provide corrected pairwise N after variables are combined)
  if (!(is.null(pairwiseN))) {
    tmp1 <- which(colnames(empcov) %in% targetVariables)
    pairwiseN <- pairwiseN[tmp1, tmp1]
    pairwiseNbackup <- pairwiseN
    if (is.null(sampleSize)) sampleSize <- max(pairwiseN) # max to avoid 0
    pairwiseN <- NULL
  } else {
    pairwiseNbackup <- matrix(sampleSize, dim(empcov)[1], dim(empcov)[2])
  }

  # select subset of variables
  if (!(is.null(targetVariables))) {
    tmp1 <- which(colnames(empcov) %in% targetVariables)
    empcov <- empcov[targetVariables, targetVariables]; empcov
  } else {
    tmp1 <- 1:dim(empcov)[1]
  }

  # recode variables (correlations)
  for (i in recodeVariables) {
    empcov[i, ] <- -1 * empcov[i, ]
    empcov[ ,i] <- -1 * empcov[ ,i]
  }

  # combine variables
  # compCov = TRUE: composites are computed analytically (C = W' S W), so no data are synthesised.
  # compCov = FALSE: the original route (synthesise data with MASS::mvrnorm, average, correlate).
  if (isTRUE(compCov)) {
    compResult <- .ctmaEmpCovComposite(empcov = empcov, combineVariables = combineVariables,
                                       combineVariablesNames = combineVariablesNames)
    tmpData <- NULL
  } else {
    tmpData <- as.data.frame(MASS::mvrnorm(n=sampleSize, mu=rep(0, dim(empcov)[1]), Sigma=empcov, empirical = TRUE))
  }
  newPairwiseN <- c()

  if(length(combineVariables) > 0) {
    for (i in 1:length(combineVariables)) {
      #i <- 2
      tmp1 <- which(targetVariables %in% combineVariables[[i]]); tmp1
      if (length(tmp1) > 1) {
        newPairwiseN[i] <- min(pairwiseNbackup[tmp1, tmp1]); newPairwiseN[i]
        tmp2 <- pairwiseNbackup; tmp2
        diag(tmp2) <- 99999999
        lowerPart <- 1:(min(tmp1)-1); lowerPart
        upperPart <- (max(tmp1)+1):(dim(pairwiseNbackup)[1]); upperPart
        if (min(lowerPart) >= 1) {
          tmp3lower <- min(tmp2[tmp1, lowerPart]); tmp3lower
          pairwiseNbackup[lowerPart, tmp1] <- tmp3lower
        pairwiseNbackup[tmp1, lowerPart] <- tmp3lower
        }
        if (max(upperPart) <= (dim(empcov)[1])) {
          tmp3upper <- min(tmp2[tmp1, upperPart]); tmp3upper
          pairwiseNbackup[upperPart, tmp1] <- tmp3upper
        pairwiseNbackup[tmp1, upperPart] <- tmp3upper
        }
        pairwiseNbackup[tmp1, tmp1] <- newPairwiseN[i]
      }
      if (!isTRUE(compCov)) {
        tmpData$tmpName <- apply(tmpData[combineVariables[[i]]], 1, mean, na.rm=TRUE)
        tmp <- names(tmpData); tmp
        tmp[length(tmp)] <- combineVariablesNames[i]; tmp
        names(tmpData) <- tmp; names(tmpData)
      }
    }
    if (!isTRUE(compCov)) data <- tmpData[, -c(1:(dim(empcov)[1]))]
    tmp1 <- unlist(lapply(combineVariables,function(extract) length(extract))); tmp1
    targetCols <- c()
    for (j in 1:(length(tmp1))) targetCols[j] <- sum(tmp1[1:j])
    pairwiseN <- pairwiseNbackup[targetCols , targetCols]
  } else {
    if (!isTRUE(compCov)) data <- tmpData
  }

  if (isTRUE(compCov)) {
    empcovNew <- tmpMat <- compResult
    pairwiseNNew <- pairwiseN
  } else {
    tmp <- psych::corr.test(data, ci=FALSE)
    empcovNew <- tmp$r
    pairwiseNNew  <- tmp$n
    #if (exists("pairwiseNbackup")) pairwiseNNew <- pairwiseNbackup
    if (exists("pairwiseNbackup")) pairwiseNNew <- pairwiseN

    # the var of combined variables != 0 => cov to cor
    dc <- diag(empcovNew)
    So <- sqrt(dc)
    ds <- diag(1/So)
    Mo <- ds %*% empcovNew %*% ds
    Mo <- Mo - 0.5*(Mo-t(Mo)) # Correct any round-off error
    empcovNew <- tmpMat <- Mo
  }

  # impute missingness pattern
  numberOfMissingVars <- length(missingVariables); numberOfMissingVars
  if (numberOfMissingVars > 0) {
    presentVariables <- which(!((1:(Tpoints*n.latent)) %in% missingVariables)); presentVariables
    tmpMat <- tmpMatN <- matrix(NA, Tpoints*n.latent, Tpoints*n.latent)
    counter <- 1
    for (i in 1:(Tpoints*n.latent)) {
      if (i %in% missingVariables) {
        tmpMat[i, ] <- NA
        tmpMat[ ,i] <- NA
        if (exists("pairwiseN")) {
          tmpMatN[i, ] <- 0
          tmpMatN[, i] <- 0
        }
      } else {
        tmpMat[presentVariables[counter], presentVariables] <- empcovNew[counter, ]
        tmpMat[presentVariables ,presentVariables[counter]] <- empcovNew[ ,counter]
        if (exists("pairwiseN")) {
          tmpMatN[presentVariables[counter], presentVariables] <- pairwiseN[counter, ]
          tmpMatN[presentVariables ,presentVariables[counter]] <- pairwiseN[ ,counter]
          }
        counter <- counter + 1
      }
    }
    pairwiseNNew <- tmpMatN
  }
  results <- list()
  results$r <- tmpMat
  results$rNew <- tmpMat   # CHD added 31. Auf 2023 (to be consistent with pairwiseNNew)
  results$pairwiseNNew <- pairwiseNNew
  return(results)
}

# Analytic composites for ctmaEmpCov(compCov = TRUE).
# Every composite is the unweighted mean of its variables, exactly as in the
# data-synthesis route, so its covariance matrix is C = W' S W with weight
# 1/k for each of the k variables of a composite. A correlation input
# (unit diagonal) returns cov2cor(C), which is what the synthesis route returns
# because MASS::mvrnorm(empirical = TRUE) reproduces S exactly. A covariance
# input returns C itself, i.e. the covariance matrix of the composite means.
.ctmaEmpCovComposite <- function(empcov, combineVariables = c(), combineVariablesNames = c(),
                                 tol = 1e-8) {
  S <- as.matrix(empcov)
  if (nrow(S) != ncol(S)) stop("\nempcov has to be a square matrix.")
  if (anyNA(S)) {
    stop("\nempcov contains missing values after the target variables were selected; ",
         "composites cannot be computed. Use missingVariables for unmeasured variables.")
  }
  S <- (S + t(S)) / 2
  isCorrelation <- all(abs(diag(S) - 1) < tol)
  p <- nrow(S)
  varNames <- colnames(S)

  .minEigen <- function(M) min(eigen(M, symmetric = TRUE, only.values = TRUE)$values)
  minEigenInput <- .minEigen(S)
  if (minEigenInput < -tol) {
    warning(paste0("The ", if (isCorrelation) "correlation" else "covariance",
                   " matrix of the selected target variables is not positive definite ",
                   "(smallest eigenvalue ", signif(minEigenInput, 4), "). This often results ",
                   "from pairwise deletion and means that the reported matrix is internally ",
                   "inconsistent. Composites are computed analytically (compCov = TRUE); ",
                   "check the input. compCov = FALSE would fail here, because MASS::mvrnorm ",
                   "requires a positive definite matrix."), call. = FALSE)
  }

  if (length(combineVariables) > 0) {
    k <- length(combineVariables)
    W <- matrix(0, p, k)
    for (i in seq_len(k)) {
      members <- combineVariables[[i]]
      if (is.character(members)) {
        idx <- match(members, varNames)
        if (anyNA(idx)) {
          stop(paste0("\ncombineVariables refers to variables that are not among the target ",
                      "variables: ", paste(members[is.na(idx)], collapse = ", ")))
        }
      } else {
        idx <- as.integer(members)
        if (any(is.na(idx)) || any(idx < 1) || any(idx > p)) {
          stop(paste0("\ncombineVariables contains positions outside 1..", p,
                      " (positions refer to the selected target variables)."))
        }
      }
      W[idx, i] <- 1 / length(idx)
    }
    C <- crossprod(W, S %*% W)
  } else {
    C <- S
  }
  C <- (C + t(C)) / 2
  if (isCorrelation) {
    if (any(diag(C) <= 0)) {
      stop("\nA composite has zero or negative variance; it cannot be standardised.")
    }
    C <- stats::cov2cor(C)
    C <- (C + t(C)) / 2
  }
  # the synthesis route returns an unnamed matrix (the final cov2cor step drops
  # the dimnames), so the analytic route does the same
  dimnames(C) <- NULL

  if (length(combineVariables) > 0) {
    minEigenOut <- .minEigen(C)
    if (minEigenOut < -tol) {
      warning(paste0("The composite matrix returned by ctmaEmpCov() is not positive definite ",
                     "either (smallest eigenvalue ", signif(minEigenOut, 4), "). Later fitting ",
                     "steps may fail."), call. = FALSE)
    }
  }
  C
}
