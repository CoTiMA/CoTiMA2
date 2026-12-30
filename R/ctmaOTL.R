#' Optimal time lag and half-times of emergence and decay
#'
#' @description Computes when the cross-effects implied by a continuous-time
#' drift matrix emerge, peak and fade: the optimal time lag (OTL; Dormann &
#' Griffin, 2015), the half-time of emergence (HTE) and the half-time of decay
#' (HTD), together with the signed maximum effect. A standard CoTiMA summary
#' reports the same characteristics; \code{ctmaOTL()} adds medians, other
#' confidence levels, moderator values and arbitrary drift matrices.
#'
#' @param ctmaFitFit A fit object created with \code{ctmaFit()}.
#' @param timeRange Optional numeric vector of candidate time lags. If it is
#' supplied, \code{optimalCrossLag} and \code{maxCrossEffect} are searched on
#' this grid only, and a warning is given when an optimum lies on its upper
#' boundary. If it is omitted, both are determined over all lags. The table
#' \code{effect.timing} never depends on the grid.
#' @param driftMat A square drift matrix, list of such matrices, or a
#' three-dimensional array in draw-by-row-by-column order. Supply this or
#' \code{ctmaFitFit}, not both. Rows are the affected and columns the causing
#' constructs.
#' @param undoTimeScaling Use original-time units for a fit (default TRUE).
#' @param digits Number of digits used for rounding.
#' @param CI If TRUE, calculate draw-wise medians and intervals.
#' @param confidence Confidence level; defaults to 0.95.
#' @param mod.values Optional moderator values at which \code{effect.timing} is
#' evaluated, as in \code{\link{ctmaPlot}}: values on the fitted (by default
#' standardised) scale for a continuous and category values for a categorical
#' moderator. Available for \code{ctsemjulia} and Stan fits.
#' @param mod.number Position of the moderator that \code{mod.values} refers to.
#' All other moderators stay at zero on the fitted scale.
#'
#' @details
#' For a drift matrix \eqn{A} the discrete-time effect of construct \eqn{j} on
#' construct \eqn{i} after a lag \eqn{t} is
#' \eqn{f(t) = [\exp(At)]_{ij}}{f(t) = [exp(At)]_ij}: the expected change in
#' \eqn{i} at lag \eqn{t} after a change of one unit in \eqn{j} alone at lag
#' zero. This is the model-implied \emph{total} effect. It includes all indirect
#' and reciprocal paths and is not a function of the single drift parameter
#' \eqn{a_{ij}}{a_ij}; an effect that is only transmitted by a third construct
#' has an OTL although its drift parameter is zero.
#' \describe{
#'   \item{OTL}{The lag \eqn{t \ge 0}{t >= 0} at which \eqn{|f(t)|} is largest.
#'     Of several equal maxima the earliest is reported.}
#'   \item{HTE}{The earliest lag at which \eqn{|f(t)|} reaches half of
#'     \eqn{|f(OTL)|}. It tells how fast an effect builds up.}
#'   \item{HTD}{The time that passes \emph{after the OTL} until \eqn{|f(t)|}
#'     first falls to half of \eqn{|f(OTL)|}. The corresponding lag is
#'     \eqn{OTL + HTD}. It tells how long an effect lasts.}
#' }
#' HTE and HTD are defined relative to the maximum effect. They are not the
#' conventional half-life \eqn{\log(2)/rate}{log(2)/rate} of an exponential
#' process. An oscillating effect may exceed half of its maximum again later;
#' HTD refers to the first time it falls to half.
#'
#' With two constructs, both cross-effects are proportional to the same function
#' of time. OTL, HTE and HTD are then \emph{always identical in both
#' directions}, whatever the data; only the maximum effects differ. Directions
#' can differ in their timing with three or more constructs, and one direction
#' can differ between moderator values.
#'
#' All values are found by numerical root finding on the exact trajectory over
#' all lags, not on a grid. They are \code{NA} when an effect is zero at every
#' lag or when the constructs involved do not form a stable system, so that no
#' finite maximum exists; the column \code{note} gives the reason. It also
#' mentions lags beyond the longest observed interval, which are extrapolations.
#'
#' With \code{CI = TRUE} the complete trajectory and all characteristics are
#' recomputed for every joint draw of the drift matrix. For ML/MAP fits the
#' draws are the approximate transformed draws stored by ctsem (normally
#' Hessian-based); for Bayesian fits they are posterior draws. Draws without a
#' defined OTL are left out of the intervals; \code{computable} is the
#' proportion of usable draws. The note warns when the sign of the maximum
#' effect is uncertain or when a second local maximum competes with the global
#' one, because time intervals are then difficult to interpret. An effect close
#' to zero can have precise time intervals and still be negligible.
#'
#' The functions apply to continuous-time models, the only type that
#' \code{ctmaFit()} estimates.
#'
#' @references Dormann, C., & Griffin, M. A. (2015). Optimal time lags in panel
#' studies. \emph{Psychological Methods, 20}(4), 489-505.
#' \doi{10.1037/met0000041}
#'
#' @seealso \code{\link{ctmaPlot}} with \code{plotTiming = TRUE}
#'
#' @examples
#' # f(t) = t * exp(-t): OTL = 1, HTE = 0.232, HTD = 1.678
#' drift <- matrix(c(-1, 0,
#'                    1, -1), 2, 2, byrow = TRUE)
#' ctmaOTL(driftMat = drift)$effect.timing
#'
#' # V1 affects V3 only through V2: the total effect peaks at 10 * log(2)
#' chain <- matrix(c(-.2,   0,   0,
#'                    .3, -.4,   0,
#'                     0,  .3, -.3), 3, 3, byrow = TRUE)
#' ctmaOTL(driftMat = chain)$effect.timing
#' \dontrun{
#' OTL <- ctmaOTL(ctmaFitFit = CoTiMA::CoTiMAFullFit_6_new)
#' # Fits that store drift draws
#' ctmaOTL(fit, CI = TRUE, confidence = .90)
#' ctmaOTL(fit, CI = TRUE, mod.values = c(-1, 0, 1))
#' }
#'
#' @importFrom OpenMx expm
#' @export ctmaOTL
#'
#' @return A list with the grid (if any), mean drift matrix, maximum absolute
#' cross-effects, and OTLs. The OTL matrices carry the latent variable names as
#' \code{dimnames}, taken from the fit, the supplied drift matrix or the draw
#' array and otherwise set to \code{V1}, \code{V2}, ... The element
#' \code{effect.timing} is a data frame with one row per directed effect:
#' \code{effect}, \code{from}, \code{to}, the signed maximum effect \code{max},
#' \code{otl}, \code{hte}, \code{htd}, the lag \code{end} = OTL + HTD,
#' \code{status} and \code{note}; with \code{mod.values} also \code{moderator}.
#' With \code{CI = TRUE}, it has further columns ending in \code{_lower},
#' \code{_upper} and \code{_median} and the proportion \code{computable}, and
#' the list also contains \code{optimalCrossLagCI}, \code{maxCrossEffectCI},
#' \code{confidence}, \code{nDriftDraws}, and \code{uncertaintySource}.
ctmaOTL <- function(ctmaFitFit = NULL, timeRange = NULL, driftMat = NULL,
                    undoTimeScaling = NULL, digits = 4, CI = FALSE,
                    confidence = .95, mod.values = NULL, mod.number = 1) {
  if (is.null(ctmaFitFit) == is.null(driftMat)) {
    stop("Supply exactly one of 'ctmaFitFit' or 'driftMat'.", call. = FALSE)
  }
  if (!is.logical(CI) || length(CI) != 1L || is.na(CI)) {
    stop("'CI' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(confidence) || length(confidence) != 1L ||
      is.na(confidence) || confidence <= 0 || confidence >= 1) {
    stop("'confidence' must be strictly between zero and one.", call. = FALSE)
  }

  # Latent names travel with the supplied drift matrix or draw array, so the
  # returned OTL matrices say which effect each cell describes. Unlabelled input
  # falls back to the CoTiMA convention V1, V2, ...
  supplied_names <- NULL
  if (is.matrix(driftMat)) {
    supplied_names <- dimnames(driftMat)
  } else if (is.array(driftMat) && length(dim(driftMat)) == 3L) {
    supplied_names <- dimnames(driftMat)[2:3]
  }

  as_drift_array <- function(x) {
    if (is.list(x) && !is.data.frame(x)) {
      if (!length(x) || !all(vapply(x, is.matrix, logical(1)))) {
        stop("Every element of 'driftMat' must be a matrix.", call. = FALSE)
      }
      dims <- vapply(x, function(z) paste(dim(z), collapse = "x"), character(1))
      if (length(unique(dims)) != 1L) {
        stop("All drift matrices must have identical dimensions.", call. = FALSE)
      }
      nr <- nrow(x[[1L]]); nc <- ncol(x[[1L]])
      out <- array(NA_real_, c(length(x), nr, nc))
      for (i in seq_along(x)) out[i, , ] <- x[[i]]
      return(out)
    }
    if (is.array(x) && length(dim(x)) == 3L) return(x)
    NULL
  }

  if (!is.null(mod.values) && is.null(ctmaFitFit)) {
    stop("'mod.values' needs a moderated fit in 'ctmaFitFit'.", call. = FALSE)
  }
  drift_draws <- NULL
  uncertainty_source <- NULL
  longest <- NULL
  # Without a user-defined grid the optimum is searched over all lags.
  on_grid <- !is.null(timeRange)
  if (!is.null(ctmaFitFit)) {
    if (!inherits(ctmaFitFit, "CoTiMAFit")) {
      stop("'ctmaFitFit' must have been created with ctmaFit().", call. = FALSE)
    }
    n.latent <- ctmaFitFit$n.latent
    if (is.null(undoTimeScaling)) {
      undoTimeScaling <- TRUE
      message("'undoTimeScaling' was omitted; original-time units are used.")
    }
    scaleTime <- ctmaFitFit$argumentList$scaleTime
    if (is.null(scaleTime) || !is.finite(scaleTime)) scaleTime <- 1
    longest <- .ctmaTimingLongest(ctmaFitFit)
    if (!is.null(longest) && !isTRUE(undoTimeScaling)) longest <- longest * scaleTime
    stored <- if (is.list(ctmaFitFit$summary)) ctmaFitFit$summary$opt.lag.orig.time else NULL
    if (is.matrix(stored) && nrow(stored) == n.latent) supplied_names <- dimnames(stored)
    driftMat <- if (isTRUE(undoTimeScaling)) {
      matrix(ctmaFitFit$modelResults$DRIFToriginal_time_scale,
             n.latent, n.latent, byrow = TRUE)
    } else {
      matrix(ctmaFitFit$modelResults$DRIFT,
             n.latent, n.latent, byrow = TRUE)
    }
    if (isTRUE(CI)) {
      drift_draws <- ctmaFitFit$studyFitList$stanfit$transformedpars$pop_DRIFT
      # Native ctsemjulia fits store the same joint draws in another layout.
      if (is.null(drift_draws)) drift_draws <- .ctmaTimingDraws(ctmaFitFit)
      if (is.null(drift_draws) || length(dim(drift_draws)) != 3L) {
        stop("CI = TRUE requires transformed DRIFT draws (pop_DRIFT). Refit with uncertainty/transformed draws enabled, or supply multiple drift matrices.",
             call. = FALSE)
      }
      if (isTRUE(undoTimeScaling)) drift_draws <- drift_draws * scaleTime
      method <- tryCatch(.ctmaPointMethod(ctmaFitFit), error = function(e) "unknown")
      uncertainty_source <- if (isTRUE(ctmaFitFit$argumentList$optimize) ||
                                method %in% c("ML", "MAP", "optimized")) {
        "approximate transformed parameter draws"
      } else "posterior transformed parameter draws"
    }
  } else {
    drift_draws <- as_drift_array(driftMat)
    if (!is.null(drift_draws)) {
      if (dim(drift_draws)[2L] != dim(drift_draws)[3L]) {
        stop("Every drift matrix must be square.", call. = FALSE)
      }
      driftMat <- apply(drift_draws, c(2, 3), mean)
      uncertainty_source <- "supplied drift-matrix draws"
    }
    if (!is.matrix(driftMat) || nrow(driftMat) != ncol(driftMat)) {
      stop("'driftMat' must contain one or more square matrices.", call. = FALSE)
    }
    n.latent <- ncol(driftMat); scaleTime <- 1
    if (isTRUE(CI) && is.null(drift_draws)) {
      stop("CI = TRUE needs multiple drift matrices.", call. = FALSE)
    }
  }
  if (on_grid) {
    if (!is.numeric(timeRange) || length(timeRange) < 2L ||
        any(!is.finite(timeRange)) || any(timeRange < 0)) {
      stop("'timeRange' needs at least two finite, non-negative lags.", call. = FALSE)
    }
    timeRange <- sort(unique(timeRange))
  }

  # One consistent label set for the point matrices and the interval arrays.
  latentNames <- if (is.list(supplied_names) &&
                     length(supplied_names) == 2L &&
                     identical(supplied_names[[1L]], supplied_names[[2L]]) &&
                     length(supplied_names[[1L]]) == n.latent &&
                     !anyNA(supplied_names[[1L]]) &&
                     !anyDuplicated(supplied_names[[1L]])) {
    as.character(supplied_names[[1L]])
  } else {
    paste0("V", seq_len(n.latent))
  }

  # Supplied draws without CI = TRUE only define the mean drift matrix.
  timing <- .ctmaTimingTable(driftMat, if (isTRUE(CI)) drift_draws else NULL,
    n.latent, latentNames, confidence, longest)
  cells <- cbind(timing$to, timing$from)

  # The established matrices: lag and absolute size of the maximum, on the
  # user's grid if there is one and over all lags otherwise.
  calculate_otl <- function(drift) {
    lag <- effect <- matrix(NA_real_, n.latent, n.latent)
    for (row in seq_len(n.latent)) for (column in seq_len(n.latent)) {
      if (row != column && drift[row, column] != 0) {
        values <- vapply(timeRange, function(time) {
          OpenMx::expm(drift * time)[row, column]
        }, numeric(1))
        index <- which.max(abs(values))
        lag[row, column] <- timeRange[index]
        effect[row, column] <- abs(values[index])
      }
    }
    list(lag = lag, effect = effect)
  }
  if (on_grid) {
    point <- calculate_otl(driftMat)
    edge <- which(point$lag[cells] == timeRange[length(timeRange)])
    if (length(edge)) {
      warning("The largest effect lies on the upper boundary of 'timeRange' for ",
        paste0(timing$effect[edge], ifelse(is.finite(timing$otl[edge]),
          paste0(" (OTL over all lags: ", signif(timing$otl[edge], 4), ")"),
          " (no OTL over all lags)"), collapse = ", "),
        ". Use a wider grid or omit 'timeRange'.", call. = FALSE)
    }
  } else {
    point <- list(lag = matrix(NA_real_, n.latent, n.latent),
      effect = matrix(NA_real_, n.latent, n.latent))
    ok <- timing$status == "ok"
    point$lag[cells[ok, , drop = FALSE]] <- timing$otl[ok]
    point$effect[cells[ok, , drop = FALSE]] <- abs(timing$max[ok])
  }
  dimnames(point$lag) <- dimnames(point$effect) <- list(latentNames, latentNames)

  result <- list(
    timeRangeUsed = timeRange, driftMatrixUsed = driftMat,
    timeScaleUsed = scaleTime,
    maxCrossEffect = round(point$effect, digits),
    optimalCrossLag = round(point$lag, digits),
    pointEstimateNote = paste(
      "The point OTL is based on the mean estimated drift matrix.",
      "Use CI = TRUE to incorporate parameter uncertainty."
    )
  )
  if (isTRUE(CI)) {
    n_draws <- dim(drift_draws)[1L]
    lag_draws <- effect_draws <- array(NA_real_, c(n_draws, n.latent, n.latent))
    if (on_grid) {
      for (draw in seq_len(n_draws)) {
        one <- calculate_otl(drift_draws[draw, , ])
        lag_draws[draw, , ] <- one$lag
        effect_draws[draw, , ] <- one$effect
      }
    } else {
      each <- attr(timing, "draws")
      for (k in seq_len(nrow(cells))) {
        lag_draws[, cells[k, 1L], cells[k, 2L]] <- each[[k]]$otl
        effect_draws[, cells[k, 1L], cells[k, 2L]] <- abs(each[[k]]$max)
      }
    }
    probs <- c((1 - confidence) / 2, .5, 1 - (1 - confidence) / 2)
    interval <- function(x) {
      out <- apply(x, c(2, 3), stats::quantile, probs = probs,
                   na.rm = TRUE, names = FALSE)
      aperm(out, c(2, 3, 1))
    }
    lag_ci <- interval(lag_draws); effect_ci <- interval(effect_draws)
    dimnames(lag_ci) <- dimnames(effect_ci) <-
      list(latentNames, latentNames, c("lower", "median", "upper"))
    result$optimalCrossLagCI <- round(lag_ci, digits)
    result$maxCrossEffectCI <- round(effect_ci, digits)
    result$confidence <- confidence
    result$nDriftDraws <- n_draws
    result$uncertaintySource <- uncertainty_source
  }

  unit <- if (is.null(ctmaFitFit) || scaleTime == 1) NULL else
    if (isTRUE(undoTimeScaling)) "original time" else
      "fitted time (t_fitted = scaleTime * t_original)"
  notes <- character()
  if (!is.null(mod.values)) {
    factor <- if (isTRUE(undoTimeScaling)) scaleTime else 1
    timing <- .ctmaTimingModerated(ctmaFitFit, mod.values, mod.number, factor,
      isTRUE(CI), n.latent, latentNames, confidence, longest)
    notes <- "Other moderators are held at zero on the fitted scale."
  } else if (!is.null(ctmaFitFit) && (length(ctmaFitFit$argumentList$mod.number) ||
      length(ctmaFitFit$moderatorCoding))) {
    notes <- paste0("Moderated fit: the values hold where every moderator is zero ",
      "on the fitted scale.", if (.ctmaTimingHasEngine(ctmaFitFit))
        " Use 'mod.values' for other values.")
  }
  if (n.latent == 2L) notes <- c(notes, paste(
    "With two constructs OTL, HTE and HTD are always identical in both",
    "directions; only the maximum effects differ."))
  result$effect.timing <- .ctmaTimingClass(timing, digits, confidence, unit,
    if (isTRUE(CI)) dim(drift_draws)[1L] else NULL, notes)
  message("Drift matrix used for the point OTL (mean estimate):")
  print(driftMat)
  result
}

# Timing at given moderator values. The conditional drift matrices come from the
# evaluator that ctmaPlot() uses for its moderator curves (ctsemjulia) or from
# .ctmaTimingStanConditional() (Stan).
.ctmaTimingModerated <- function(fit, mod.values, mod.number, factor, CI,
                                 n.latent, latentNames, confidence, longest) {
  if (!is.numeric(mod.values) || !length(mod.values) || any(!is.finite(mod.values))) {
    stop("'mod.values' must be finite numbers.", call. = FALSE)
  }
  evaluate <- if (.ctmaPlotIsNativePooled(fit))
    suppressMessages(.ctmaPlotNativePooled(fit, mod.number))$modelResults$MODconditional else
    .ctmaTimingStanConditional(fit, mod.number)
  if (!is.function(evaluate)) {
    stop("'mod.values' needs a complete ctsemjulia or Stan fit whose DRIFT is ",
      "moderated. Otherwise supply the conditional drift matrices in 'driftMat'.",
      call. = FALSE)
  }
  points <- evaluate(mod.values)
  draws <- if (CI) evaluate(mod.values, draws = TRUE) else NULL
  if (CI && dim(draws[[1L]])[1L] < 2L) {
    stop("CI = TRUE with 'mod.values' requires stored raw parameter draws.",
      call. = FALSE)
  }
  tables <- lapply(seq_along(mod.values), function(k) {
    table <- .ctmaTimingTable(points[[k]] * factor,
      if (CI) draws[[k]] * factor else NULL, n.latent, latentNames, confidence,
      longest)
    attr(table, "draws") <- NULL
    cbind(moderator = mod.values[k], table)
  })
  do.call(rbind, tables)
}
