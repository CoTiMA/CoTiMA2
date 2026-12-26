# Egger's test and PET-PEESE of ctmaBiG() with the time lag as a covariate, and
# the report of the estimator selected by the PET-PEESE rule.
#
# Short time lags can make both a continuous time drift coefficient and its
# standard error large. Funnel plot asymmetry can then reflect the lags rather
# than publication bias. The logarithm of the mean lag of each study is added
# to the regressions to separate both.

# Mean time lag per study in original time units, NA where it is unknown.
.ctmaBiGMeanLags <- function(x, n) {
  lags <- tryCatch(.ctmaPlotAverageLags(x, n), error = function(e) {
    vapply(seq_len(n), function(i) {
      lag <- if (length(x$studyList) >= i) {
        suppressWarnings(as.numeric(unlist(x$studyList[[i]]$delta_t)))
      } else NULL
      mean(lag[is.finite(lag) & lag > 0])
    }, numeric(1))
  })
  lags[!is.finite(lags)] <- NA_real_
  lags
}

# One regression of the effects on their standard errors (PET) or squared
# standard errors (PEESE), controlling for the centred log lag.
.ctmaBiGLagRegression <- function(effect, predictor, log_lag, weights) {
  stats::coef(summary(stats::lm(effect ~ predictor + log_lag,
    weights = weights)))
}

# Lag-adjusted PET, PEESE and Egger's test for each drift coefficient. The log
# lag is centred at its precision-weighted mean, so the corrected effects refer
# to a study with a typical lag. Returns NULL with a warning if the lags cannot
# be used.
.ctmaBiGLagAdjusted <- function(effects, standard_errors, lags, alpha = .10) {
  parameter_names <- colnames(effects)
  row_names <- c("PET_Drift", "PET_SE", "PEESE_Drift", "PEESE_SE",
    "PET_PEESE_Drift", "PET_PEESE_SE", "Egger's b0", "SE(b0)", "T", "p",
    "log(lag) b", "log(lag) SE", "log(lag) T", "log(lag) p",
    "AnalysedStudies")
  reason <- NULL
  chosen <- p_value <- stats::setNames(rep(NA, length(parameter_names)),
    parameter_names)
  results <- matrix(NA_real_, length(row_names), length(parameter_names),
    dimnames = list(row_names, parameter_names))
  for (j in seq_along(parameter_names)) {
    use <- is.finite(effects[, j]) & is.finite(standard_errors[, j]) &
      standard_errors[, j] > 0 & is.finite(lags)
    effect <- effects[use, j]
    se <- standard_errors[use, j]
    results["AnalysedStudies", j] <- sum(use)
    if (sum(use) < 5L) {
      reason <- "fewer than five studies with a known time lag"
      next
    }
    weights <- 1 / se^2
    log_lag <- log(lags[use])
    if (diff(range(log_lag)) < 1e-8) {
      reason <- "the time lags do not differ between studies"
      next
    }
    log_lag <- log_lag - stats::weighted.mean(log_lag, weights)
    pet <- .ctmaBiGLagRegression(effect, se, log_lag, weights)
    peese <- .ctmaBiGLagRegression(effect, se^2, log_lag, weights)
    if (nrow(pet) < 3L || nrow(peese) < 3L) {
      reason <- "standard errors and time lags are collinear"
      next
    }
    p_value[j] <- pet[1L, 4L]
    chosen[j] <- if (pet[1L, 4L] <= alpha) "PEESE" else "PET"
    selected <- if (identical(chosen[[j]], "PEESE")) peese else pet
    results[, j] <- c(pet[1L, 1:2], peese[1L, 1:2], selected[1L, 1:2],
      pet[2L, ], pet[3L, ], sum(use))
  }
  if (!is.null(reason)) {
    warning("Egger's tests and PET-PEESE adjusted for time lags are ",
      "unavailable for ",
      paste(parameter_names[is.na(results["PET_Drift", ])], collapse = ", "),
      ": ", reason, ".", call. = FALSE)
  }
  if (all(is.na(results["PET_Drift", ]))) return(NULL)
  list(results = results,
    selection = .ctmaBiGPETPEESEChoice(p_value, alpha, chosen))
}

# Report which estimator the PET-PEESE rule selected and how close the decision
# was. PEESE is selected if the PET estimate differs from zero (p <= alpha).
.ctmaBiGPETPEESEChoice <- function(p_value, alpha,
    estimator = ifelse(p_value <= alpha, "PEESE", "PET")) {
  data.frame(Estimator = unname(estimator), PET_p = unname(p_value),
    PETPEESEalpha = alpha, row.names = names(p_value))
}

.ctmaBiGRoundChoice <- function(choice, digits) {
  choice$PET_p <- round(choice$PET_p, digits)
  choice
}
