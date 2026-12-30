# CoTiMA-level summary fields that the pooled container stores (see
# .ctmaWrapPooledJuliaFit()). Native engine summaries do not contain them, so
# summary() carries them over. Fields stored as NULL are not added.
.ctmaPooledOtlFields <- function(summary_list, answer) {
  if (!is.list(summary_list) || !is.list(answer)) return(answer)
  for (name in c("opt.lag.orig.time", "opt.lag.scaled.time", "max.effects",
      "model", "scaledTime", "randomIntercepts", "mod.effects",
      "estimates_original_time_scale", "mod_effects_original_time_scale")) {
    value <- summary_list[[name, exact = TRUE]]
    if (!is.null(value)) answer[[name]] <- value
  }
  answer
}

# Stan fits carry the parameter table in $summary$estimates, while native engine
# summaries call the same data frame $parmatrices. Store it under
# $summary$estimates as well, so code written against either backend reads the
# same field. The table is built through the point-estimate route that
# summary.CoTiMAPooledJuliaFit() uses, so both report the same values.
# `engine` is only supplied by tests, which cannot instantiate a real fit.
.ctmaNativeEstimateTable <- function(fit, setup, engine = NULL) {
  if (is.null(engine)) {
    engine <- tryCatch(summary(fit, digits = 8), error = function(e) NULL)
  }
  if (!is.list(engine)) return(NULL)
  if (!is.data.frame(engine$parmatrices) && !is.data.frame(engine$estimates)) {
    return(NULL)
  }
  reporting <- fit
  if (is.list(setup$argumentList)) reporting$argumentList <- setup$argumentList
  pointEstimate <- reporting$argumentList$pointEstimate
  if (is.null(pointEstimate)) pointEstimate <- "auto"
  engine <- tryCatch(.ctmaPointSummary(engine, reporting, pointEstimate,
    timeinterval = 1), error = function(e) engine)
  if (is.data.frame(engine$parmatrices)) return(engine$parmatrices)
  if (is.data.frame(engine$estimates)) return(engine$estimates)
  NULL
}

# Keep the engine fit unchanged inside the established pooled CoTiMA container.
.ctmaWrapPooledJuliaFit <- function(fit, setup) {
  if (!is.list(fit) || !is.list(setup)) stop("A native fit and matching setup are required.", call. = FALSE)
  out <- fit
  out$studyFitList <- fit
  for (name in c("data", "ctModel", "ctModelText", "studyList", "emprawList",
      "statisticsList", "moderatorCoding", "referenceSelection", "n.latent", "activeDirectory", "model.type", "plot.type")) {
    value <- setup[[name, exact = TRUE]]
    if (!is.null(value)) out[[name]] <- value
  }
  if (is.null(out$n.latent)) out$n.latent <- setup$ctModel$n.latent
  if (is.null(out$plot.type)) out$plot.type <- "drift"
  if (is.null(out$activeDirectory)) out$activeDirectory <- setup$argumentList$activeDirectory
  out$n.studies <- 1L
  if (!is.list(out$summary)) {
    ll <- fit$estimate$loglik
    if (is.null(ll)) ll <- fit$optimization$loglik
    if (is.null(ll)) ll <- fit$likelihood$julia
    if (is.null(ll)) ll <- NA_real_
    raw <- fit$estimate$raw
    if (is.null(raw)) raw <- fit$coefficients$raw
    out$summary <- list(loglik = as.numeric(ll)[1L],
      minus2ll = -2 * as.numeric(ll)[1L],
      n.parameters = if (is.null(raw)) NA_integer_ else length(raw))
  }
  # ctmaFit() sets `fit <- FALSE` for backend fitting, so its summary block -
  # and with it the optimal time lag (Dormann & Griffin, 2015) and the largest
  # effects - never runs for native fits. Compute them from the native
  # population matrices so summary() reports what the Stan summaries report.
  if (is.null(out$summary$opt.lag.orig.time)) {
    otl <- .ctmaNativeOptimalTimeLag(fit, setup)
    if (!is.null(otl)) {
      for (name in names(otl)) out$summary[[name]] <- otl[[name]]
    }
  }
  # The stored $summary used to carry only likelihood values, so code reading
  # $summary$estimates - as it must for Stan fits - found nothing. Add the
  # parameter table under the Stan name; $parmatrices stays reachable through
  # summary(), which keeps its established engine shape.
  engine <- tryCatch(summary(fit, digits = 8), error = function(e) NULL)
  if (is.null(out$summary$estimates)) {
    table <- .ctmaNativeEstimateTable(fit, setup, engine = engine)
    if (!is.null(table)) out$summary$estimates <- table
  }
  # The original CoTiMA and the Stan backend store further fields - among them
  # estimates_original_time_scale and the moderator effects - which the
  # skipped summary block would have built. Rebuild them in their usual order.
  out$summary <- .ctmaNativeLegacySummary(out$summary, setup, engine)
  out <- .ctmaNativeLegacyResults(out, setup)
  # The wrapper must not inherit an engine class: dispatch and extraction must
  # distinguish the pooled container from its native studyFitList object.
  class(out) <- c("CoTiMAPooledJuliaFit", "CoTiMAFit")
  if (.ctmaSummaryTimeFactor(out) != 1) {
    native_summary <- tryCatch(summary(fit, digits = 8), error = function(e) {
      warning("Could not store original-time results: ", conditionMessage(e),
        call. = FALSE)
      NULL
    })
    if (!is.null(native_summary)) out <- .ctmaStoreOriginalTime(out, "native",
      native_summary)
  }
  out
}

.ctmaPooledJuliaNative <- function(object) {
  # Accepts every pooled shape listed in ctmaStudyFitLayout.R: the fit itself
  # (ctmaFit, ctmaEqual), a list of length one (ctmaAllInvFit) and the nested
  # all-invariant result stored by ctmaPower. A per-study list (ctmaInit) is
  # not a pooled fit and is rejected.
  native <- .ctmaResolveStudyFit(object, study = 1L)
  ok <- !is.null(native) && inherits(native, c("ctJuliaFit", "ctmaJuliaFit"))
  if (ok) {
    bare <- is.list(object) && is.null(object$studyFitList) &&
      !.ctmaIsStudyFitObject(object)
    if (bare || .ctmaStudyFitIsPerStudy(object)) ok <- FALSE
  }
  if (!ok) stop(
    "This pooled object does not contain a supported native Julia fit.", call. = FALSE)
  native
}

#' Methods for pooled Julia CoTiMA fits
#'
#' Pooled Julia results returned by ctmaFit() retain the full native fit in
#' studyFitList. Summaries retain the native fields and additionally report
#' transformed DRIFT and DIFFUSIONcov estimates on the original time scale.
#' Raw parameters and diagnostics are not rescaled. Other methods delegate
#' to the unchanged engine object.
#' @param pointEstimate NULL inherits the fit's policy; auto, mean or mode select the point estimator.
#' @param x,object A pooled Julia CoTiMA fit.
#' @param ... Arguments forwarded to the corresponding native-fit method.
#' @return The native summary plus \code{estimates_fitted_time_scale},
#' \code{estimates_original_time_scale} and \code{time_scale_info}; or the native
#' coefficients or covariance matrix. The stored \code{$summary} element carries
#' \code{loglik}, \code{minus2ll}, \code{n.parameters}, the optimal time lag
#' fields, \code{max.effects} and \code{estimates}, the parameter table that Stan
#' fits have always exposed under that name. \code{summary()} adds
#' \code{effect.timing}, the table of signed maximum effects, optimal time lags
#' and half-times of emergence and decay described in \code{\link{ctmaOTL}}. It further carries the fields of
#' the original CoTiMA summary in their established order: \code{model},
#' \code{scaledTime}, \code{randomIntercepts}, \code{mod.effects},
#' \code{estimates_original_time_scale} (DRIFT and DIFFUSIONcov rows, multiplied by
#' \code{scaleTime}), \code{mod_effects_original_time_scale}, and
#' \code{clus.effects}, \code{message}, \code{clus_effects_original_time_scale}
#' and \code{WEC_estimates_original_time_scale}, which stay empty because the
#' native engine fits neither clusters nor WEC models. The pooled object
#'also carries \code{modelResults} (\code{DRIFT}, \code{DIFFUSION}, \code{T0VAR},
#'\code{CINT}, their original-time versions and \code{MOD}, row-wise point
#'estimates as in Stan fits), \code{parameterNames}, \code{model.type},
#'\code{n.moderators} and \code{invariantDrift}. Native DT intervals retain their fitted
#' time units; \code{time_scale_info} records the corresponding original intervals. Printing
#'   returns the pooled object invisibly.
#' @name pooledJuliaFit
#' @seealso \code{\link{ctmaFit}}, \code{\link{ctmaFitDiagnostics}}
NULL

#' @rdname pooledJuliaFit
#' @export
print.CoTiMAPooledJuliaFit <- function(x, ...) {
  cat("CoTiMA pooled fit; native fit stored in $studyFitList\n")
  print(.ctmaPooledJuliaNative(x), ...)
  invisible(x)
}

#' @rdname pooledJuliaFit
#' @export
summary.CoTiMAPooledJuliaFit <- function(object, ..., pointEstimate = NULL) {
  .ctmaSummaryTimeFactor(object) # Validate metadata before delegating.
  native <- .ctmaPooledJuliaNative(object)
  if (is.null(pointEstimate)) pointEstimate <- object$argumentList$pointEstimate
  if (is.null(pointEstimate)) pointEstimate <- "auto"
  answer <- summary(native, ...)
  reporting <- native
  reporting$argumentList <- object$argumentList
  args <- list(...)
  interval <- if (inherits(native, "ctJuliaFit")) {
    if (is.null(args$timeinterval)) 1 else args$timeinterval
  } else NULL
  answer <- .ctmaPointSummary(answer,reporting,pointEstimate,
    timeinterval=if(is.null(interval)) 1 else interval)
  # The native engine summary has no optimal time lag or largest effects. The
  # pooled container holds the values ctmaFit() computed before the backend
  # dispatch, so report them here as the Stan summaries do.
  answer <- .ctmaPooledOtlFields(object$summary, answer)
  answer <- .ctmaAddEffectTiming(answer, object)
  .ctmaAddSummaryTimeScales(answer, object, "native", interval)
}

#' @rdname pooledJuliaFit
#' @export
coef.CoTiMAPooledJuliaFit <- function(object, ...) {
  stats::coef(.ctmaPooledJuliaNative(object), ...)
}

#' @rdname pooledJuliaFit
#' @export
vcov.CoTiMAPooledJuliaFit <- function(object, ...) {
  stats::vcov(.ctmaPooledJuliaNative(object), ...)
}
