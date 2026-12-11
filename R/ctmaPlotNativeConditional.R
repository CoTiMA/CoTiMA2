# Conditional DRIFT curves for native pooled fits.
#
# A moderated or study-varying native fit has no single population DRIFT matrix.
# The moderator tables already evaluate the model-implied DRIFT for any TIpred
# profile through ctsem itself (R/ctmaTablesModerator.R), and the plotting code
# reuses the same route instead of substituting an unlabelled reference curve.
#
# The evaluator returns a function that maps moderator values to one DRIFT
# matrix each, so ctmaPlot() can draw one curve per value without knowing how
# the engine computes them.

# Predictors whose effect on DRIFT is switched on in the model.
.ctmaPlotNativeModerators <- function(native, pars, relevant) {
  model <- native$model_spec$model
  predictors <- if (is.null(model)) character() else model$TIpredNames
  effect_cols <- grep("_effect$", names(pars), value = TRUE)
  if (!length(predictors) || !length(effect_cols) || !length(relevant)) return(character())
  active <- effect_cols[vapply(pars[relevant, effect_cols, drop = FALSE],
    function(v) any(v %in% TRUE), logical(1))]
  intersect(sub("_effect$", "", active), predictors)
}

# A function(values) -> list of DRIFT matrices, or NULL when the fit does not
# support a one-dimensional conditional curve.
.ctmaPlotNativeConditional <- function(native, pars, relevant) {
  moderators <- .ctmaPlotNativeModerators(native, pars, relevant)
  # A single moderator defines a curve; two or more would need a grid.
  if (length(moderators) != 1L) return(NULL)
  predictors <- native$model_spec$model$TIpredNames
  raw <- native$estimate$rawposterior
  if (!is.matrix(raw) || !nrow(raw)) raw <- matrix(native$estimate$raw, nrow = 1L)
  if (!length(raw) || !is.numeric(raw) || any(!is.finite(raw))) return(NULL)

  function(values) {
    values <- as.numeric(values)
    if (!length(values) || any(!is.finite(values))) stop(
      "mod.values must be finite numbers for native conditional drift plots.",
      call. = FALSE)
    lapply(values, function(value) {
      # Study contrasts stay at their reference profile; only the moderator
      # varies. mod.values are expressed in fitted (standardized) units, which
      # is the scale ctsem expects for tipreds.
      profile <- matrix(0, nrow = 1L, ncol = length(predictors),
        dimnames = list(NULL, predictors))
      profile[1L, moderators] <- value
      drift <- getFromNamespace(".ctBackendPopArrays", "ctsem")(native,
        samples = raw, tipreds = profile)$pop_DRIFT
      if (length(dim(drift)) != 3L || any(!is.finite(drift))) stop(
        "The native engine did not return a finite conditional DRIFT matrix.",
        call. = FALSE)
      matrix(apply(drift, c(2L, 3L), mean), nrow = dim(drift)[2L])
    })
  }
}
