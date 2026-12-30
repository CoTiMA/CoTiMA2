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
# support a one-dimensional conditional curve. `coding` is the fit's stored
# moderator coding; it is needed because a categorical moderator is supplied as
# original category values but has to reach the engine as the coded TI
# predictor it was fitted with.
#
# `pointEstimate` and `method` follow the moderator tables
# (ctmaTables(moderatorProfiles = ...)) and summary(): for ML/MAP fits with a
# retained optimum the curve is the model-implied DRIFT at the optimized raw
# vector (the mode, as for unmoderated curves, which use
# population_matrices$DRIFT); otherwise, or with pointEstimate = "mean", it is
# the mean of the DRIFT matrices over the stored raw draws. Before 0.17.3 the
# draws were always averaged, so moderated curves did not match the tables.
.ctmaPlotNativeConditional <- function(native, pars, relevant, coding = NULL,
    pointEstimate = "auto", method = NULL, mod.number = 1L) {
  moderators <- .ctmaPlotNativeModerators(native, pars, relevant)
  if (!length(moderators)) return(NULL)
  coded_predictors <- lapply(coding, `[[`, "predictors")
  if (all(moderators %in% unlist(coded_predictors))) {
    # The curve varies the moderator selected by mod.number; the others stay at
    # zero on the fitted scale.
    if (!is.numeric(mod.number) || length(mod.number) != 1L ||
        !mod.number %in% seq_along(coding)) stop(
      "mod.number must select one of the ", length(coding),
      " fitted moderators.", call. = FALSE)
    moderators <- as.character(coded_predictors[[mod.number]])
  } else if (length(moderators) != 1L) {
    # Without a stored coding, or with study or cluster effects on DRIFT, the
    # predictors cannot be assigned to a single moderator.
    return(NULL)
  }
  predictors <- native$model_spec$model$TIpredNames
  raw <- native$estimate$rawposterior
  if (!is.matrix(raw) || !nrow(raw)) raw <- matrix(native$estimate$raw, nrow = 1L)
  if (!length(raw) || !is.numeric(raw) || any(!is.finite(raw))) return(NULL)
  translate <- .ctmaPlotNativeTranslator(coding, moderators)
  pointEstimate <- .ctmaPointChoice(if (is.null(pointEstimate)) "auto" else pointEstimate)
  if (is.null(method)) method <- tryCatch(.ctmaPointMethod(native),
    error = function(e) "unknown")
  raw_point <- native$estimate$raw
  point_available <- method %in% c("ML", "MAP", "optimized") &&
    is.numeric(raw_point) && length(raw_point) == ncol(raw) &&
    all(is.finite(raw_point))
  if (identical(pointEstimate, "mode") && !point_available) stop(
    "Optimized raw values are unavailable for these moderator curves. ",
    "Use pointEstimate = 'mean'.", call. = FALSE)
  use_mode <- point_available && !identical(pointEstimate, "mean")
  samples <- if (use_mode) matrix(as.numeric(raw_point), nrow = 1L) else raw

  # `draws = TRUE` returns one array draws x rows x columns per value instead of
  # the point estimate; ctmaOTL() uses it for intervals at moderator values.
  evaluate <- function(values, draws = FALSE) {
    values <- as.numeric(values)
    if (!length(values) || any(!is.finite(values))) stop(
      "mod.values must be finite numbers for native conditional drift plots.",
      call. = FALSE)
    lapply(values, function(value) {
      # Study contrasts stay at their reference profile; only the moderator
      # varies. Continuous mod.values are expressed in fitted (standardized)
      # units, which is the scale ctsem expects for tipreds. Categorical values
      # are original category labels and are translated to that scale here.
      coded <- if (is.null(translate)) value else translate(value)
      profile <- matrix(0, nrow = 1L, ncol = length(predictors),
        dimnames = list(NULL, predictors))
      profile[1L, moderators] <- coded
      drift <- getFromNamespace(".ctBackendPopArrays", "ctsem")(native,
        samples = if (isTRUE(draws)) raw else samples, tipreds = profile)$pop_DRIFT
      if (length(dim(drift)) != 3L || any(!is.finite(drift))) stop(
        "The native engine did not return a finite conditional DRIFT matrix.",
        call. = FALSE)
      if (isTRUE(draws)) return(drift)
      matrix(apply(drift, c(2L, 3L), mean), nrow = dim(drift)[2L])
    })
  }
  attr(evaluate, "pointEstimate") <- if (use_mode) "mode" else "mean"
  evaluate
}

# Original category values of a fitted categorical moderator, read from the
# stored moderator coding.
#
# `categories` holds the fitted values, i.e. what the engine saw. When
# catsToCompare or transfMod changed the values, the coding also stores a
# category map and the original values are returned here, so the default
# mod.values are the values a user knows.
.ctmaPlotNativeCategoryValues <- function(fit, mod.number) {
  coding <- fit[["moderatorCoding"]]
  if (!length(coding) || !is.numeric(mod.number) || length(mod.number) != 1L ||
      !is.finite(mod.number) || mod.number != floor(mod.number) ||
      mod.number < 1L || mod.number > length(coding)) return(numeric())
  entry <- coding[[mod.number]]
  map <- entry[["categoryMap"]]
  if (length(map) && length(map[["from"]])) {
    values <- suppressWarnings(as.numeric(map[["from"]]))
    return(sort(values[is.finite(values)]))
  }
  categories <- entry[["categories"]]
  if (is.null(categories)) return(numeric())
  values <- suppressWarnings(as.numeric(categories))
  # A contrast puts the compared categories first.
  sort(values[is.finite(values)])
}

# Map original category values onto the coded TI predictors (one dummy per
# category except the reference) of a categorical moderator. Returns NULL for continuous moderators, whose mod.values are
# already expressed in fitted (standardized) units.
.ctmaPlotNativeTranslator <- function(coding, moderator) {
  if (!length(coding) || !length(moderator)) return(NULL)
  candidates <- Filter(function(entry) {
    !is.null(entry[["categories"]]) &&
      identical(as.character(entry[["predictors"]]), as.character(moderator))
  }, coding)
  if (length(candidates) != 1L) return(NULL)
  entry <- candidates[[1L]]
  categories <- suppressWarnings(as.numeric(entry[["categories"]]))
  center <- entry[["center"]]
  if (length(categories) < 2L || any(!is.finite(categories)) ||
      !is.numeric(center) || length(center) != length(categories) - 1L ||
      any(!is.finite(center)))
    return(NULL)
  # catsToCompare and transfMod change the values the engine sees, so the coding
  # may carry the input-to-fitted pairs. Both scales are accepted below.
  map <- entry[["categoryMap"]]
  from <- if (length(map) && length(map[["from"]]))
    suppressWarnings(as.numeric(map[["from"]])) else numeric()
  to <- if (length(map) && length(map[["to"]]))
    suppressWarnings(as.numeric(map[["to"]])) else numeric()
  if (length(from) != length(to)) {
    from <- numeric()
    to <- numeric()
  }
  function(value) {
    fitted <- value
    if (length(from)) {
      hit <- match(value, from)
      if (!is.na(hit)) fitted <- to[hit]
    }
    if (is.na(match(fitted, categories))) stop(
      "mod.values must name fitted categories of the moderator (",
      paste(categories, collapse = ", "), ")",
      if (length(from)) paste0(" or the original values (",
        paste(from, collapse = ", "), ")") else "",
      ", not arbitrary predictor values.", call. = FALSE)
    # The reference category has all dummies at zero; every other category sets
    # its own dummy to one. ctmaFit() centres the dummies, so the engine expects
    # the centred coding rather than the raw dummy.
    as.numeric(fitted == categories[-1L]) - center
  }
}
