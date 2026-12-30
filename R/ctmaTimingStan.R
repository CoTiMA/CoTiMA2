# Conditional DRIFT matrices of pooled Stan fits.
#
# The counterpart of .ctmaPlotNativeConditional() for fits estimated with the
# Stan backend. The matrices are computed draw by draw on the raw parameter
# scale and then transformed (.ctmaModeratorStanDrift(), which also serves the
# moderator tables), so point estimates and intervals of ctmaOTL() rest on the
# same quantities as ctmaTables().

# Predictor profile of one moderator: the names of its TI predictors and a
# function that maps a user-supplied value onto their fitted coding.
.ctmaTimingStanModerator <- function(fit, engine, mod.number) {
  predictors <- engine$ctstanmodelbase$TIpredNames
  coding <- fit[["moderatorCoding"]]
  if (length(coding)) {
    if (!is.numeric(mod.number) || length(mod.number) != 1L ||
        !mod.number %in% seq_along(coding)) stop(
      "mod.number must select one of the ", length(coding),
      " fitted moderators.", call. = FALSE)
    entry <- coding[[mod.number]]
    names <- as.character(entry$predictors)
    if (!length(names) || !all(names %in% predictors)) stop(
      "The stored moderator coding does not match the fitted TI predictors.",
      call. = FALSE)
    translate <- .ctmaPlotNativeTranslator(coding[mod.number], names)
    if (is.null(translate) && !is.null(entry$categories)) stop(
      "The stored coding of the categorical moderator is incomplete.", call. = FALSE)
    return(list(names = names, code = if (is.null(translate)) identity else translate))
  }

  # Fits of earlier versions store no coding. Their predictors are ordered as
  # study dummies, moderators, clusters. Without clusters the moderators are the
  # last ones. A categorical moderator needs its categories and is not guessed.
  type <- unique(as.character(fit$argumentList$mod.type))
  count <- length(fit$argumentList$mod.number)
  if (!identical(type, "cont") || !count || count > length(predictors) ||
      length(fit$argumentList$cluster)) stop(
    "This fit stores no moderator coding, so 'mod.values' cannot be assigned. ",
    "Refit it with the current version.", call. = FALSE)
  if (!is.numeric(mod.number) || length(mod.number) != 1L ||
      !mod.number %in% seq_len(count)) stop(
    "mod.number must select one of the ", count, " fitted moderators.", call. = FALSE)
  list(names = predictors[length(predictors) - count + mod.number], code = identity)
}

# Whether ctmaOTL() can evaluate this fit at moderator values.
.ctmaTimingHasEngine <- function(fit)
  .ctmaPlotIsNativePooled(fit) || inherits(.ctmaTablesNative(fit), "ctStanFit")

# A function(values, draws = FALSE) with the interface of
# .ctmaPlotNativeConditional(), or NULL if `fit` is no complete Stan fit.
.ctmaTimingStanConditional <- function(fit, mod.number) {
  engine <- .ctmaTablesNative(fit)
  if (is.null(engine) || !inherits(engine, "ctStanFit") ||
      inherits(engine, c("ctJuliaFit", "ctmaJuliaFit")) ||
      is.null(engine$standata) || is.null(engine$ctstanmodelbase)) return(NULL)
  moderator <- .ctmaTimingStanModerator(fit, engine, mod.number)
  predictors <- engine$ctstanmodelbase$TIpredNames
  pars <- engine$ctstanmodelbase$pars
  flags <- intersect(paste0(moderator$names, "_effect"), names(pars))
  if (!any(vapply(pars[pars$matrix == "DRIFT", flags, drop = FALSE],
      function(v) any(v %in% TRUE), logical(1)))) stop(
    "The selected moderator has no effect on DRIFT in this fit.", call. = FALSE)

  raw <- engine$stanfit[["rawposterior", exact = TRUE]]
  if ((is.null(raw) || !length(raw)) && .ctmaTablesStanSampled(engine))
    raw <- getFromNamespace("ctStanRawSamples", "ctsem")(engine)
  raw_point <- as.numeric(engine$stanfit[["rawest", exact = TRUE]])
  if (is.null(raw) || !length(raw)) raw <- matrix(raw_point, nrow = 1L)
  if (!is.matrix(raw) || !is.numeric(raw) || !length(raw) || any(!is.finite(raw))) stop(
    "The fit lacks usable raw parameter draws or a raw estimate.", call. = FALSE)
  # Same choice of point estimate as in the moderator tables and native fits.
  choice <- fit$argumentList$pointEstimate
  use_mode <- !identical(choice, "mean") &&
    .ctmaPointMethod(fit) %in% c("ML", "MAP", "optimized") &&
    length(raw_point) == ncol(raw) && all(is.finite(raw_point))
  if (identical(choice, "mode") && !use_mode) stop(
    "Optimized raw values are unavailable. Use pointEstimate = 'mean'.", call. = FALSE)
  samples <- if (use_mode) matrix(raw_point, nrow = 1L) else raw

  function(values, draws = FALSE) lapply(as.numeric(values), function(value) {
    # All other predictors stay at zero, as in the native evaluator.
    profile <- stats::setNames(numeric(length(predictors)), predictors)
    profile[moderator$names] <- moderator$code(value)
    drift <- .ctmaModeratorStanDrift(engine, if (isTRUE(draws)) raw else samples, profile)
    if (any(!is.finite(drift))) stop(
      "The conditional DRIFT matrix of this Stan fit could not be computed.",
      call. = FALSE)
    if (isTRUE(draws)) drift else
      matrix(apply(drift, c(2L, 3L), mean), nrow = dim(drift)[2L])
  })
}
