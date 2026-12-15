# Fields of the stored ctmaFit() summary that the original CoTiMA package and
# the Stan backend have always provided, in their established order. ctmaFit()
# sets `fit <- FALSE` whenever a backend performs the fitting, so the block
# that builds them never runs for native fits; .ctmaNativeLegacySummary()
# rebuilds them from the native engine summary.
.ctmaLegacySummaryFields <- c("model", "scaledTime", "estimates",
  "randomIntercepts", "minus2ll", "n.parameters", "opt.lag.orig.time",
  "opt.lag.scaled.time", "max.effects", "clus.effects", "mod.effects", "message",
  "estimates_original_time_scale", "mod_effects_original_time_scale",
  "clus_effects_original_time_scale", "WEC_estimates_original_time_scale")

# Map a fitted category value back to the value that entered ctmaFit(), so the
# labels match those of Stan fits even after catsToCompare or transfMod.
.ctmaNativeCategoryLabel <- function(value, map) {
  if (is.list(map) && length(map$from) && length(map$to)) {
    hit <- which(abs(map$to - value) < 1e-8)
    if (length(hit) == 1L) return(map$from[hit])
  }
  value
}

# Moderator effects in the layout of the Stan summary: one row per moderator
# predictor and affected parameter, labelled "<name>_on_<parameter>" (or
# "<category>  (category value) of <name>_on_<parameter>"), columns of the
# engine's tipreds table plus Tvalues. Returns NULL without a moderator.
.ctmaNativeModEffects <- function(engine, coding, pointEstimate = "auto") {
  tip <- if (is.list(engine)) engine$tipreds else NULL
  if (is.null(tip) || !length(coding)) return(NULL)
  tip <- as.data.frame(tip, check.names = FALSE)
  labels <- rownames(tip)
  pieces <- list()
  for (m in coding) {
    predictors <- as.character(m$predictors)
    categories <- m$categories
    for (j in seq_along(predictors)) {
      rows <- .ctmaTipredSummaryRows(labels, predictors[j])
      if (!length(rows)) next
      part <- tip[rows, , drop = FALSE]
      suffix <- sub(paste0("^tip_", predictors[j], "_"), "", labels[rows])
      prefix <- if (length(categories) > j) {
        paste0(.ctmaNativeCategoryLabel(categories[j + 1L], m$categoryMap),
          "  (category value) of ", m$name, "_on_")
      } else paste0(m$name, "_on_")
      rownames(part) <- paste0(prefix, suffix)
      pieces[[length(pieces) + 1L]] <- part
    }
  }
  if (!length(pieces)) return(NULL)
  out <- do.call(rbind, pieces)
  out <- out[, !tolower(colnames(out)) %in% c("mean_over_sd", "z"), drop = FALSE]
  out$Tvalues <- tryCatch(.ctmaPointQuotient(out, pointEstimate),
    error = function(e) rep(NA_real_, nrow(out)))
  out
}

# Rebuild the established summary fields for a native pooled fit. Values that
# the stored summary already holds are kept; fields that the native engine
# cannot provide (cluster and WEC effects) are kept as NULL, as in Stan fits
# without clusters, so names(fit$summary) matches the established layout.
.ctmaNativeLegacySummary <- function(summary_list, setup, engine = NULL) {
  if (!is.list(summary_list)) return(summary_list)
  args <- if (is.list(setup$argumentList)) setup$argumentList else list()
  scale <- tryCatch(.ctmaSummaryTimeFactor(list(argumentList = args)),
    error = function(e) NULL)
  pointEstimate <- args$pointEstimate
  if (is.null(pointEstimate)) pointEstimate <- "auto"
  have <- function(name) name %in% names(summary_list)
  put <- function(name, value) {
    if (!have(name)) summary_list[name] <<- list(value)
  }
  put("model", "Model name not specified")
  if (!is.null(scale)) put("scaledTime", scale)
  ri <- args$randomIntercepts
  if (is.null(ri) || isFALSE(ri)) {
    put("randomIntercepts", "Not estimated.")
  } else {
    popsd <- if (is.list(engine)) engine$popsd else NULL
    put("randomIntercepts", list(
      note = "Random intercepts were estimated by the native engine; see summary(fit).",
      popsd = popsd))
  }
  put("clus.effects", NULL)
  mod <- .ctmaNativeModEffects(engine, setup$moderatorCoding, pointEstimate)
  put("mod.effects", mod)
  put("message", NULL)
  if (!is.null(scale)) {
    put("estimates_original_time_scale",
      .ctmaOriginalRateTable(summary_list$estimates, scale))
    put("mod_effects_original_time_scale",
      if (is.null(mod)) NULL else .ctmaScaleDriftSDTable(mod, scale))
  }
  put("clus_effects_original_time_scale", NULL)
  put("WEC_estimates_original_time_scale", list())
  first <- intersect(.ctmaLegacySummaryFields, names(summary_list))
  summary_list[c(first, setdiff(names(summary_list), first))]
}
