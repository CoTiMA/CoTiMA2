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

# One full matrix of the native estimate table as a row-wise vector, the layout
# of modelResults in every other CoTiMA fit (V1toV1, V2toV1, V1toV2, V2toV2).
# Returns NULL unless every cell is present exactly once.
.ctmaNativeMatrixVector <- function(table, name, n, column, symmetric = FALSE) {
  rows <- which(as.character(table$matrix) == name)
  if (!length(rows) || !column %in% names(table)) return(NULL)
  index <- cbind(as.integer(table$row[rows]), as.integer(table$col[rows]))
  if (anyNA(index) || any(index < 1L | index > n) ||
      anyDuplicated(data.frame(index))) return(NULL)
  value <- matrix(NA_real_, n, n)
  value[index] <- as.numeric(table[[column]][rows])
  if (symmetric) {
    missing <- is.na(value)
    value[missing] <- t(value)[missing]
  }
  if (anyNA(value)) return(NULL)
  as.numeric(t(value))
}

# Parameter labels of one model matrix, row-wise; a symmetric matrix takes the
# label of the lower triangle for both cells, as parameterNames always did.
.ctmaNativeMatrixLabels <- function(pars, name, n, symmetric = FALSE) {
  if (!is.data.frame(pars) || !all(c("matrix", "row", "col", "param") %in% names(pars)))
    return(NULL)
  rows <- which(as.character(pars$matrix) == name)
  if (!length(rows)) return(NULL)
  label <- matrix(NA_character_, n, n)
  for (k in rows) {
    r <- as.integer(pars$row[k]); c <- as.integer(pars$col[k])
    if (!is.na(r) && !is.na(c) && r <= n && c <= n) label[r, c] <- as.character(pars$param[k])
  }
  if (symmetric) {
    upper <- upper.tri(label) & is.na(label)
    label[upper] <- t(label)[upper]
  }
  as.character(t(label))
}

# Top-level elements that Stan pooled fits and the original CoTiMA carry but
# native pooled fits lacked: modelResults, parameterNames, model.type,
# n.moderators and invariantDrift. Stored values are never overwritten.
# ctmaPlot() rebuilds modelResults on its own plotting copy of a native fit, so
# the moderator adapter (MODconditional) is unaffected by the stored MOD table;
# the ctma_native_pooled attribute keeps that route for fits without class.
.ctmaNativeLegacyResults <- function(out, setup) {
  args <- if (is.list(setup$argumentList)) setup$argumentList else list()
  n <- suppressWarnings(as.integer(out$n.latent)[1L])
  table <- out$summary$estimates
  if (is.null(out$model.type)) out$model.type <- "ct"
  if (is.null(out$n.moderators)) out$n.moderators <- length(args$mod.number)
  if (!"invariantDrift" %in% names(out)) out["invariantDrift"] <- list(args$invariantDrift)
  pars <- if (is.list(out$ctModel)) out$ctModel$pars else NULL
  if (is.null(out$parameterNames) && !is.na(n)) {
    names <- list(DRIFT = .ctmaNativeMatrixLabels(pars, "DRIFT", n),
      DIFFUSION = .ctmaNativeMatrixLabels(pars, "DIFFUSION", n, TRUE),
      T0VAR = .ctmaNativeMatrixLabels(pars, "T0VAR", n, TRUE))
    names <- Filter(Negate(is.null), names)
    if (length(names)) out$parameterNames <- names
  }
  if (is.null(out$modelResults) && is.data.frame(table) && !is.na(n) &&
      all(c("matrix", "row", "col") %in% names(table))) {
    pointEstimate <- args$pointEstimate
    if (is.null(pointEstimate)) pointEstimate <- "auto"
    column <- tryCatch(.ctmaPointColumn(table, pointEstimate),
      error = function(e) NULL)
    if (is.null(column)) return(out)
    scale <- tryCatch(.ctmaSummaryTimeFactor(list(argumentList = args)),
      error = function(e) 1)
    latent <- .ctmaNativeLatentNames(out$studyFitList, setup, n)
    if (is.null(latent)) latent <- paste0("eta", seq_len(n))
    cells <- expand.grid(col = seq_len(n), row = seq_len(n))
    driftNames <- paste0("DRIFT V", cells$col, "toV", cells$row)
    diffNames <- ifelse(cells$row == cells$col, paste0("diff_", latent[cells$row]),
      paste0("diff_", latent[cells$row], "_", latent[cells$col]))
    named <- function(x, labels) if (is.null(x)) NULL else stats::setNames(x, labels)
    drift <- named(.ctmaNativeMatrixVector(table, "DRIFT", n, column), driftNames)
    diffusion <- named(.ctmaNativeMatrixVector(table, "DIFFUSIONcov", n, column, TRUE),
      diffNames)
    t0var <- named(.ctmaNativeMatrixVector(table, "T0cov", n, column, TRUE),
      paste0("V", cells$col, "toV", cells$row))
    cint <- table[as.character(table$matrix) == "CINT", , drop = FALSE]
    cint <- if (nrow(cint)) as.numeric(cint[[column]][order(cint$row)]) else NULL
    out$modelResults <- list(
      DRIFToriginal_time_scale = if (is.null(drift)) NULL else drift * scale,
      DIFFUSIONoriginal_time_scale = if (is.null(diffusion)) NULL else diffusion * scale,
      T0VAR = t0var, CINT = cint,
      MOD = out$summary$mod_effects_original_time_scale,
      CLUS = NULL, DRIFT = drift, DIFFUSION = diffusion,
      DRIFTCoeffViaWECMean = list(), DRIFTCoeffViaWECSD = list())
    # Lets ctmaPlot() recognise the native fit even after it lost its class.
    attr(out$modelResults, "ctma_native_pooled") <- TRUE
  }
  out
}
