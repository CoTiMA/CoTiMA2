# Shared description of a pooled fit's raw parameter coordinates.
#
# Several parts of CoTiMA2 need to know which raw coordinate corresponds to
# which scientific parameter: ctmaParMap() labels them, ctmaOptimizeFit()
# reuses them as start values, and the systematic search compares layouts across
# candidate fits. This file is the single place where the native ctsemjulia and
# the ctsem stan layouts are interpreted.
#
# The helper describes the layout only. It never reads or requires estimates, so
# it also works for the synthetic skeletons the systematic search builds, and it
# applies no policy: each caller rejects the layouts it cannot handle and keeps
# its own message for that. Structural problems (missing tables, unusable
# indices) are reported here.
#
# Returned components, all indexed by position in the raw parameter vector:
#   backend  "ctsemjulia" or "stan"
#   n        total number of raw coordinates
#   base     data.frame(index, param, matrix, row, col, transform)
#   sd       data.frame(index, param)                 population SDs
#   cor      data.frame(index, a, b)                  population correlations
#   ti       data.frame(index, base_index, base_position, base, predictor)
.ctmaRawLayoutStop <- function(...) stop(..., call. = FALSE)

.ctmaRawLayoutEmpty <- function() {
  list(
    base = data.frame(index = integer(), param = character(),
      stringsAsFactors = FALSE),
    sd = data.frame(index = integer(), param = character(),
      stringsAsFactors = FALSE),
    cor = data.frame(index = integer(), a = character(), b = character(),
      stringsAsFactors = FALSE),
    ti = data.frame(index = integer(), base_index = integer(),
      base_position = integer(), base = character(), predictor = character(),
      stringsAsFactors = FALSE)
  )
}

.ctmaRawLayoutWidth <- function(layout) {
  candidates <- c(layout$base$index, layout$sd$index, layout$cor$index,
    layout$ti$index)
  candidates <- candidates[!is.na(candidates)]
  if (!length(candidates)) return(0L)
  as.integer(max(candidates))
}

# Scientific keys of a layout, in raw-vector order. NA marks a coordinate the
# layout does not describe. A TI coefficient that would overwrite a different
# base key is reported in the "collision" attribute instead of being applied,
# so each caller keeps its own message for that case.
.ctmaRawLayoutKeys <- function(layout) {
  keys <- rep(NA_character_, layout$n)
  if (nrow(layout$base)) keys[layout$base$index] <-
    paste0("base:", layout$base$param)
  if (nrow(layout$sd)) keys[layout$sd$index] <-
    paste0("sd:", layout$sd$param)
  if (nrow(layout$cor)) keys[layout$cor$index] <-
    paste0("cor:", layout$cor$a, "|", layout$cor$b)
  collision <- character()
  if (nrow(layout$ti)) for (i in seq_len(nrow(layout$ti))) {
    key <- paste0("ti:", layout$ti$base[i], "|", layout$ti$predictor[i])
    at <- layout$ti$index[i]
    if (!is.na(keys[at]) && !identical(keys[at], key)) {
      collision <- c(collision, key)
    } else {
      keys[at] <- key
    }
  }
  attr(keys, "collision") <- collision
  keys
}

# Raw point estimates of a pooled fit, in the order the layout describes.
.ctmaRawVector <- function(fit) {
  pooled <- .ctmaOptimizeNative(fit)
  raw <- if (inherits(pooled, "ctJuliaFit")) {
    pooled$estimate$raw
  } else {
    pooled$stanfit$rawest
  }
  if (!is.numeric(raw) || !length(raw)) .ctmaRawLayoutStop(
    "The pooled fit retains no raw point estimates.")
  as.numeric(raw)
}



.ctmaRawLayoutNative <- function(spec) {
  table <- spec$parameter_table
  if (!is.data.frame(table) || !all(c("parnumber", "param") %in% names(table)))
    .ctmaRawLayoutStop("Native Julia parameter layout is unavailable.")

  usable <- !is.na(table$parnumber) & table$parnumber > 0L &
    !is.na(table$param)
  # An empty result is left to the caller, which knows the message that fits its
  # contract (ctmaParMap reports a table without free parameters, the systematic
  # search reports incomplete raw coordinates).
  # Evaluation matrices (JAx, Jy) repeat substantive cells, so the first row per
  # parnumber defines the scientific parameter.
  rows <- which(usable)
  rows <- rows[!duplicated(table$parnumber[rows])]
  rows <- rows[order(table$parnumber[rows])]

  out <- .ctmaRawLayoutEmpty()
  out$backend <- "ctsemjulia"
  empty <- rep(NA, length(rows))
  out$base <- data.frame(
    index = as.integer(table$parnumber[rows]),
    param = as.character(table$param[rows]),
    matrix = if ("matrix" %in% names(table)) {
      as.character(table$matrix[rows])
    } else rep(NA_character_, length(rows)),
    row = if ("row" %in% names(table)) {
      as.integer(table$row[rows])
    } else as.integer(empty),
    col = if ("col" %in% names(table)) {
      as.integer(table$col[rows])
    } else as.integer(empty),
    transform = if ("transform" %in% names(table)) {
      as.character(table$transform[rows])
    } else rep(NA_character_, length(rows)),
    stringsAsFactors = FALSE
  )

  levels <- spec$laplace$levels
  if (length(levels) > 1L) .ctmaRawLayoutStop(
    "More than one hierarchical study-effect block cannot be described by a ",
    "single raw parameter layout.")
  if (length(levels)) {
    level <- levels[[1L]]
    k <- length(level$re_index)
    if (length(level$load_index) ||
        (!is.null(level$rank) && level$rank != k)) .ctmaRawLayoutStop(
      "Reduced-rank population covariance is not supported by systematic ",
      "start mapping.")
    labels <- out$base$param[match(as.integer(level$re_index), out$base$index)]

    sd_index <- as.integer(level$sd_index)
    keep <- !is.na(sd_index) & sd_index > 0L
    if (length(sd_index) && any(keep)) out$sd <- data.frame(
      index = sd_index[keep], param = labels[keep], stringsAsFactors = FALSE)

    pairs <- which(lower.tri(diag(k)), arr.ind = TRUE)
    pairs <- pairs[order(pairs[, 2L], pairs[, 1L]), , drop = FALSE]
    cor_index <- as.integer(level$cor_index)
    if (length(cor_index) && length(cor_index) == nrow(pairs)) {
      keep <- !is.na(cor_index) & cor_index > 0L
      if (any(keep)) out$cor <- data.frame(
        index = cor_index[keep],
        a = labels[pairs[keep, 1L]],
        b = labels[pairs[keep, 2L]],
        stringsAsFactors = FALSE)
    }
  }

  effects <- spec$ti_effects
  if (is.data.frame(effects) && nrow(effects)) {
    needed <- c("coefficient", "parameter", "predictor")
    missing <- needed[!needed %in% names(effects)]
    if (length(missing)) .ctmaRawLayoutStop(
      "The native fit lacks TI-effect table columns: ",
      paste(missing, collapse = ", "), ".")
    base_index <- as.integer(effects$parameter)
    position <- match(base_index, out$base$index)
    out$ti <- data.frame(
      index = effects$coefficient,
      base_index = base_index,
      base_position = position,
      base = out$base$param[position],
      predictor = as.character(spec$TIpredNames)[as.integer(effects$predictor)],
      stringsAsFactors = FALSE
    )
  }

  out$n <- .ctmaRawLayoutWidth(out)
  out
}


.ctmaRawLayoutStan <- function(fit) {
  data <- fit$standata
  pars <- fit$ctstanmodel$pars
  if (!is.data.frame(pars) || is.null(data$matsetup) ||
      nrow(pars) != nrow(data$matsetup)) .ctmaRawLayoutStop(
    "Stan generated parameter layout is unavailable.")

  out <- .ctmaRawLayoutEmpty()
  out$backend <- "stan"
  index <- as.integer(data$matsetup[, 3L])
  usable <- which(index > 0L & !is.na(pars$param))
  # Evaluation matrices (JAx, Jy) repeat substantive cells, so the first row per
  # raw index defines the scientific parameter, exactly as in the native branch.
  usable <- usable[!duplicated(index[usable])]
  usable <- usable[order(index[usable])]
  out$base <- data.frame(
    index = index[usable],
    param = as.character(pars$param[usable]),
    matrix = if ("matrix" %in% names(pars)) {
      as.character(pars$matrix[usable])
    } else rep(NA_character_, length(usable)),
    row = if ("row" %in% names(pars)) {
      as.integer(pars$row[usable])
    } else rep(NA_integer_, length(usable)),
    col = if ("col" %in% names(pars)) {
      as.integer(pars$col[usable])
    } else rep(NA_integer_, length(usable)),
    transform = rep(NA_character_, length(usable)),
    stringsAsFactors = FALSE
  )

  nparams <- as.integer(data$nparams)[1L]
  nvarying <- as.integer(data$nindvarying)[1L]
  noffdiag <- as.integer(data$nindvaryingoffdiagonals)[1L]
  labels <- out$base$param[
    match(as.integer(data$indvaryingindex), out$base$index)]
  if (nvarying) {
    if (noffdiag != nvarying * (nvarying - 1L) / 2L) .ctmaRawLayoutStop(
      "Nonstandard Stan population covariance layout is not supported.")
    out$sd <- data.frame(index = nparams + seq_len(nvarying), param = labels,
      stringsAsFactors = FALSE)
    pairs <- which(lower.tri(diag(nvarying)), arr.ind = TRUE)
    pairs <- pairs[order(pairs[, 2L], pairs[, 1L]), , drop = FALSE]
    out$cor <- data.frame(
      index = nparams + nvarying + seq_len(nrow(pairs)),
      a = labels[pairs[, 1L]],
      b = labels[pairs[, 2L]],
      stringsAsFactors = FALSE
    )
  }

  effects <- data$TIPREDEFFECTsetup
  if (length(effects) && any(effects > 0)) {
    cells <- which(effects > 0, arr.ind = TRUE)
    offset <- nparams + nvarying + noffdiag
    # TIPREDEFFECTsetup rows index the free base parameters in raw order, not the
    # rows of matsetup, so they are resolved through the base table by position.
    if (any(cells[, 1L] > nrow(out$base))) .ctmaRawLayoutStop(
      "The Stan TI-effect table refers to unavailable base parameters.")
    base_index <- out$base$index[cells[, 1L]]
    out$ti <- data.frame(
      index = offset + effects[cells],
      base_index = base_index,
      base_position = cells[, 1L],
      base = out$base$param[cells[, 1L]],
      predictor = fit$ctstanmodelbase$TIpredNames[cells[, 2L]],
      stringsAsFactors = FALSE
    )
  }

  out$n <- .ctmaRawLayoutWidth(out)
  out
}

# Dispatch on the pooled fit. Accepts a ctma fit object or the pooled fit itself.
.ctmaRawLayout <- function(fit) {
  pooled <- .ctmaOptimizeNative(fit)
  if (inherits(pooled, "ctJuliaFit")) {
    return(.ctmaRawLayoutNative(pooled$model_spec))
  }
  if (inherits(pooled, "ctStanFit")) return(.ctmaRawLayoutStan(pooled))
  .ctmaRawLayoutStop(
    "The raw parameter layout is available for stan and native ctsemjulia ML ",
    "fits; bundled julia fits keep their own start mapping.")
}
