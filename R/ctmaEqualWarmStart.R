# Name-based start values for an equality refit.
#
# Tying parameters merges their labels ("A_eq_B"), so the constrained raw vector
# contains coordinates the supplied fit does not have. Reusing the supplied
# vector positionally would therefore corrupt the start values, which is why
# ctmaEqual() asks the engine for fresh starts by default. With
# startValuesFromFit = TRUE the supplied estimates are transferred by scientific
# key instead: every constrained label is resolved back to the labels it was
# built from, and the merged coordinate starts at the mean of its components.
# A coordinate that cannot be resolved is an error; there is no positional
# fallback.
.ctmaEqualLabelCandidates <- function(label, lookup) {
  if (label %in% names(lookup)) return(label)
  parts <- strsplit(label, "_eq_", fixed = TRUE)[[1L]]
  # A merged label is resolvable only if every component exists: a constraint
  # that ties a parameter to one the supplied fit does not have describes a
  # different model, and a partial match would silently mis-assign the start.
  if (length(parts) < 2L || !all(parts %in% names(lookup))) return(character())
  parts
}

# TI effects and correlations refer to base parameters by name. When the fit has
# hierarchical study effects the same names also carry population SDs.
.ctmaEqualBaseLookup <- function(lookup) {
  out <- lookup$base
  if (length(lookup$sd)) {
    extra <- lookup$sd[!names(lookup$sd) %in% names(out)]
    out <- c(out, extra)
  }
  out
}

.ctmaEqualLookup <- function(layout, raw) {
  base <- layout$base
  sd <- layout$sd
  cor <- layout$cor
  ti <- layout$ti
  list(
    base = stats::setNames(raw[base$index], base$param),
    sd = stats::setNames(raw[sd$index], sd$param),
    cor = if (nrow(cor)) {
      stats::setNames(raw[cor$index], paste0(cor$a, "|", cor$b))
    } else {
      stats::setNames(numeric(), character())
    },
    ti = if (nrow(ti)) {
      stats::setNames(raw[ti$index], paste0(ti$base, "|", ti$predictor))
    } else {
      stats::setNames(numeric(), character())
    }
  )
}

.ctmaEqualMappedValue <- function(key, lookup) {
  labels <- .ctmaEqualBaseLookup(lookup)
  if (grepl("^base:", key)) {
    label <- sub("^base:", "", key)
    found <- .ctmaEqualLabelCandidates(label, labels)
    if (!length(found)) return(NA_real_)
    return(mean(lookup$base[found]))
  }
  if (grepl("^sd:", key)) {
    label <- sub("^sd:", "", key)
    found <- .ctmaEqualLabelCandidates(label, lookup$sd)
    if (!length(found)) return(NA_real_)
    return(mean(lookup$sd[found]))
  }
  if (grepl("^cor:", key)) {
    parts <- strsplit(sub("^cor:", "", key), "|", fixed = TRUE)[[1L]]
    first <- .ctmaEqualLabelCandidates(parts[1L], labels)
    second <- .ctmaEqualLabelCandidates(parts[2L], labels)
    if (!length(first) || !length(second)) return(NA_real_)
    values <- numeric()
    for (a in first) for (b in second) {
      values <- c(values, lookup$cor[c(paste0(a, "|", b), paste0(b, "|", a))])
    }
    values <- values[is.finite(values)]
    if (!length(values)) return(NA_real_)
    return(mean(values))
  }
  if (grepl("^ti:", key)) {
    parts <- strsplit(sub("^ti:", "", key), "|", fixed = TRUE)[[1L]]
    found <- .ctmaEqualLabelCandidates(parts[1L], labels)
    if (!length(found)) return(NA_real_)
    values <- lookup$ti[paste0(found, "|", parts[2L])]
    values <- values[is.finite(values)]
    if (!length(values)) return(NA_real_)
    return(mean(values))
  }
  NA_real_
}

# Transfer the supplied estimates onto the layout of a constrained refit.
.ctmaEqualWarmStart <- function(source_fit, target_fit) {
  source_layout <- .ctmaRawLayout(source_fit)
  target_layout <- .ctmaRawLayout(target_fit)
  source_raw <- .ctmaRawVector(source_fit)
  target_raw <- .ctmaRawVector(target_fit)
  source_keys <- .ctmaRawLayoutKeys(source_layout)
  target_keys <- .ctmaRawLayoutKeys(target_layout)
  if (length(source_raw) != length(source_keys) || length(target_raw) != length(target_keys))
    stop("The raw parameter layouts do not match their estimates.", call. = FALSE)
  collision <- c(attr(source_keys, "collision"), attr(target_keys, "collision"))
  if (length(collision)) stop(
    "Start values cannot be transferred because TI coefficients overlap other ",
    "parameters: ", paste(unique(collision), collapse = ", "), ".", call. = FALSE)

  lookup <- .ctmaEqualLookup(source_layout, source_raw)
  warm <- vapply(seq_along(target_keys),
    function(i) .ctmaEqualMappedValue(target_keys[i], lookup), numeric(1L))
  names(warm) <- target_keys
  unresolved <- target_keys[!is.finite(warm)]
  if (length(unresolved)) stop(
    "Start values cannot be transferred: ", length(unresolved),
    " constrained coordinate(s) have no counterpart in the supplied fit (",
    paste(utils::head(unresolved, 5L), collapse = ", "),
    if (length(unresolved) > 5L) ", ..." else "", "). The layouts are not ",
    "name-compatible, so ctmaEqual() refuses a positional fallback. Use ",
    "startValuesFromFit = FALSE to request fresh engine starts.", call. = FALSE)

  stats::setNames(as.numeric(warm), target_keys)
}
