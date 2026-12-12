## Common R plotting parameters for ctmaPlot() (requested by Christian on
## 2026-12-12): col, lty, lwd, type and pch, given as arguments instead of the
## older fitAddSpecs list elements (CoTiMAFit$col <- ...). Each parameter is
## recycled over the fitted objects, so with ctmaFitList(fit1, fit2)
## col = c("black", "red") draws fit 1 in black and fit 2 in red; a single value
## applies to every fit. A single moderated fit additionally accepts one value
## per moderator value.
##
## Returns a list with one element per parameter; each is NULL (not supplied)
## or a list with one entry per fitted object (a scalar, or for a single
## moderated fit possibly a vector with one value per moderator value).
.ctmaPlotStyleArgs <- function(args, n.fitted.obj, n.mod.values = NULL) {
  types <- c("l", "p", "b", "o", "c", "s", "S", "h", "n")
  out <- list()
  for (key in names(args)) {
    value <- args[[key]]
    if (is.null(value)) { out[key] <- list(NULL); next }
    if (!length(value) || anyNA(value)) stop(
      "Plot parameter '", key, "' must not be empty or contain NA.", call. = FALSE)
    ok <- switch(key,
      col = is.character(value) || is.numeric(value),
      lty = is.character(value) || (is.numeric(value) && all(value >= 0)),
      lwd = is.numeric(value) && all(is.finite(value)) && all(value > 0),
      type = is.character(value) && all(value %in% types),
      pch = is.character(value) || is.numeric(value),
      TRUE)
    if (!ok) stop("Plot parameter '", key, "' has an invalid value",
      if (key == "type") paste0("; use one of ", paste(dQuote(types, FALSE),
        collapse = ", ")) else "", ".", call. = FALSE)
    n <- length(value)
    if (n == 1L || n == n.fitted.obj) {
      out[[key]] <- lapply(seq_len(n.fitted.obj), function(g)
        value[(g - 1L) %% n + 1L])
    } else if (n.fitted.obj == 1L && !is.null(n.mod.values) && n == n.mod.values) {
      out[[key]] <- list(value)
    } else {
      stop("Plot parameter '", key, "' has ", n, " values, but ",
        n.fitted.obj, " fitted object(s) are plotted",
        if (!is.null(n.mod.values) && n.fitted.obj == 1L)
          paste0(" with ", n.mod.values, " moderator values") else "",
        ". Supply one value, or one per fitted object",
        if (!is.null(n.mod.values) && n.fitted.obj == 1L)
          " or one per moderator value" else "", ".", call. = FALSE)
    }
  }
  out
}

## The h-th value of a style setting, recycled; used where one fit draws
## several curves (primary studies of an init fit, moderator values).
.ctmaPlotPick <- function(value, h) value[(h - 1L) %% length(value) + 1L]
