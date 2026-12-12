## Curves of the ctsem-style figure: the discrete-time effect j over the
## interval grid, one column per drift profile. A pooled fit carries one drift
## profile; a per-study fit (ctmaInit) carries one per study. Each study is
## returned as its own column, because averaging the study curves would hide
## exactly what an init fit is plotted for.
.ctmaPlotCtsemCurve <- function(drift, discreteDrift, grid, j, profiles = 1L) {
  if (profiles == 1L) {
    return(matrix(vapply(grid, function(t) discreteDrift(drift, t, j), numeric(1)),
      ncol = 1L))
  }
  vapply(seq_len(profiles), function(h) {
    vapply(grid, function(t) discreteDrift(drift(h), t, j), numeric(1))
  }, numeric(length(grid)))
}

## Plot style requested by Christian on 2026-12-10 and specified on 2026-12-11.
## `style = "ctsem"` follows Section 4.7 of the ctsem book ("Plotting
## cross-lagged effects across discrete-time intervals") and the self-made plot
## recipe of its expert section (ChapterBasicModelSpecification.tex, lines 1230
## and 2063). In contrast to the CoTiMA style, which draws one figure per effect
## with the fitted study interval marked by a point, the ctsem style puts all
## requested effects into ONE figure with distinct colours and line types, a
## legend, and an explicitly drawn x-axis.
##
## Deliberate limits of this first step (agreed with Christian on 2026-12-11):
## only `plot.type = "drift"` is supported, the CoTiMA default is unchanged, and
## no uncertainty band is drawn. The book obtains its band from the stored
## draws; that belongs to the second step together with the moderator simple
## slopes of Section 9.3.
.ctmaPlotCtsemDrift <- function(driftForPlot, discreteDrift, n.latent, n.fitted.obj,
    driftNames, usedTimeRange, timeUnit, activeDirectory, saveFilePrefix,
    yLimitsForEffects, plotAutoEffects, plotCrossEffects, autoCols, crossCols,
    moderated = rep(FALSE, n.fitted.obj)) {
  auto <- if (isTRUE(plotAutoEffects)) autoCols else integer(0)
  cross <- if (isTRUE(plotCrossEffects)) crossCols else integer(0)
  cols <- c(auto, cross)
  if (!length(cols)) return(invisible(NULL))

  # Section 9.3 of the ctsem book draws moderator simple slopes, which is the
  # agreed second step. Refuse instead of averaging across moderator values,
  # which would carry no meaning.
  if (any(moderated)) {
    stop("style = \"ctsem\" does not yet draw moderated fits; the simple slopes ",
      "of ctsem book Section 9.3 are the next step. Use style = \"CoTiMA\".",
      call. = FALSE)
  }

  # The book evaluates a fine interval grid starting at 0, where the
  # discrete-time effect is 0 by construction. usedTimeRange starts at the
  # smallest observed step, so extend it downwards and refine it.
  xMax <- max(usedTimeRange, na.rm = TRUE)
  grid <- seq(0, xMax, length.out = 301L)

  # One colour per effect, cycling so that two-latent models get the book's
  # red/blue pair and the reverse effect of the same pair is dashed.
  palette <- c("red", "blue", "darkgreen", "purple", "darkorange", "brown")
  n <- n.latent[[1]]
  effectLabel <- function(g, j) {
    nms <- driftNames[[g]]
    if (length(nms) >= j && !is.na(nms[j]) && nzchar(nms[j])) {
      nm <- nms[j]
      if (grepl("to", nm, fixed = TRUE)) return(sub("to", " -> ", nm, fixed = TRUE))
      return(nm)
    }
    # Position j counts the DRIFT matrix row by row; cell [row, col] is the
    # effect of V<col> on V<row>.
    row <- ceiling(j / n); col <- j - (row - 1L) * n
    paste0("V", col, " -> V", row)
  }
  driftAt <- function(g) function(h) .ctmaPlotDriftAt(driftForPlot[[g]], h, n)

  curves <- list()
  for (g in seq_len(n.fitted.obj)) {
    np <- if (is.list(driftForPlot[[g]]) && !is.matrix(driftForPlot[[g]])) {
      length(driftForPlot[[g]])
    } else 1L
    curves[[g]] <- lapply(cols, function(j) .ctmaPlotCtsemCurve(
      drift = if (np == 1L) driftAt(g)(1L) else driftAt(g),
      discreteDrift = discreteDrift, grid = grid, j = j, profiles = np))
  }

  # Shared y range over every fitted object and every requested effect.
  values <- unlist(curves); values <- values[is.finite(values)]
  if (length(yLimitsForEffects) >= 2L) {
    ylo <- yLimitsForEffects[1]; yhi <- yLimitsForEffects[2]
  } else if (!length(values)) {
    ylo <- -1; yhi <- 1
  } else {
    span <- range(values); pad <- max(.1 * diff(span), 1e-6)
    ylo <- span[1] - pad; yhi <- span[2] + pad
  }

  kind <- if (length(auto) && length(cross)) "Drift" else
    if (length(cross)) "Cross-lagged" else "Autoregressive"
  main <- paste0("Discrete-time ", kind, " Effects")

  profiles <- vapply(seq_len(n.fitted.obj), function(g) {
    if (is.list(driftForPlot[[g]]) && !is.matrix(driftForPlot[[g]])) {
      length(driftForPlot[[g]])
    } else 1L
  }, integer(1))

  # All fitted objects share ONE figure, as the book does. A fit is told apart
  # by its line type so that the same effect stays comparable across fits.
  # Per-study fits draw one thin, translucent line per study; a pooled fit
  # draws one thick line, so that it stays visible on top of the studies.
  fitLty <- rep(seq_len(3L), length.out = n.fitted.obj)
  fitLwd <- ifelse(profiles > 1L, 1.2, 3)
  graphics::plot(NA, xlim = range(grid), ylim = c(ylo, yhi),
    xlab = paste0("Time Interval in ", timeUnit),
    ylab = paste0("Discrete-time ", kind, " Effect"),
    main = main, xaxt = "n", bty = "n")
  ticks <- pretty(range(grid), n = 6)
  graphics::axis(side = 1, at = ticks, labels = format(ticks, trim = TRUE))

  legendCols <- character(0); legendLty <- integer(0); legendLabels <- character(0)
  for (i in seq_along(cols)) {
    j <- cols[i]
    col <- palette[(i - 1L) %% length(palette) + 1L]
    # Reverse cross effects get a dashed line, as in the book. With several
    # fits in one figure the line type has to separate the fits instead.
    lty <- if (n.fitted.obj == 1L && j %in% cross &&
      which(cross == j) %% 2L == 0L) 2L else 1L
    # Per-study fits first, so that pooled curves are drawn on top.
    for (g in order(profiles, decreasing = TRUE)) {
      lineCol <- if (profiles[g] > 1L) grDevices::adjustcolor(col, alpha.f = .6) else col
      graphics::matlines(grid, curves[[g]][[i]], col = lineCol, lwd = fitLwd[g],
        lty = if (n.fitted.obj > 1L) fitLty[g] else lty)
    }
    legendCols <- c(legendCols, col)
    legendLty <- c(legendLty, lty)
    legendLabels <- c(legendLabels, effectLabel(1L, j))
  }
  graphics::legend("topright", legend = legendLabels, col = legendCols,
    lty = legendLty, lwd = 3, bty = "n", cex = .85)
  fitLabels <- ifelse(profiles > 1L, paste0(profiles, " studies"), "pooled")
  if (n.fitted.obj > 1L) {
    graphics::legend("bottomright",
      legend = paste0("fit ", seq_len(n.fitted.obj), " (", fitLabels, ")"),
      lty = fitLty, lwd = fitLwd, bty = "n", cex = .85)
  }
  notes <- character(0)
  if (any(profiles > 1L)) {
    notes <- c(notes, "thin lines: one per primary study")
  }
  if (n.fitted.obj > 1L) notes <- c(notes, paste0(n.fitted.obj, " fits"))
  if (length(notes)) {
    graphics::mtext(paste(notes, collapse = "; "), side = 3, line = .1, cex = .75)
  }

  .ctmaPlotSave(file.path(activeDirectory,
    paste0(saveFilePrefix, " Discrete-time ", kind, " Effects.png")))
  invisible(NULL)
}
