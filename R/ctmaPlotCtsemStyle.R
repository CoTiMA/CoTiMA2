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
    moderated = rep(FALSE, n.fitted.obj), modValues = NULL, styleArgs = list(),
    plotTiming = FALSE) {
  auto <- if (isTRUE(plotAutoEffects)) autoCols else integer(0)
  cross <- if (isTRUE(plotCrossEffects)) crossCols else integer(0)
  cols <- c(auto, cross)
  if (!length(cols)) return(invisible(NULL))

  # The book evaluates a fine interval grid starting at 0, where the
  # discrete-time effect is 0 by construction. usedTimeRange starts at the
  # smallest observed step, so extend it downwards and refine it.
  xMax <- max(usedTimeRange, na.rm = TRUE)
  grid <- seq(0, xMax, length.out = 301L)

  # Section 9.3 of the ctsem book draws moderator simple slopes: one figure per
  # effect, one line per moderator value. Averaging across moderator values
  # would carry no meaning, and moderator lines of several fits in one figure
  # could not be told apart, so a moderated fit is plotted on its own.
  if (any(moderated)) {
    if (n.fitted.obj > 1L) stop(
      "style = \"ctsem\" draws the simple slopes of one moderated fit at a ",
      "time; plot the moderated fit without ctmaFitList().", call. = FALSE)
    return(.ctmaPlotCtsemSimpleSlopes(driftForPlot[[1L]], discreteDrift,
      n.latent[[1L]], driftNames[[1L]], grid, cols, timeUnit, activeDirectory,
      saveFilePrefix, yLimitsForEffects, unlist(modValues[[1L]]),
      style = lapply(styleArgs, function(v) if (is.null(v)) NULL else v[[1L]]),
      plotTiming = plotTiming))
  }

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
  # User plotting parameters (col, lty, lwd, type, pch), one value per fit.
  # Without col, colour identifies the effect (the book's layout) and line type
  # the fit. With col, colour identifies the fit; the effects are then told
  # apart by line type, or, when lty is fixed per fit as well, by point symbols.
  user <- function(key) {
    v <- styleArgs[[key]]
    if (is.null(v)) NULL else vapply(v, function(z) as.character(z[1L]), "")
  }
  userCol <- user("col"); userLty <- user("lty"); userType <- user("type")
  userLwd <- if (is.null(styleArgs$lwd)) NULL else
    vapply(styleArgs$lwd, function(z) as.numeric(z[1L]), 0)
  userPch <- styleArgs$pch
  num_or_chr <- function(x) { n <- suppressWarnings(as.numeric(x))
    if (all(!is.na(n))) n else x }
  if (!is.null(userLty)) userLty <- num_or_chr(userLty)
  if (!is.null(userLwd)) fitLwd <- userLwd
  byFitCol <- !is.null(userCol)
  effectPch <- c(15, 16, 17, 18, 0, 1, 2, 5)
  marks <- unique(round(seq(1, length(grid), length.out = 13L)))
  graphics::plot(NA, xlim = range(grid), ylim = c(ylo, yhi),
    xlab = paste0("Time Interval in ", timeUnit),
    ylab = paste0("Discrete-time ", kind, " Effect"),
    main = main, xaxt = "n", bty = "n")
  ticks <- pretty(range(grid), n = 6)
  graphics::axis(side = 1, at = ticks, labels = format(ticks, trim = TRUE))

  legendCols <- character(0); legendLty <- integer(0); legendLabels <- character(0)
  legendPch <- integer(0)
  for (i in seq_along(cols)) {
    j <- cols[i]
    col <- palette[(i - 1L) %% length(palette) + 1L]
    # Reverse cross effects get a dashed line, as in the book. With several
    # fits in one figure the line type has to separate the fits instead.
    lty <- if (byFitCol) ((i - 1L) %% 6L) + 1L else
      if (n.fitted.obj == 1L && j %in% cross &&
      which(cross == j) %% 2L == 0L) 2L else 1L
    markEffects <- byFitCol && !is.null(userLty)
    # Per-study fits first, so that pooled curves are drawn on top.
    for (g in order(profiles, decreasing = TRUE)) {
      base <- if (byFitCol) userCol[g] else col
      lineCol <- if (profiles[g] > 1L) grDevices::adjustcolor(base, alpha.f = .6) else base
      lineLty <- if (!is.null(userLty)) userLty[g] else
        if (byFitCol || n.fitted.obj == 1L) lty else fitLty[g]
      lineType <- if (is.null(userType)) "l" else userType[g]
      if (!lineType %in% c("p", "n")) {
        graphics::matlines(grid, curves[[g]][[i]], col = lineCol, lwd = fitLwd[g],
          lty = lineLty, type = if (lineType %in% c("b", "o")) "l" else lineType)
      }
      # Point symbols are set on a sparse subset of the fine grid; on all 301
      # grid points they would merge into a thick line.
      pchNow <- if (markEffects) effectPch[(i - 1L) %% length(effectPch) + 1L] else
        if (!is.null(userPch)) userPch[[g]][1L] else NULL
      if (lineType %in% c("p", "b", "o") || markEffects) {
        graphics::matpoints(grid[marks], curves[[g]][[i]][marks, , drop = FALSE],
          col = lineCol, pch = if (is.null(pchNow)) graphics::par("pch") else pchNow)
      }
      if (isTRUE(plotTiming) && j %in% cross && profiles[g] == 1L)
        .ctmaPlotTimingMarks(driftAt(g)(1L), j, n, base, effectLabel(g, j))
    }
    legendCols <- c(legendCols, if (byFitCol) "black" else col)
    legendLty <- c(legendLty, if (markEffects) NA else lty)
    legendPch <- c(legendPch, if (markEffects)
      effectPch[(i - 1L) %% length(effectPch) + 1L] else NA)
    legendLabels <- c(legendLabels, effectLabel(1L, j))
  }
  graphics::legend("topright", legend = legendLabels, col = legendCols,
    lty = legendLty, pch = legendPch, lwd = 3, bty = "n", cex = .85)
  fitLabels <- ifelse(profiles > 1L, paste0(profiles, " studies"), "pooled")
  if (n.fitted.obj > 1L) {
    graphics::legend("bottomright",
      legend = paste0("fit ", seq_len(n.fitted.obj), " (", fitLabels, ")"),
      col = if (byFitCol) userCol else "black",
      lty = if (!is.null(userLty)) userLty else if (byFitCol) 1L else fitLty,
      lwd = fitLwd, bty = "n", cex = .85)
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

## Moderator simple slopes in the ctsem style (ctsem book Section 9.3,
## ChapterTIpred.tex line 554): for every requested effect one figure, the
## interval on the x-axis from 0, one line per moderator value told apart by
## line type and a grey-to-black ramp (the book's print-friendly choice), and a
## legend naming the moderator values. `drift` holds one row-wise DRIFT vector
## per moderator value, as ctmaPlot() prepares it for the CoTiMA style.
## No uncertainty band is drawn: native fits plot point curves (see
## .ctmaPlotNativeConditional()).
.ctmaPlotCtsemSimpleSlopes <- function(drift, discreteDrift, n, labels, grid,
    cols, timeUnit, activeDirectory, saveFilePrefix, yLimitsForEffects,
    modValues, style = list(), plotTiming = FALSE) {
  k <- length(drift)
  if (!k) stop("The moderated fit carries no conditional DRIFT matrices.",
    call. = FALSE)
  if (length(modValues) != k) modValues <- seq_len(k)
  valueLabel <- ifelse(modValues == -999, "reference",
    format(modValues, trim = TRUE))
  lineCols <- if (k == 1L) "black" else
    grDevices::grey(seq(.65, 0, length.out = k))
  lineLty <- rep(seq_len(6L), length.out = k)
  # User col/lty/lwd/type/pch: one value for all moderator values, or one per
  # value. A single colour keeps the line types per value, and vice versa.
  lineLwd <- rep(2.5, k); lineType <- rep("l", k); linePch <- NULL
  if (!is.null(style$col)) lineCols <- rep_len(style$col, k)
  if (!is.null(style$lty)) lineLty <- rep_len(style$lty, k)
  if (!is.null(style$lwd)) lineLwd <- rep_len(style$lwd, k)
  if (!is.null(style$type)) lineType <- rep_len(style$type, k)
  if (!is.null(style$pch)) linePch <- rep_len(style$pch, k)
  if (!is.null(style$col) && length(style$col) == 1L && k > 1L &&
      is.null(style$lty)) lineLty <- rep(seq_len(6L), length.out = k)
  marks <- unique(round(seq(1, length(grid), length.out = 13L)))
  label <- function(j) {
    nm <- if (length(labels) >= j) labels[j] else NA_character_
    if (is.na(nm) || !nzchar(nm)) {
      row <- ceiling(j / n); col <- j - (row - 1L) * n
      nm <- paste0("V", col, "toV", row)
    }
    nm
  }
  files <- character(0)
  for (j in cols) {
    curves <- vapply(seq_len(k), function(h) vapply(grid, function(t)
      discreteDrift(.ctmaPlotDriftAt(drift, h, n), t, j), numeric(1)),
      numeric(length(grid)))
    curves <- matrix(curves, nrow = length(grid))
    auto <- (j - 1L) %% (n + 1L) == 0L
    if (length(yLimitsForEffects) >= 2L) {
      ylim <- yLimitsForEffects[1:2]
    } else {
      span <- range(curves[is.finite(curves)])
      pad <- max(.1 * diff(span), 1e-6)
      ylim <- c(span[1] - pad, span[2] + pad)
    }
    name <- label(j)
    shown <- if (grepl("to", name, fixed = TRUE)) sub("to", " -> ", name, fixed = TRUE) else name
    graphics::plot(NA, xlim = range(grid), ylim = ylim,
      xlab = paste0("Time Interval in ", timeUnit),
      ylab = paste0("Discrete-time ", if (auto) "Autoregressive" else
        "Cross-lagged", " Effect"),
      main = paste0("Moderated Discrete-time Effect ", shown),
      xaxt = "n", bty = "n")
    ticks <- pretty(range(grid), n = 6)
    graphics::axis(side = 1, at = ticks, labels = format(ticks, trim = TRUE))
    for (h in seq_len(k)) {
      if (!lineType[h] %in% c("p", "n")) graphics::matlines(grid, curves[, h],
        col = lineCols[h], lty = lineLty[h], lwd = lineLwd[h],
        type = if (lineType[h] %in% c("b", "o")) "l" else lineType[h])
      if (lineType[h] %in% c("p", "b", "o")) graphics::matpoints(grid[marks],
        curves[marks, h], col = lineCols[h],
        pch = if (is.null(linePch)) graphics::par("pch") else linePch[h])
      if (isTRUE(plotTiming) && !auto) .ctmaPlotTimingMarks(
        .ctmaPlotDriftAt(drift, h, n), j, n, lineCols[h],
        paste0(shown, ", moderator ", valueLabel[h]))
    }
    points <- lineType %in% c("p", "b", "o")
    graphics::legend("topright", legend = paste0("Moderator = ", valueLabel),
      col = lineCols, lty = ifelse(lineType == "p", NA, lineLty),
      pch = if (any(points)) ifelse(points, if (is.null(linePch))
        graphics::par("pch") else linePch, NA) else NULL,
      lwd = lineLwd, bty = "n", cex = .85, seg.len = 4)
    graphics::mtext("simple slopes: one line per moderator value",
      side = 3, line = .1, cex = .75)
    files <- c(files, .ctmaPlotSave(file.path(activeDirectory,
      paste0(saveFilePrefix, " Simple Slopes ", name, ".png"))))
  }
  invisible(files)
}
