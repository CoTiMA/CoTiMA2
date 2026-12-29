# Optional OTL, HTE and HTD marks of ctmaPlot(plotTiming = TRUE).
#
# `drift` is one plotting matrix as returned by .ctmaPlotDriftAt(). That
# function fills the row-wise DRIFT vector column by column, so the matrix is
# the transposed drift matrix, and position j counts the effects row by row.
.ctmaPlotTimingMarks <- function(drift, j, n, col = "black", label = "") {
  to <- ceiling(j / n)
  from <- j - (to - 1L) * n
  timing <- .ctmaEffectTiming(t(drift), from = from, to = to)
  if (!identical(timing$status, "ok")) {
    .ctmaNote("No OTL, HTE and HTD to mark for ", label, ": ",
      .ctmaTimingReason(timing$status), ".")
    return(invisible(timing))
  }
  half <- timing$max / 2
  lags <- c(HTE = timing$hte, OTL = timing$otl, "OTL+HTD" = timing$otl + timing$htd)
  # An effect may first pass half of its maximum size with the opposite sign.
  heights <- .ctmaTimingCurveAt(t(drift), from, to, lags)
  usr <- graphics::par("usr")
  shown <- lags >= usr[1L] & lags <= usr[2L]
  graphics::abline(h = half, col = col, lty = 3)
  if (any(shown)) {
    graphics::abline(v = lags[shown], col = col, lty = c(3, 2, 4)[shown])
    graphics::points(lags[shown], heights[shown], pch = 21, col = col,
      bg = "white", cex = 1.3)
    graphics::text(lags[shown], usr[3L] + .02 * diff(usr[3:4]), names(lags)[shown],
      srt = 90, adj = c(0, -.3), cex = .7, col = col)
  }
  if (any(!shown)) .ctmaNote("Outside the plotted time range for ", label, ": ",
    paste0(names(lags)[!shown], " = ", signif(lags[!shown], 4), collapse = ", "), ".")
  invisible(timing)
}

.ctmaTimingCurveAt <- function(drift, from, to, lags) {
  vapply(lags, function(s) OpenMx::expm(drift * s)[to, from], numeric(1))
}

# All marks of one figure in the CoTiMA style: every pooled fit and every
# moderator value, but not the curves of single primary studies.
.ctmaPlotTimingEffect <- function(driftForPlot, j, n.latent, fits) {
  for (g in seq_along(fits)) {
    moderated <- !is.null(fits[[g]]$modelResults$MOD)
    profiles <- if (is.matrix(driftForPlot[[g]])) nrow(driftForPlot[[g]]) else
      length(driftForPlot[[g]])
    if (!moderated && profiles > 1L) next
    colours <- fits[[g]][["col"]]
    if (is.null(colours)) colours <- "black"
    label <- fits[[g]]$parameterNames$DRIFT[j]
    if (is.null(label) || is.na(label)) label <- paste("effect", j)
    for (h in seq_len(profiles)) .ctmaPlotTimingMarks(
      .ctmaPlotDriftAt(driftForPlot[[g]], h, n.latent[[g]]), j, n.latent[[g]],
      .ctmaPlotPick(colours, h), if (moderated) paste0(label, ", moderator curve ", h) else label)
  }
  invisible(NULL)
}
