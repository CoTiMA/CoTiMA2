# Timing of model-implied cross-effects: optimal time lag (OTL), half-time of
# emergence (HTE) and half-time of decay (HTD).
#
# For a continuous-time drift matrix A (rows = targets, columns = sources) the
# total effect of a unit change in construct j on construct i after a lag t is
#
#   f(t) = [exp(A t)]_ij,   t >= 0,
#
# with every indirect and reciprocal path included. This file is the only place
# where the characteristics of that trajectory are computed:
#
#   OTL  earliest t at which |f| reaches its global maximum M = |f(OTL)|
#   HTE  earliest t in [0, OTL] with |f(t)| >= M / 2
#   HTD  time that passes AFTER the OTL until |f| first falls to M / 2; the
#        corresponding absolute lag is OTL + HTD
#
# HTE and HTD are relative to the maximum effect. They are not the half-lives
# log(2) / rate of a single exponential.
#
# summary(), ctmaOTL() and ctmaPlot() all call .ctmaEffectTiming(), so the
# three cannot disagree about the rules.

# Constructs that lie on a directed path from `from` to `to`. Every other state
# drops out of [exp(A t)]_{to, from}, because (A^n)_{to, from} sums over exactly
# those paths. The reduction makes the constant states that ctmaFit() adds for
# random intercepts irrelevant (they have a zero row and would otherwise look
# like an unstable system) and identifies effects that are zero by structure.
.ctmaTimingPath <- function(drift, from, to) {
  link <- drift != 0
  reach <- function(start, forward) {
    seen <- start
    repeat {
      more <- if (forward) rowSums(link[, seen, drop = FALSE]) > 0 else
        colSums(link[seen, , drop = FALSE]) > 0
      new <- union(seen, which(more))
      if (length(new) == length(seen)) return(seen)
      seen <- new
    }
  }
  sort(intersect(reach(from, TRUE), reach(to, FALSE)))
}

# Vectorised f(t) and f'(t). The spectral form is fast and exact enough unless
# the eigenvectors are nearly dependent (repeated eigenvalues, as in
# t * exp(-t)); then the matrix exponential is evaluated lag by lag.
.ctmaTimingCurve <- function(drift, from, to) {
  eig <- eigen(drift)
  vectors <- eig$vectors
  if (rcond(vectors) > 1e-6) {
    weight <- vectors[to, ] * solve(vectors)[, from]
    f <- function(t) as.numeric(Re(exp(outer(t, eig$values)) %*% weight))
    df <- function(t) as.numeric(Re(exp(outer(t, eig$values)) %*%
      (weight * eig$values)))
  } else {
    f <- function(t) vapply(t, function(s)
      OpenMx::expm(drift * s)[to, from], numeric(1))
    df <- function(t) vapply(t, function(s)
      sum(drift[to, ] * OpenMx::expm(drift * s)[, from]), numeric(1))
  }
  list(f = f, df = df, rates = eig$values)
}

# Lags that bracket every relevant feature. A geometric sequence covers time
# scales that differ by orders of magnitude; damped oscillations additionally
# need a fixed number of points per period while they are still visible.
.ctmaTimingGrid <- function(rates) {
  slowest <- min(-Re(rates))
  horizon <- 40 / slowest
  grid <- c(0, exp(seq(log(1e-4 / max(Mod(rates))), log(horizon),
    length.out = 500L)))
  for (rate in rates[Im(rates) > 1e-10 * Mod(rates)]) {
    end <- min(horizon, 12 / -Re(rate))
    points <- ceiling(end * Im(rate) / (2 * pi) * 32)
    # Practically undamped: more than 6000 visible periods.
    if (points > 200000) return(NULL)
    if (points > 1) grid <- c(grid, seq(0, end, length.out = points + 1L))
  }
  sort(unique(grid))
}

.ctmaTimingRoot <- function(fun, lower, upper) {
  stats::uniroot(fun, c(lower, upper), tol = max(upper, 1e-300) * 1e-13,
    maxiter = 200L)$root
}

.ctmaTimingEmpty <- function(status) {
  list(max = if (identical(status, "zero")) 0 else NA_real_, otl = NA_real_,
    hte = NA_real_, htd = NA_real_, competing = FALSE, status = status)
}

# Timing of one directed effect. `status` is "ok" or the reason why no value
# exists: "zero" (no effect at any lag), "unstable" (|f| need not have a finite
# maximum), "invalid" (non-finite drift) or "failed" (numerical failure).
# `competing` marks a second local maximum of at least 95 per cent of the
# global one, i.e. an OTL that small changes of the drift could move far away.
.ctmaEffectTiming <- function(drift, from, to) {
  if (!is.matrix(drift) || nrow(drift) != ncol(drift) || !is.numeric(drift))
    stop("'drift' must be a square numeric matrix.", call. = FALSE)
  if (any(!is.finite(drift))) return(.ctmaTimingEmpty("invalid"))
  drift <- unname(drift)
  path <- .ctmaTimingPath(drift, from, to)
  if (!all(c(from, to) %in% path)) return(.ctmaTimingEmpty("zero"))
  drift <- drift[path, path, drop = FALSE]
  from <- match(from, path)
  to <- match(to, path)
  tryCatch(.ctmaTimingSearch(drift, from, to),
    error = function(e) .ctmaTimingEmpty("failed"))
}

.ctmaTimingSearch <- function(drift, from, to) {
  curve <- .ctmaTimingCurve(drift, from, to)
  if (max(Re(curve$rates)) >= -1e-10 * max(Mod(curve$rates)))
    return(.ctmaTimingEmpty("unstable"))
  t <- .ctmaTimingGrid(curve$rates)
  if (is.null(t)) return(.ctmaTimingEmpty("failed"))
  value <- curve$f(t)
  slope <- curve$df(t)
  if (any(!is.finite(value)) || any(!is.finite(slope)))
    return(.ctmaTimingEmpty("failed"))
  largest <- max(abs(value))
  # Rounding noise of a matrix exponential, not an effect.
  if (largest < 1e-10) return(.ctmaTimingEmpty("zero"))

  # Add the exact extrema that matter, so that |f| has no hidden turning point
  # near or above half its maximum between two neighbouring lags.
  n <- length(t)
  turns <- which(slope[-n] * slope[-1L] < 0 &
    pmax(abs(value[-n]), abs(value[-1L])) >= .4 * largest)
  extrema <- vapply(turns, function(k)
    .ctmaTimingRoot(curve$df, t[k], t[k + 1L]), numeric(1))
  exact <- which(slope == 0 & t > 0 & abs(value) >= .4 * largest)
  extrema <- sort(unique(c(extrema, t[exact])))
  if (!length(extrema)) return(.ctmaTimingEmpty("failed"))
  height <- curve$f(extrema)
  # Equal maxima (within rounding) are resolved in favour of the earliest.
  peak <- which(abs(height) >= (1 - 1e-6) * max(abs(height)))[1L]
  if (abs(height[peak]) < (1 - 1e-6) * largest) return(.ctmaTimingEmpty("failed"))
  otl <- extrema[peak]
  maximum <- height[peak]
  half <- abs(maximum) / 2

  nodes <- sort(unique(c(t, extrema)))
  value <- curve$f(nodes)
  at <- match(otl, nodes)
  # First lag at which |f| reaches half the maximum. An earlier lobe of the
  # opposite sign counts, because the definition uses |f|.
  k <- which(abs(value[seq_len(at)]) >= half)[1L]
  side <- sign(value[k])
  hte <- .ctmaTimingRoot(function(s) side * curve$f(s) - half,
    nodes[k - 1L], nodes[k])
  # First lag after the OTL at which |f| is down to half the maximum. A sign
  # change implies that |f| passed through half on its way to zero.
  after <- sign(maximum) * value[at:length(value)]
  k <- at - 1L + which(after <= half)[1L]
  if (is.na(k)) return(.ctmaTimingEmpty("failed"))
  end <- .ctmaTimingRoot(function(s) sign(maximum) * curve$f(s) - half,
    nodes[k - 1L], nodes[k])

  others <- abs(height)[-peak]
  bends <- vapply(extrema[-peak], function(s) {
    h <- 1e-3 * s
    abs(curve$f(s)) >= max(abs(curve$f(c(s - h, s + h))))
  }, logical(1))
  list(max = maximum, otl = otl, hte = hte, htd = end - otl,
    competing = any(bends & others >= .95 * abs(maximum)), status = "ok")
}

.ctmaTimingReason <- function(status) {
  switch(status,
    zero = "no effect at any lag",
    unstable = "system not stable, no finite maximum",
    invalid = "drift matrix not finite",
    failed = "numerical search failed", "")
}

# All directed cross-effects among the first `n.latent` constructs.
# `drift` may hold further (auxiliary) states behind them. `draws` is an array
# draws x rows x columns; each draw is one joint drift matrix, so the
# dependencies between its elements are preserved and every characteristic is
# recomputed from the complete trajectory of that draw.
.ctmaTimingTable <- function(drift, draws = NULL, n.latent = nrow(drift),
                             latentNames = NULL, confidence = .95,
                             longest = NULL) {
  kept <- list()
  if (is.null(latentNames)) latentNames <- paste0("V", seq_len(n.latent))
  pairs <- expand.grid(to = seq_len(n.latent), from = seq_len(n.latent))
  pairs <- pairs[pairs$to != pairs$from, , drop = FALSE]
  probs <- c((1 - confidence) / 2, 1 - (1 - confidence) / 2)
  keys <- c("max", "otl", "hte", "htd", "end")
  rows <- lapply(seq_len(nrow(pairs)), function(p) {
    from <- pairs$from[p]
    to <- pairs$to[p]
    point <- .ctmaEffectTiming(drift, from, to)
    point$end <- point$otl + point$htd
    row <- data.frame(effect = paste0(latentNames[from], " -> ", latentNames[to]),
      from = from, to = to, stringsAsFactors = FALSE)
    row[keys] <- point[keys]
    note <- .ctmaTimingReason(point$status)
    if (isTRUE(point$competing)) note <- c(note,
      "another local maximum is almost as large")
    if (length(longest) && is.finite(longest) && identical(point$status, "ok")) {
      beyond <- c("OTL", "OTL + HTD")[c(point$otl, point$end) > longest]
      if (length(beyond)) note <- c(note, paste0(paste(beyond, collapse = " and "),
        " beyond the longest observed interval (", format(longest, digits = 6), ")"))
    }
    if (!is.null(draws)) {
      each <- lapply(seq_len(dim(draws)[1L]), function(d)
        .ctmaEffectTiming(matrix(draws[d, , ], dim(draws)[2L]), from, to))
      pick <- function(key) vapply(each, `[[`, numeric(1), key)
      ok <- vapply(each, `[[`, character(1), "status") == "ok"
      values <- cbind(max = pick("max"), otl = pick("otl"), hte = pick("hte"),
        htd = pick("htd"))
      values <- cbind(values, end = values[, "otl"] + values[, "htd"])
      for (key in keys) {
        usable <- if (key == "max") is.finite(values[, key]) else ok
        limits <- if (sum(usable) > 1L) stats::quantile(values[usable, key],
          c(probs, .5), names = FALSE) else rep(NA_real_, 3L)
        row[[paste0(key, "_lower")]] <- limits[1L]
        row[[paste0(key, "_upper")]] <- limits[2L]
        row[[paste0(key, "_median")]] <- limits[3L]
      }
      kept[[p]] <<- list(max = ifelse(ok, values[, "max"], NA_real_),
        otl = values[, "otl"])
      row$computable <- mean(ok)
      if (!identical(point$status, "zero") || any(ok)) {
        if (mean(ok) < 1) note <- c(note, paste0("computable in ",
          format(100 * mean(ok), digits = 3), "% of the draws only"))
        signs <- sign(values[ok, "max"])
        flips <- if (length(signs)) min(mean(signs > 0), mean(signs < 0)) else 0
        if (flips >= probs[1L]) note <- c(note, paste(
          "sign of the maximum effect uncertain, the time intervals are unreliable"))
        rival <- mean(vapply(each[ok], `[[`, logical(1), "competing"))
        if (is.finite(rival) && rival >= .05) note <- c(note, paste0(
          "competing local maxima in ", format(100 * rival, digits = 2),
          "% of the draws, the intervals may mix different maxima"))
      }
    }
    row$status <- point$status
    row$note <- paste(note[nzchar(note)], collapse = "; ")
    row
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  # Per-draw values, one element per row; ctmaOTL() needs them for the
  # intervals of the absolute maximum effect.
  attr(out, "draws") <- if (length(kept)) kept else NULL
  out
}

# Number of substantive constructs. ctmaFit() can append constant states for
# random intercepts, named "<construct>_cint"; effects from or to them are not
# reported.
.ctmaTimingConstructs <- function(latentNames, n) {
  if (length(latentNames) != n) return(n)
  extra <- grepl("_cint$", latentNames)
  keep <- sum(!extra)
  if (keep >= 1L && !any(extra[seq_len(keep)])) keep else n
}

.ctmaTimingClass <- function(table, digits = 4, confidence = NULL, unit = NULL,
                             nDraws = NULL, notes = character()) {
  attr(table, "draws") <- NULL
  attr(table, "timing") <- list(digits = digits, confidence = confidence,
    unit = unit, nDraws = nDraws, notes = notes)
  class(table) <- c("ctmaEffectTiming", "data.frame")
  table
}

#' @export
print.ctmaEffectTiming <- function(x, ...) {
  info <- attr(x, "timing")
  if (is.null(info) || !all(c("effect", "max", "otl", "hte", "htd") %in% names(x))) {
    # A column selection is an ordinary data frame.
    class(x) <- "data.frame"
    print(x, ...)
    return(invisible(x))
  }
  digits <- if (is.null(info$digits)) 4 else info$digits
  number <- function(v, d) ifelse(is.finite(v), formatC(v, format = "f", digits = d), "NA")
  cell <- function(key, d) {
    text <- number(x[[key]], d)
    lower <- x[[paste0(key, "_lower")]]
    if (is.null(lower)) return(text)
    ifelse(is.finite(lower), paste0(text, " [", number(lower, d), ", ",
      number(x[[paste0(key, "_upper")]], d), "]"), text)
  }
  lagDigits <- min(digits, 2)
  # Short lags keep enough decimals to be told apart from zero.
  small <- unlist(x[c("otl", "hte", "htd")])
  small <- small[is.finite(small) & small > 0]
  if (length(small) && min(small) < .1) lagDigits <- max(lagDigits,
    min(8, 1 - floor(log10(min(small)))))
  view <- data.frame(Effect = x$effect, check.names = FALSE)
  if (!is.null(x$moderator)) view[["Moderator value"]] <- x$moderator
  view[["Maximum effect"]] <- cell("max", digits)
  view$OTL <- cell("otl", lagDigits)
  view$HTE <- cell("hte", lagDigits)
  view$HTD <- cell("htd", lagDigits)
  print(view, row.names = FALSE, right = FALSE)
  if (!is.null(info$nDraws)) cat("Brackets: ", format(100 * info$confidence),
    "% intervals from ", info$nDraws, " joint drift draws.\n", sep = "")
  cat("OTL: lag of the largest absolute total effect. HTE: lag at which half of it is ",
    "first reached.\nHTD: time after the OTL until half of it is left (lag OTL + HTD).",
    if (!is.null(info$unit)) paste0("\nTime unit: ", info$unit, "."), "\n", sep = "")
  flagged <- which(nzchar(x$note))
  for (k in flagged) cat("Note, ", x$effect[k],
    if (!is.null(x$moderator)) paste0(" (moderator value ", x$moderator[k], ")"),
    ": ", x$note[k], ".\n", sep = "")
  for (note in info$notes) cat("Note: ", note, "\n", sep = "")
  invisible(x)
}

# Joint DRIFT draws of a pooled fit in fitted time units, or NULL. Stan and
# native fits store them in different places; the table functions already know
# both.
.ctmaTimingDraws <- function(fit) {
  draws <- tryCatch(.ctmaTablesDriftDraws(fit), error = function(e) NULL)
  if (is.null(draws) || length(dim(draws)) != 3L || dim(draws)[1L] < 2L ||
      !is.numeric(draws)) return(NULL)
  draws
}

.ctmaTimingLongest <- function(fit) {
  deltas <- suppressWarnings(as.numeric(unlist(fit$statisticsList$allDeltas,
    use.names = FALSE)))
  deltas <- deltas[is.finite(deltas) & deltas > 0]
  if (!length(deltas)) deltas <- .ctmaNativeDeltas(fit)
  if (length(deltas)) max(deltas) else NULL
}

# The table that summary() adds to a pooled fit: same point estimate of the
# drift matrix as the established opt.lag.orig.time, original time units.
# NULL whenever the fit reports no OTL (primary-study fits, power analyses,
# partially invariant Stan models).
.ctmaTimingSummary <- function(fit, confidence = .95) {
  stored <- if (is.list(fit$summary)) fit$summary[["opt.lag.orig.time",
    exact = TRUE]] else NULL
  if (!is.matrix(stored) || !is.numeric(stored) || nrow(stored) < 2L) return(NULL)
  scale <- .ctmaSummaryTimeFactor(fit)
  n <- fit$n.latent
  if (is.null(n)) n <- nrow(stored)
  n <- min(as.integer(n)[1L], nrow(stored))
  n <- min(n, .ctmaTimingConstructs(rownames(stored), nrow(stored)))
  native <- fit$studyFitList
  drift <- if (is.list(native))
    native$ctsemjulia_diagnostics$population_matrices[["DRIFT", exact = TRUE]] else NULL
  if (!is.matrix(drift)) {
    drift <- fit$modelResults[["DRIFT", exact = TRUE]]
    if (is.list(drift)) drift <- unlist(drift)
    if (!is.numeric(drift) || length(drift) != n^2) return(NULL)
    drift <- matrix(drift, n, n, byrow = TRUE)
  }
  if (nrow(drift) < n || nrow(drift) != ncol(drift)) return(NULL)
  draws <- .ctmaTimingDraws(fit)
  if (!is.null(draws) && any(dim(draws)[-1L] < n)) draws <- NULL
  latentNames <- rownames(stored)
  if (length(latentNames) < n) latentNames <- NULL else latentNames <- latentNames[seq_len(n)]
  digits <- fit$argumentList$digits
  if (!is.numeric(digits) || !length(digits) || !is.finite(digits[1L])) digits <- 4
  notes <- character()
  if (length(fit$argumentList$mod.number) || length(fit$moderatorCoding))
    notes <- c(notes, paste0("Moderated fit: the values hold where every moderator ",
      "is zero on the fitted scale.", if (.ctmaPlotIsNativePooled(fit))
        " Use ctmaOTL(fit, mod.values = ...) for other values."))
  invariant <- fit$argumentList$invariantDrift
  if (length(invariant) && length(unlist(invariant)) < n^2)
    notes <- c(notes, "DRIFT is not fully invariant: the values hold for the reference profile only.")
  if (n == 2L) notes <- c(notes, paste("With two constructs OTL, HTE and HTD are always",
    "identical in both directions; only the maximum effects differ."))
  if (is.null(draws)) notes <- c(notes, "No drift draws are stored in this fit, so no intervals are available.")
  table <- .ctmaTimingTable(drift * scale, if (is.null(draws)) NULL else draws * scale,
    n, latentNames, confidence, .ctmaTimingLongest(fit))
  .ctmaTimingClass(table, digits[1L], confidence,
    if (scale == 1) NULL else "original time (t_fitted = scaleTime * t_original)",
    if (is.null(draws)) NULL else dim(draws)[1L], notes)
}

# Insert the table behind the established OTL fields. A failure must never
# prevent the summary of a fit.
.ctmaAddEffectTiming <- function(answer, fit) {
  if (!is.list(answer) || is.data.frame(answer)) return(answer)
  table <- tryCatch(.ctmaTimingSummary(fit), error = function(e) {
    warning("OTL, HTE and HTD could not be summarised: ", conditionMessage(e),
      call. = FALSE)
    NULL
  })
  if (is.null(table)) return(answer)
  at <- match("max.effects", names(answer))
  if (is.na(at)) at <- length(answer)
  oldClass <- class(answer)
  out <- append(unclass(answer), list(effect.timing = table), after = at)
  for (key in setdiff(names(attributes(answer)), c("names", "class")))
    attr(out, key) <- attr(answer, key)
  class(out) <- oldClass
  out
}
