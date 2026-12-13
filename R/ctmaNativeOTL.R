# Optimal time lag (OTL) sensu Dormann & Griffin (2015) for native
# ctsemjulia pooled fits.
#
# ctmaFit() sets `fit <- FALSE` when a backend performs the fitting
# (`if (backend_fit_requested) fit <- FALSE`), so the summary block that
# computes `opt.lag.orig.time`, `opt.lag.scaled.time` and `max.effects` never
# runs for native fits and `results$summary` stays the character vector
# "No model was fitted ...". The algorithm below mirrors that block exactly, so
# both backends report the same quantities from the same rules.

# Shared numerical core. `driftMatrix` must be on the time scale of
# `timeRange`, i.e. the drift the engine estimates multiplied by the time scale.
# The returned matrices carry the latent variable names, so a printed summary
# and the stored summary agree on which effect a cell describes.
.ctmaOptimalTimeLag <- function(driftMatrix, timeRange, n.latent, digits = 4,
                                latentNames = NULL) {
  if (!is.matrix(driftMatrix) || nrow(driftMatrix) != n.latent ||
      ncol(driftMatrix) != n.latent) {
    stop("'driftMatrix' must be a square matrix of dimension 'n.latent'.",
         call. = FALSE)
  }
  if (!is.numeric(timeRange) || length(timeRange) < 2L ||
      any(!is.finite(timeRange)) || any(diff(timeRange) <= 0)) {
    stop("'timeRange' must be a strictly increasing numeric grid.", call. = FALSE)
  }
  if (is.null(digits) || !is.numeric(digits) || !is.finite(digits[1L])) digits <- 4
  digits <- digits[1L]

  # CoTiMA names its latents V1, V2, ... (see latentNames in ctmaFit()), so the
  # default matches the convention the rest of the package uses.
  if (is.null(latentNames)) latentNames <- paste0("V", seq_len(n.latent))
  latentNames <- as.character(latentNames)
  if (length(latentNames) != n.latent || anyNA(latentNames) ||
      any(!nzchar(latentNames)) || anyDuplicated(latentNames)) {
    stop("'latentNames' must give one unique non-empty name per latent variable.",
         call. = FALSE)
  }

  optimalCrossLag <- matrix(NA_real_, n.latent, n.latent)
  maxCrossEffect <- matrix(NA_real_, n.latent, n.latent)
  step <- timeRange[2L] - timeRange[1L]

  for (j in seq_len(n.latent)) {
    for (h in seq_len(n.latent)) {
      if (j == h || driftMatrix[j, h] == 0) next
      targetRow <- j
      targetCol <- h
      effect <- function(span) {
        OpenMx::expm(driftMatrix * span)[targetRow, targetCol]
      }
      values <- vapply(timeRange, effect, numeric(1))
      index <- which.max(abs(values))
      maxCrossEffect[j, h] <- max(abs(values))
      lag <- timeRange[index]
      # Refine the grid when the maximum sits at the very beginning, where the
      # coarse resolution is too wide (same rule as in ctmaFit()).
      if (index < 5L && index < length(timeRange)) {
        fine <- seq(0, timeRange[index + 1L], step / 10)
        fineValues <- vapply(fine, effect, numeric(1))
        maxCrossEffect[j, h] <- max(abs(fineValues))
        lag <- fine[which.max(abs(fineValues))]
      }
      optimalCrossLag[j, h] <- lag
    }
  }

  dimnames(optimalCrossLag) <- list(latentNames, latentNames)
  dimnames(maxCrossEffect) <- list(latentNames, latentNames)
  list(optimalCrossLag = optimalCrossLag,
       maxCrossEffect = round(maxCrossEffect, digits))
}

# Observed time intervals. Native pooled fits carry no statisticsList (the
# setup that ctmaFit() builds for backend fitting does not include one), but
# every study in the copied studyList records its intervals in `delta_t`.
.ctmaNativeDeltas <- function(setup) {
  deltas <- setup$statisticsList$allDeltas
  if (!length(deltas) && is.list(setup$studyList)) {
    deltas <- lapply(setup$studyList, function(study) {
      study[["delta_t", exact = TRUE]]
    })
  }
  values <- suppressWarnings(as.numeric(unlist(deltas, use.names = FALSE)))
  values[is.finite(values) & values > 0]
}

# Derive the inputs from a native fit and its CoTiMA setup. Returns NULL (and
# adds nothing to the summary) whenever a required piece is unavailable.
.ctmaNativeOptimalTimeLag <- function(fit, setup) {
  matrices <- fit$ctsemjulia_diagnostics$population_matrices
  drift <- if (is.list(matrices)) matrices[["DRIFT", exact = TRUE]] else NULL
  if (!is.matrix(drift) || nrow(drift) != ncol(drift) || nrow(drift) < 2L) {
    return(NULL)
  }
  deltas <- .ctmaNativeDeltas(setup)
  if (!length(deltas)) return(NULL)
  maxDelta <- max(deltas)
  if (!is.finite(maxDelta) || maxDelta <= 0) return(NULL)

  scaleTime <- setup$argumentList$scaleTime
  if (is.null(scaleTime) || !is.finite(scaleTime) || scaleTime <= 0) scaleTime <- 1
  digits <- setup$argumentList$digits
  if (is.null(digits) || !is.finite(digits)) digits <- 4

  # `population_matrices` are reported on the fitted time scale, `allDeltas` on
  # the original one. Multiplying by the time scale puts the drift on the
  # original scale, exactly as the Stan block does.
  point <- .ctmaOptimalTimeLag(drift * scaleTime, seq(0, 3 * maxDelta, 0.1),
                               nrow(drift), digits,
                               latentNames = .ctmaNativeLatentNames(fit, setup,
                                                                    nrow(drift)))
  list(opt.lag.orig.time = point$optimalCrossLag,
       # Mirrors `optimalCrossLag * scaleTime` in ctmaFit().
       opt.lag.scaled.time = point$optimalCrossLag * scaleTime,
       max.effects = point$maxCrossEffect)
}

# Names for the OTL matrices. The engine reports no dimnames, so they come from
# the stored drift matrix (a refit may have labelled it), else from the model
# that was fitted; the core falls back to V1, V2, ... when neither is usable.
.ctmaNativeLatentNames <- function(fit, setup, n.latent) {
  usable <- function(x) {
    x <- as.character(x)
    if (length(x) < n.latent) return(NULL)
    x <- x[seq_len(n.latent)]
    if (anyNA(x) || any(!nzchar(x)) || anyDuplicated(x)) return(NULL)
    x
  }
  matrices <- fit$ctsemjulia_diagnostics$population_matrices
  drift <- if (is.list(matrices)) matrices[["DRIFT", exact = TRUE]] else NULL
  if (is.matrix(drift) && !is.null(rownames(drift))) {
    fromDrift <- usable(rownames(drift))
    if (!is.null(fromDrift)) return(fromDrift)
  }
  if (is.list(setup$ctModel)) {
    fromModel <- usable(setup$ctModel[["latentNames", exact = TRUE]])
    if (!is.null(fromModel)) return(fromModel)
  }
  NULL
}
