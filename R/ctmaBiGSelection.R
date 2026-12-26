# Selection models with a priori weight functions (Vevea & Woods, 2005) for
# ctmaBiG(). Each study is weighted by the interval of its one-tailed p value,
# and the mean effect is estimated by maximum likelihood under that assumed
# selection. The weights are fixed, not estimated.

# Cut-offs and weights used by Guthier, Dormann, and Voelkle (2020, Table 6).
.ctmaSelectionCuts <- function() c(.005, .025, .100, .200, .500, 1)

.ctmaSelectionWeights <- function() {
  list(
    "No selection"        = c(1, 1, 1, 1, 1, 1),
    "Moderate one-tailed" = c(1, .95, .85, .70, .60, .50),
    "Severe one-tailed"   = c(1, .95, .80, .60, .30, .10),
    "Moderate two-tailed" = c(1, .95, .85, .70, .90, 1),
    "Severe two-tailed"   = c(1, .95, .80, .20, .80, 1)
  )
}

# Validate the user arguments before any lengthy computation starts.
.ctmaSelectionSettings <- function(cuts = NULL, weights = NULL,
    direction = NULL, parameter_names) {
  if (is.null(weights)) {
    if (!is.null(cuts) &&
        !isTRUE(all.equal(as.numeric(cuts), .ctmaSelectionCuts()))) {
      stop("'selectionCuts' differs from the default, so 'selectionWeights' ",
        "has to be supplied as well.", call. = FALSE)
    }
    weights <- .ctmaSelectionWeights()
  }
  if (is.null(cuts)) cuts <- .ctmaSelectionCuts()
  if (!is.numeric(cuts) || !length(cuts) || any(!is.finite(cuts)) ||
      any(cuts <= 0) || is.unsorted(cuts, strictly = TRUE) ||
      !isTRUE(all.equal(cuts[length(cuts)], 1))) {
    stop("'selectionCuts' must be increasing one-tailed p values above 0, ",
      "ending with 1.", call. = FALSE)
  }
  cuts[length(cuts)] <- 1

  if (!is.list(weights) || !length(weights) || is.null(names(weights)) ||
      any(is.na(names(weights)) | !nzchar(names(weights))) ||
      anyDuplicated(names(weights))) {
    stop("'selectionWeights' must be a list with a unique name for each ",
      "selection model.", call. = FALSE)
  }
  valid <- vapply(weights, function(w) {
    is.numeric(w) && length(w) == length(cuts) && all(is.finite(w)) &&
      all(w > 0)
  }, logical(1))
  if (!all(valid)) {
    stop("Each element of 'selectionWeights' needs ", length(cuts),
      " positive weights, one per p value interval. Please check: ",
      paste(names(weights)[!valid], collapse = ", "), ".", call. = FALSE)
  }

  if (!is.null(direction)) {
    if (!is.numeric(direction) || !length(direction) ||
        any(!direction %in% c(-1, 1))) {
      stop("'selectionDirection' may contain only 1 (positive effect ",
        "expected) and -1 (negative effect expected).", call. = FALSE)
    }
    if (is.null(names(direction)) || anyDuplicated(names(direction)) ||
        !all(names(direction) %in% parameter_names)) {
      stop("'selectionDirection' must be named with drift coefficients, ",
        "e.g. c(", parameter_names[min(2L, length(parameter_names))],
        " = 1). Available: ", paste(parameter_names, collapse = ", "), ".",
        call. = FALSE)
    }
  }
  list(cuts = as.numeric(cuts), weights = lapply(weights, as.numeric),
    direction = direction)
}

# Index of the one-tailed p value interval. A p value that underflows to zero
# belongs to the first interval.
.ctmaSelectionInterval <- function(p, cuts) {
  pmax(1L, findInterval(p, c(0, cuts[-length(cuts)]), left.open = TRUE))
}

# Estimate one mean effect under fixed selection weights. direction = 1 means
# that positive effects are expected and favoured by selection, -1 the reverse.
.ctmaSelectionEstimate <- function(effect, standard_error, weights,
    cuts = .ctmaSelectionCuts(), random = FALSE, direction = 1) {
  unavailable <- c(estimate = NA_real_, SE = NA_real_, tau2 = NA_real_)
  valid <- is.finite(effect) & is.finite(standard_error) & standard_error > 0
  if (sum(valid) < 2L) return(unavailable)

  # Drift coefficients depend on the time unit. Rescaling makes the optimiser
  # and its starting values independent of it.
  unit <- stats::median(standard_error[valid])
  y <- direction * effect[valid] / unit
  se <- standard_error[valid] / unit
  p <- stats::pnorm(-y / se)
  log_weight <- sum(log(weights[.ctmaSelectionInterval(p, cuts)]))
  # Effect size limits of the p value intervals for each study.
  upper <- outer(se, stats::qnorm(c(0, cuts[-length(cuts)]),
    lower.tail = FALSE))
  lower <- outer(se, stats::qnorm(cuts, lower.tail = FALSE))

  minus_ll <- function(mu, tau2 = 0) {
    s <- sqrt(se^2 + tau2)
    probability <- stats::pnorm((upper - mu) / s) -
      stats::pnorm((lower - mu) / s)
    value <- -(log_weight + sum(stats::dnorm(y, mu, s, log = TRUE)) -
      sum(log(drop(probability %*% weights))))
    if (is.finite(value)) value else 1e10
  }

  # Common effect: locate the optimum on a grid first, then refine it.
  common_mean <- sum(y / se^2) / sum(1 / se^2)
  common_se <- sqrt(1 / sum(1 / se^2))
  grid <- common_mean + seq(-30, 30, by = .5) * common_se
  best <- which.min(vapply(grid, minus_ll, numeric(1)))
  if (best %in% c(1L, length(grid))) {
    common <- unavailable
    common_value <- Inf
  } else {
    fit <- stats::optimize(minus_ll, grid[best + c(-1L, 1L)], tol = 1e-10)
    step <- common_se / 20
    information <- (minus_ll(fit$minimum + step) - 2 * fit$objective +
      minus_ll(fit$minimum - step)) / step^2
    common <- c(estimate = direction * fit$minimum * unit,
      SE = if (information > 0) unit / sqrt(information) else NA_real_,
      tau2 = 0)
    common_value <- fit$objective
  }
  if (!random) return(common)

  # Random effects: tau2 is estimated by maximum likelihood on the log scale.
  objective <- function(par) minus_ll(par[1L], exp(par[2L]))
  spread <- max(stats::var(y), 1e-4)
  starts <- list(c(common_mean, log(spread / 100)),
    c(stats::median(y), log(spread / 10)), c(stats::median(y), log(spread)))
  fits <- lapply(starts, function(start) {
    tryCatch(stats::optim(start, objective, method = "BFGS",
      control = list(reltol = 1e-13, maxit = 500)),
      error = function(e) NULL)
  })
  fits <- Filter(function(fit) {
    !is.null(fit) && fit$convergence == 0L && fit$value < 1e10
  }, fits)
  random_value <- if (length(fits)) {
    min(vapply(fits, `[[`, numeric(1), "value"))
  } else Inf
  # Without between-study variance the likelihood is flat in log(tau2) and the
  # model reduces to the common effect.
  if (is.finite(common_value) && random_value >= common_value - 1e-6) {
    return(common)
  }
  if (!is.finite(random_value)) return(unavailable)
  fit <- fits[[which.min(vapply(fits, `[[`, numeric(1), "value"))]]
  variance <- tryCatch(
    solve(stats::optimHess(fit$par, objective))[1L, 1L],
    error = function(e) NA_real_)
  c(estimate = direction * fit$par[1L] * unit,
    SE = if (is.finite(variance) && variance > 0) {
      sqrt(variance) * unit
    } else NA_real_,
    tau2 = exp(fit$par[2L]) * unit^2)
}

# Apply all selection models to all drift coefficients. 'direction' holds the
# directions specified by the user (possibly for some coefficients only); the
# remaining ones follow the sign of the common effect without selection.
.ctmaBiGSelection <- function(effects, standard_errors, settings,
    direction = settings$direction) {
  effects <- as.matrix(effects)
  standard_errors <- as.matrix(standard_errors)
  parameter_names <- colnames(effects)
  cuts <- settings$cuts
  weights <- settings$weights
  valid <- is.finite(effects) & is.finite(standard_errors) &
    standard_errors > 0

  common_effect <- vapply(seq_along(parameter_names), function(j) {
    use <- valid[, j]
    sum(effects[use, j] / standard_errors[use, j]^2) /
      sum(1 / standard_errors[use, j]^2)
  }, numeric(1))
  used <- stats::setNames(ifelse(common_effect < 0, -1, 1), parameter_names)
  used[is.na(used)] <- 1
  origin <- stats::setNames(
    rep("sign of the common effect", length(used)), parameter_names)
  used[names(direction)] <- direction
  origin[names(direction)] <- "specified"

  interval_names <- paste0("p <= ", format(cuts, trim = TRUE, digits = 3,
    drop0trailing = TRUE))
  counts <- vapply(seq_along(parameter_names), function(j) {
    use <- valid[, j]
    p <- stats::pnorm(-used[j] * effects[use, j] / standard_errors[use, j])
    as.numeric(tabulate(.ctmaSelectionInterval(p, cuts), length(cuts)))
  }, numeric(length(cuts)))
  counts <- matrix(counts, nrow = length(cuts),
    dimnames = list(interval_names, parameter_names))

  estimate_all <- function(random) {
    keep <- if (random) c("estimate", "SE", "tau2") else c("estimate", "SE")
    rows <- lapply(names(weights), function(model) {
      values <- vapply(seq_along(parameter_names), function(j) {
        .ctmaSelectionEstimate(effects[, j], standard_errors[, j],
          weights = weights[[model]], cuts = cuts, random = random,
          direction = used[[j]])[keep]
      }, numeric(length(keep)))
      matrix(values, nrow = length(keep), dimnames = list(
        paste0(model, c("", " SE", " tau2")[seq_along(keep)]),
        parameter_names))
    })
    do.call(rbind, rows)
  }

  list(
    direction = data.frame(
      Expected = ifelse(used > 0, "positive", "negative"),
      Source = origin, row.names = parameter_names),
    counts = counts,
    common = estimate_all(FALSE),
    random = estimate_all(TRUE),
    weights = matrix(unlist(weights), nrow = length(weights), byrow = TRUE,
      dimnames = list(names(weights), interval_names))
  )
}

# Report sparse p value intervals and failed estimates once per analysis.
.ctmaBiGSelectionWarn <- function(selection, label = "") {
  sparse <- colnames(selection$counts)[
    colSums(selection$counts <= 3) > 0]
  if (length(sparse)) {
    warning("Selection models", label, ": at least one p value interval ",
      "contains three or fewer studies for ", paste(sparse, collapse = ", "),
      ". Interpret these results with caution.", call. = FALSE)
  }
  estimates <- rbind(selection$common, selection$random)
  failed <- colnames(estimates)[colSums(is.na(estimates)) > 0]
  if (length(failed)) {
    warning("Selection models", label, ": some estimates or standard errors ",
      "could not be determined for ", paste(failed, collapse = ", "),
      " and are reported as NA.", call. = FALSE)
  }
  invisible(selection)
}

# Elements added to the 'estimates' list of the ctmaBiG() summary. tau2 and
# drift coefficients are rounded like the other results.
.ctmaBiGSelectionSummary <- function(selection, digits, label = "") {
  result <- list(
    "Expected direction" = selection$direction,
    "Weights" = selection$weights,
    "Number of studies per one-tailed p value interval" = selection$counts,
    "Common effects" = round(selection$common, digits),
    "Random effects" = round(selection$random, digits),
    "Note" = paste0(
      "Sensitivity analysis with a priori weights (Vevea & Woods, 2005). ",
      "The random effects use a maximum likelihood estimate of tau2, whereas ",
      "'Random Effects of Drift Coefficients' uses the DerSimonian-Laird ",
      "estimate. The rows without selection can therefore differ.")
  )
  stats::setNames(list(result), paste0("Selection models", label))
}
