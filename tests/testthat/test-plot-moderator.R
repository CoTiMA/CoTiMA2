## Moderator plots, requested by Christian on 2026-12-12 after the night review.
##
## 1. Point estimate (night review, point 3): native moderated curves averaged
##    pop_DRIFT over the raw draws (posterior mean), while unmoderated curves
##    (population_matrices$DRIFT), summary() and ctmaTables() use the optimized
##    raw vector (mode) for ML/MAP fits. The curves therefore did not match the
##    tables. They now follow pointEstimate like ctmaTables(moderatorProfiles=).
## 2. style = "ctsem" refused moderated fits. It now draws the simple slopes of
##    ctsem book Section 9.3: one figure per effect, one line per moderator
##    value, interval grid from 0.
## No engine is needed: ctsem's .ctBackendPopArrays() is mocked.

.mod_labels <- c("V1toV1", "V2toV1", "V1toV2", "V2toV2")
.mod_A <- matrix(c(-.50, .30,
                    .05, -.40), 2, 2, byrow = TRUE)
## The moderator acts on V2toV1 = DRIFT[1, 2] with the raw coefficient.
.mod_M <- matrix(c(0, 1, 0, 0), 2, 2, byrow = TRUE)

.mod_mock_engine <- function() {
  testthat::local_mocked_bindings(.ctBackendPopArrays = function(fit, samples,
      tipreds) {
    out <- array(NA_real_, c(nrow(samples), 2L, 2L))
    for (s in seq_len(nrow(samples))) {
      out[s, , ] <- .mod_A + samples[s, 1L] * tipreds[1L, 1L] * .mod_M
    }
    list(pop_DRIFT = out)
  }, .package = "ctsem", .env = parent.frame())
}

## Native pooled ML fit with one continuous moderator (TI1) on V2toV1.
## Optimized raw coefficient .3, draws .1, .2, .9 (mean .4).
.mod_fit <- function(pointEstimate = "auto", estimation = "ML") {
  pars <- data.frame(matrix = rep("DRIFT", 4L), row = c(1, 1, 2, 2),
    col = c(1, 2, 1, 2), param = .mod_labels, indvarying = FALSE,
    TI1_effect = c(FALSE, TRUE, FALSE, FALSE))
  model <- list(n.latent = 2L, pars = pars, TIpredNames = "TI1")
  native <- structure(list(model_spec = list(model = model),
    estimation = estimation,
    estimate = list(raw = .3, rawposterior = matrix(c(.1, .2, .9), ncol = 1L)),
    ctsemjulia_diagnostics = list(population_matrices = list(DRIFT = .mod_A))),
    class = "ctJuliaFit")
  structure(list(studyFitList = native, ctModel = model,
    argumentList = list(scaleTime = 1, activeDirectory = tempdir(),
      pointEstimate = pointEstimate, mod.type = "cont", mod.number = 1),
    studyList = list(
      list(originalStudyNo = 1, delta_t = 1, sampleSize = 100),
      list(originalStudyNo = 2, delta_t = 2, sampleSize = 120))),
    class = c("CoTiMAPooledJuliaFit", "CoTiMAFit"))
}

test_that("moderated native curves use the optimized estimate for ML fits", {
  .mod_mock_engine()
  x <- suppressMessages(.ctmaPlotCompatible(.mod_fit()))
  f <- x$modelResults$MODconditional
  expect_identical(attr(f, "pointEstimate"), "mode")
  d <- f(c(-1, 2))
  expect_equal(d[[1]], .mod_A - .3 * .mod_M)
  expect_equal(d[[2]], .mod_A + .6 * .mod_M)
  # moderator value 0 reproduces the unmoderated point estimate exactly
  expect_equal(f(0)[[1]], .mod_A)
})

test_that("pointEstimate = 'mean' and Bayesian fits average the draws", {
  .mod_mock_engine()
  f <- suppressMessages(.ctmaPlotCompatible(.mod_fit("mean")))$modelResults$MODconditional
  expect_identical(attr(f, "pointEstimate"), "mean")
  expect_equal(f(1)[[1]], .mod_A + .4 * .mod_M)
  f <- suppressMessages(.ctmaPlotCompatible(
    .mod_fit(estimation = "Bayes")))$modelResults$MODconditional
  expect_equal(f(1)[[1]], .mod_A + .4 * .mod_M)
})

test_that("pointEstimate = 'mode' without an optimum is refused", {
  .mod_mock_engine()
  native <- .mod_fit()$studyFitList
  native$estimation <- "Bayes"
  expect_error(.ctmaPlotNativeConditional(native, native$model_spec$model$pars,
    2L, pointEstimate = "mode"), "Optimized raw values are unavailable")
})

test_that("CoTiMA-style moderated curves match the tables' point estimate", {
  .mod_mock_engine()
  rec <- list()
  local_mocked_bindings(.ctmaPlotSave = function(path) invisible(path),
    .package = "CoTiMA2")
  orig_plot <- graphics::plot
  local_mocked_bindings(plot = function(x, y = NULL, ..., type = "p", col = NULL) {
    if (identical(type, "l") && !identical(col, "white") && is.matrix(x))
      rec[[length(rec) + 1L]] <<- x
    orig_plot(x, y, ..., type = type, col = col)
  }, .package = "CoTiMA2")
  file <- tempfile(fileext = ".pdf"); grDevices::pdf(file)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)
  suppressMessages(ctmaPlot(.mod_fit(), activeDirectory = tempdir(),
    mod.values = c(-1, 1), plotEffects = "V2toV1"))
  expect_length(rec, 2L)
  for (k in 1:2) {
    A <- .mod_A + c(-1, 1)[k] * .3 * .mod_M
    xy <- rec[[k]]; ok <- is.finite(xy[, 1]) & is.finite(xy[, 2])
    expect_equal(xy[ok, 2], vapply(xy[ok, 1], function(t)
      OpenMx::expm(A * t)[1, 2], numeric(1)), tolerance = 1e-8)
  }
})

## Records the simple-slopes figures of style = "ctsem": the curves drawn by
## matlines() and the file each figure is saved to.
.mod_record_ctsem <- function(object, ...) {
  figures <- list(); pending <- NULL; legends <- list()
  orig_matlines <- graphics::matlines; orig_legend <- graphics::legend
  local_mocked_bindings(.ctmaPlotSave = function(path) {
    figures[[basename(path)]] <<- pending; pending <<- NULL; invisible(path)
  }, .package = "CoTiMA2")
  local_mocked_bindings(matlines = function(x, y, ...) {
    # one matlines() call per moderator value: collect them column by column
    pending <<- list(x = x, y = cbind(pending$y, as.matrix(y)))
    orig_matlines(x, y, ...)
  }, legend = function(x, y = NULL, legend = NULL, ...) {
    legends[[length(legends) + 1L]] <<- legend
    orig_legend(x, y, legend = legend, ...)
  }, .package = "graphics")
  file <- tempfile(fileext = ".pdf"); grDevices::pdf(file)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)
  suppressMessages(ctmaPlot(object, activeDirectory = tempdir(),
    style = "ctsem", ...))
  list(figures = figures, legends = legends)
}

test_that("style = 'ctsem' draws simple slopes for a moderated fit", {
  .mod_mock_engine()
  values <- c(-1, 0, 1)
  rec <- .mod_record_ctsem(.mod_fit(), mod.values = values)
  # one figure per effect, named by the effect
  expect_setequal(names(rec$figures),
    paste0("ctmaPlot Simple Slopes ", .mod_labels, ".png"))
  for (label in .mod_labels) {
    fig <- rec$figures[[paste0("ctmaPlot Simple Slopes ", label, ".png")]]
    ij <- as.integer(regmatches(label, gregexpr("[0-9]+", label))[[1]])
    # the book's grid starts at 0
    expect_equal(fig$x[1], 0)
    expect_identical(ncol(fig$y), length(values))
    for (k in seq_along(values)) {
      A <- .mod_A + values[k] * .3 * .mod_M
      expect_equal(fig$y[, k], vapply(fig$x, function(t)
        OpenMx::expm(A * t)[ij[2], ij[1]], numeric(1)), tolerance = 1e-8,
        label = paste("simple slope", label, "at", values[k]))
    }
  }
  expect_identical(rec$legends[[1]], paste0("Moderator = ", values))
  # the moderated effect V2toV1 differs between moderator values, V1toV2 too
  # (through the system), the curves are not copies of each other
  y <- rec$figures[["ctmaPlot Simple Slopes V2toV1.png"]]$y
  expect_gt(max(abs(y[, 3] - y[, 1])), .01)
})

test_that("style = 'ctsem' honours plotEffects for moderated fits", {
  .mod_mock_engine()
  rec <- .mod_record_ctsem(.mod_fit(), mod.values = c(-1, 1),
    plotEffects = c("V2toV1", "V1toV2"))
  expect_setequal(names(rec$figures), c("ctmaPlot Simple Slopes V2toV1.png",
    "ctmaPlot Simple Slopes V1toV2.png"))
})

test_that("style = 'ctsem' plots a moderated fit only on its own", {
  .mod_mock_engine()
  plain <- .mod_fit(); plain$ctModel$pars$TI1_effect <- FALSE
  plain$studyFitList$model_spec$model$pars$TI1_effect <- FALSE
  file <- tempfile(fileext = ".pdf"); grDevices::pdf(file)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)
  expect_error(suppressMessages(ctmaPlot(ctmaFitList(.mod_fit(), plain),
    activeDirectory = tempdir(), style = "ctsem", mod.values = c(-1, 1))),
    "one moderated fit at a time")
})
