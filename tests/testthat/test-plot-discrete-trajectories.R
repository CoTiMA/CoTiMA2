## Regression tests for the drift plots of pooled CoTiMA fits.
##
## Reported on 2026-12-10: the expected trajectories over discrete time
## intervals were no longer plotted, and moderated analyses plotted nothing.
## The diagnosis is recorded in these tests:
##   1. The trajectories are computed and drawn: one curve per effect on the
##      full interval grid, with the fitted study interval marked on the curve.
##   2. ctmaPlot() must not emit blank pages. An explicit plot.new() in front of
##      the first plot() call wasted one empty page per effect block.
##   3. Moderated and study-varying native fits draw one conditional curve per
##      moderator value. The curves come from a conditional evaluator that
##      ctsem evaluates (R/ctmaPlotNativeConditional.R); the tests inject one so
##      that no estimation engine is needed.

.trajectory_native_fit <- function(drift = diag(c(-.4, -.6))) {
  model <- list(n.latent = 2L, pars = data.frame(
    matrix = rep("DRIFT", 4L),
    param = c("V1toV1", "V1toV2", "V2toV1", "V2toV2"),
    indvarying = FALSE, TI1_effect = FALSE))
  native <- structure(
    list(model_spec = list(model = model),
      ctsemjulia_diagnostics = list(population_matrices = list(DRIFT = drift))),
    class = "ctJuliaFit")
  structure(
    list(studyFitList = native, ctModel = model,
      argumentList = list(scaleTime = 1, activeDirectory = tempdir()),
      studyList = list(
        list(originalStudyNo = 1, delta_t = 1, sampleSize = 100),
        list(originalStudyNo = 2, delta_t = 2, sampleSize = 100),
        list(originalStudyNo = 3, delta_t = 3, sampleSize = 100))),
    class = c("CoTiMAPooledJuliaFit", "CoTiMAFit"))
}

## Run ctmaPlot() on a null device and record every plot() call. The save
## helper is stubbed out so the test never writes image files.
.trajectory_capture <- function(object, ...) {
  state <- new.env(parent = emptyenv())
  state$plots <- list()
  f <- ctmaPlot
  env <- new.env(parent = environment(f))
  env$.ctmaPlotSave <- function(path) invisible(path)
  env$plot <- function(x, ...) {
    state$plots[[length(state$plots) + 1L]] <- list(x = x, args = list(...))
    graphics::plot(x, ...)
  }
  body(f) <- as.call(c(as.list(body(f)), quote(invisible(environment()))))
  environment(f) <- env
  grDevices::pdf(file = NULL)
  device <- grDevices::dev.cur()
  on.exit(if (device %in% grDevices::dev.list()) grDevices::dev.off(device), add = TRUE)
  state$local <- suppressMessages(do.call(f, c(list(ctmaFitObject = object), list(...))))
  state
}

## A trajectory is a multi-row matrix drawn as a line; the study marker reuses
## the same matrix with type "b" and a single non-missing interval.
.trajectory_curves <- function(state) Filter(function(p)
  is.matrix(p$x) && nrow(p$x) > 1L && identical(p$args$type, "l"), state$plots)

.trajectory_dots <- function(state) Filter(function(p)
  is.matrix(p$x) && nrow(p$x) > 1L && identical(p$args$type, "b"), state$plots)

.trajectory_bytes <- function(path) readBin(path, "raw", file.info(path)$size)

.trajectory_blank_page <- function() {
  path <- tempfile(fileext = ".png")
  on.exit(unlink(path), add = TRUE)
  grDevices::png(path, width = 640, height = 640)
  graphics::plot.new()
  grDevices::dev.off()
  .trajectory_bytes(path)
}

test_that("expected trajectories are drawn over the discrete time intervals", {
  state <- .trajectory_capture(.trajectory_native_fit(), plot.type = "drift")
  curves <- .trajectory_curves(state)
  # two auto-regressive and two cross-lagged effects of two latent variables
  expect_length(curves, 4L)
  for (curve in curves) {
    expect_equal(curve$x[, 1], 1:6)
    expect_true(all(is.finite(curve$x[, 2])))
  }
  # a negative drift diagonal implies decaying auto-regressive trajectories
  expect_true(all(diff(curves[[1]]$x[, 2]) < 0))
  expect_true(all(diff(curves[[2]]$x[, 2]) < 0))
})

test_that("trajectories equal the discrete-time expectation exp(drift * interval)", {
  curves <- .trajectory_curves(.trajectory_capture(.trajectory_native_fit(),
    plot.type = "drift"))
  expect_equal(curves[[1]]$x[, 2], exp(-0.4 * 1:6))
  expect_equal(curves[[2]]$x[, 2], exp(-0.6 * 1:6))
})

test_that("the fitted study interval is marked on the trajectory", {
  state <- .trajectory_capture(.trajectory_native_fit(), plot.type = "drift")
  curves <- .trajectory_curves(state)
  dots <- .trajectory_dots(state)
  expect_length(dots, length(curves))
  for (i in seq_along(dots)) {
    marked <- which(!is.na(dots[[i]]$x[, 1]))
    expect_equal(length(marked), 1L)
    expect_equal(dots[[i]]$x[marked, 1], 2) # mean of the intervals 1, 2 and 3
    expect_equal(dots[[i]]$x[marked, 2], curves[[i]]$x[marked, 2])
  }
})

test_that("drift plots do not emit blank pages", {
  skip_if_not(capabilities("png"), "PNG device is not available")
  # .ctmaPlotSave() copies with dev.copy() and closes with dev.off(); whether
  # that closes the recording device too depends on the device stack, so the
  # save is mocked away and only the pages opened by plot.new()/plot() count.
  local_mocked_bindings(
    .ctmaPlotSave = function(path) invisible(path), .package = "CoTiMA2")
  dir <- tempfile("trajectory-pages")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  grDevices::png(file.path(dir, "page%02d.png"), width = 640, height = 640)
  status <- try(suppressMessages(ctmaPlot(ctmaFitObject = .trajectory_native_fit(),
    plot.type = "drift", activeDirectory = tempdir())), silent = TRUE)
  grDevices::dev.off()
  expect_false(inherits(status, "try-error"), info = as.character(status))
  pages <- sort(list.files(dir, pattern = "[.]png$", full.names = TRUE))
  expect_length(pages, 4L)
  blank <- .trajectory_blank_page()
  is_blank <- vapply(pages, function(path) identical(.trajectory_bytes(path), blank),
    logical(1))
  expect_false(any(is_blank))
})

test_that("moderated native fits draw one conditional curve per moderator value", {
  fit <- .trajectory_native_fit()
  fit$ctModel$pars$TI1_effect[2] <- TRUE
  seen <- new.env(parent = emptyenv())
  seen$values <- NULL
  fit$modelResults$MODconditional <- function(values) {
    seen$values <- values
    lapply(values, function(v) diag(c(-.4, -.6) * (1 + 0.1 * v)))
  }
  state <- .trajectory_capture(fit, plot.type = "drift", mod.values = c(-1, 0, 1))
  expect_equal(seen$values, c(-1, 0, 1))
  curves <- .trajectory_curves(state)
  # four effects, one curve per moderator value each
  expect_length(curves, 12L)
  expect_true(all(vapply(curves, function(curve) all(is.finite(curve$x[, 2])),
    logical(1))))
  # the curves must differ between moderator values
  expect_false(isTRUE(all.equal(curves[[1]]$x[, 2], curves[[2]]$x[, 2])))
  expect_false(isTRUE(all.equal(curves[[2]]$x[, 2], curves[[3]]$x[, 2])))
})

test_that("study-varying native drift draws conditional curves as well", {
  fit <- .trajectory_native_fit()
  fit$ctModel$pars$indvarying[1] <- TRUE
  fit$modelResults$MODconditional <- function(values)
    lapply(values, function(v) diag(c(-.4, -.6) * (1 + 0.1 * v)))
  state <- .trajectory_capture(fit, plot.type = "drift", mod.values = c(-1, 1))
  expect_length(.trajectory_curves(state), 8L)
})

test_that("native fits without a usable conditional evaluator are still rejected", {
  fit <- .trajectory_native_fit()
  fit$ctModel$pars$TI1_effect[2] <- TRUE
  # the fixture stores no TIpred names, so no evaluator can be built
  grDevices::pdf(file = NULL)
  device <- grDevices::dev.cur()
  on.exit(if (device %in% grDevices::dev.list()) grDevices::dev.off(device), add = TRUE)
  expect_error(suppressMessages(ctmaPlot(ctmaFitObject = fit, plot.type = "drift",
    activeDirectory = tempdir())), "conditional curves")
})

test_that("the conditional evaluator needs exactly one fitted moderator", {
  native <- structure(list(
    model_spec = list(model = list(TIpredNames = c("TI1", "TI2"))),
    estimate = list(raw = c(a = .1), rawposterior = matrix(.1, 2L, 1L))),
    class = "ctJuliaFit")
  pars <- data.frame(matrix = c("DRIFT", "DRIFT"), param = c("V1toV1", "V2toV2"),
    indvarying = FALSE, TI1_effect = c(FALSE, TRUE), TI2_effect = c(FALSE, FALSE))
  expect_true(is.function(.ctmaPlotNativeConditional(native, pars, 1:2)))
  # two moderators would need a grid of curves, not a single one
  pars$TI2_effect[2] <- TRUE
  expect_null(.ctmaPlotNativeConditional(native, pars, 1:2))
  # no moderator effect on DRIFT at all
  expect_null(.ctmaPlotNativeConditional(native, pars[1L, , drop = FALSE], 1L))
})
