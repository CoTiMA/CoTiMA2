## Regression tests for three plotting defects reported by Christian on
## 2026-12-11 (after 0.17.0):
##   1. style = "CoTiMA" drew no trajectory for a native full fit (ctmaFit),
##      only the marker at the study interval. Cause: the styling options were
##      read with `$`, which matches names partially, so `fit$col` returned the
##      native fit's `collapsedScales` element (an empty data frame) and the
##      pooled curve was drawn without a visible colour.
##   2. ctmaFitList(initFit, fullFit) failed with "subscript out of bounds"
##      whenever one fit carried no statisticsList, because `x[[i]] <- NULL`
##      does not create list element i.
##   3. style = "ctsem" collapsed the primary studies of an init fit into one
##      averaged curve, so several init fits (and init plus full fits) could
##      not be compared study by study.
## No engine is needed: the fits are fixtures or bundled objects.

.combo_labels <- c("V1toV1", "V1toV2", "V2toV1", "V2toV2")

.combo_pooled <- function(drift = matrix(c(-.4, .1, .2, -.6), 2, 2, byrow = TRUE),
    statistics = FALSE) {
  model <- list(n.latent = 2L, pars = data.frame(
    matrix = rep("DRIFT", 4L), param = .combo_labels,
    indvarying = FALSE, TI1_effect = FALSE))
  native <- structure(
    list(model_spec = list(model = model),
      ctsemjulia_diagnostics = list(population_matrices = list(DRIFT = drift))),
    class = "ctJuliaFit")
  fit <- list(studyFitList = native, ctModel = model,
    parameterNames = list(DRIFT = .combo_labels),
    # A real native pooled fit carries this element; `$col` partially
    # matched it before the fix.
    collapsedScales = data.frame(),
    argumentList = list(scaleTime = 1, activeDirectory = tempdir()),
    studyList = list(
      list(originalStudyNo = 1, delta_t = 1, sampleSize = 100),
      list(originalStudyNo = 2, delta_t = 2, sampleSize = 120),
      list(originalStudyNo = 3, delta_t = 3, sampleSize = 140)))
  if (statistics) {
    fit$statisticsList <- list(allDeltas = c(1, 2, 3),
      allSampleSizes = c(100, 120, 140))
  }
  structure(fit, class = c("CoTiMAPooledJuliaFit", "CoTiMAFit"))
}

.combo_bundled <- function(name) {
  e <- new.env()
  utils::data(list = name, package = "CoTiMA2", envir = e)
  e[[name]]
}

## Runs ctmaPlot on a throw-away pdf device and records every curve drawn with
## plot(type = "l") or matlines(), together with its colour and width. The
## originals are captured first, so the recorder does not call itself.
.combo_record <- function(object, ...) {
  calls <- list()
  orig_plot <- graphics::plot; orig_matlines <- graphics::matlines
  record <- function(kind) function(x, y = NULL, ..., col = NULL, lwd = NULL) {
    calls[[length(calls) + 1L]] <<- list(kind = kind, col = col, lwd = lwd,
      type = list(...)$type)
    switch(kind,
      plot = orig_plot(x, y, ..., col = col, lwd = lwd),
      matlines = orig_matlines(x, y, ..., col = col, lwd = lwd))
  }
  local_mocked_bindings(.ctmaPlotSave = function(path) invisible(path),
    .package = "CoTiMA2")
  local_mocked_bindings(plot = record("plot"), .package = "CoTiMA2")
  local_mocked_bindings(matlines = record("matlines"), .package = "graphics")
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)
  suppressMessages(ctmaPlot(ctmaFitObject = object,
    activeDirectory = tempdir(), ...))
  calls
}

test_that("the CoTiMA style draws the trajectory of a native full fit", {
  calls <- .combo_record(.combo_pooled())
  curves <- Filter(function(z) identical(z$kind, "plot") &&
    identical(z$type, "l") && !identical(z$col, "white"), calls)
  # one curve per effect (2 auto + 2 cross), each in a visible colour
  expect_length(curves, 4L)
  for (z in curves) {
    expect_true(is.character(z$col) && length(z$col) == 1L, info = deparse(z$col))
    expect_identical(z$col, "black")
  }
})

test_that("user styling options are still honoured by exact name", {
  fit <- .combo_pooled(); fit$col <- "red"
  calls <- .combo_record(fit)
  curves <- Filter(function(z) identical(z$kind, "plot") &&
    identical(z$type, "l") && !identical(z$col, "white"), calls)
  expect_true(length(curves) > 0L)
  expect_true(all(vapply(curves, function(z) identical(z$col, "red"), logical(1))))
})

test_that("a fit list mixes fits with and without statisticsList", {
  with_stats <- .combo_pooled(statistics = TRUE)
  without <- .combo_pooled(drift = diag(c(-.3, -.5)))
  for (style in c("CoTiMA", "ctsem")) {
    expect_no_error(.combo_record(ctmaFitList(with_stats, without),
      style = style))
    expect_no_error(.combo_record(ctmaFitList(without, with_stats),
      style = style))
  }
})

test_that("bundled init and full fits plot together in both styles", {
  init <- .combo_bundled("CoTiMAInitFit_6")
  full <- .combo_bundled("CoTiMAFullFit_6")
  # the full fit is stored without statisticsList, which used to abort
  expect_null(full$statisticsList)
  for (style in c("CoTiMA", "ctsem")) {
    expect_no_error(.combo_record(full, style = style))
    expect_no_error(.combo_record(ctmaFitList(init, full), style = style))
  }
})

test_that("the ctsem style draws every primary study of an init fit", {
  init <- .combo_bundled("CoTiMAInitFit_6")
  full <- .combo_bundled("CoTiMAFullFit_6")
  nStudies <- init$n.studies

  calls <- .combo_record(init, style = "ctsem")
  drawn <- Filter(function(z) identical(z$kind, "matlines"), calls)
  # one matlines call per effect; the study curves are separate columns
  expect_length(drawn, 4L)

  # Count the curves themselves by recording the y matrices.
  ncols <- integer(0)
  local_mocked_bindings(matlines = function(x, y, ...) {
    ncols <<- c(ncols, NCOL(y)); invisible(NULL)
  }, .package = "graphics")
  local_mocked_bindings(.ctmaPlotSave = function(path) invisible(path),
    .package = "CoTiMA2")
  file <- tempfile(fileext = ".pdf"); grDevices::pdf(file)
  suppressMessages(ctmaPlot(ctmaFitList(init, init, full),
    activeDirectory = tempdir(), style = "ctsem"))
  grDevices::dev.off(); unlink(file)
  # per effect: two init fits with one curve per study, then the pooled curve
  expect_equal(ncols, rep(c(nStudies, nStudies, 1L), times = 4L))
})
