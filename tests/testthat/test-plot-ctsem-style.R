## `style = "ctsem"` follows Section 4.7 of the ctsem book: all requested effects
## in ONE figure, discrete-time effects on the y-axis, the time interval on the
## x-axis. The CoTiMA default must stay unchanged (one figure per effect, with
## the fitted study interval marked).

.ctsem_native_fit <- function(drift = diag(c(-.4, -.6))) {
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

## Count the pages a call writes. The save helper is stubbed out, because the
## pages under test are opened by plot()/lines() and not by the save.
.ctsem_pages <- function(..., style) {
  skip_if_not(capabilities("png"), "PNG device is not available")
  dir <- tempfile("ctsem-pages"); dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  local_mocked_bindings(.ctmaPlotSave = function(path) invisible(path),
    .package = "CoTiMA2")
  grDevices::png(file.path(dir, "page%02d.png"), width = 640, height = 640)
  status <- try(suppressMessages(ctmaPlot(ctmaFitObject = .ctsem_native_fit(),
    activeDirectory = tempdir(), style = style, ...)), silent = TRUE)
  grDevices::dev.off()
  expect_false(inherits(status, "try-error"), info = as.character(status))
  sort(list.files(dir, full.names = TRUE))
}

test_that("style defaults to the unchanged CoTiMA layout", {
  expect_identical(eval(formals(ctmaPlot)$style), c("CoTiMA", "ctsem"))
  expect_error(suppressMessages(ctmaPlot(ctmaFitObject = .ctsem_native_fit(),
    activeDirectory = tempdir(), style = "nonsense")), "arg")
})

test_that("the CoTiMA style still draws one figure per effect", {
  # two auto-regressive and two cross-lagged effects
  expect_length(.ctsem_pages(plot.type = "drift", style = "CoTiMA"), 4L)
})

test_that("the ctsem style puts all effects into a single figure", {
  expect_length(.ctsem_pages(plot.type = "drift", style = "ctsem"), 1L)
})

test_that("the ctsem style honours the effect selection", {
  expect_length(.ctsem_pages(plot.type = "drift", style = "ctsem",
    plotAutoEffects = FALSE), 1L)
  # with no effect requested nothing is drawn
  expect_length(.ctsem_pages(plot.type = "drift", style = "ctsem",
    plotAutoEffects = FALSE, plotCrossEffects = FALSE), 0L)
})

test_that("the ctsem style draws several fits into one shared figure", {
  skip_if_not(capabilities("png"), "PNG device is not available")
  dir <- tempfile("ctsem-multi"); dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  local_mocked_bindings(.ctmaPlotSave = function(path) invisible(path),
    .package = "CoTiMA2")
  fits <- list(.ctsem_native_fit(), .ctsem_native_fit(diag(c(-.2, -.3))))
  grDevices::png(file.path(dir, "page%02d.png"), width = 640, height = 640)
  status <- try(suppressMessages(ctmaPlot(ctmaFitObject = fits,
    activeDirectory = tempdir(), plot.type = "drift", style = "ctsem")),
    silent = TRUE)
  grDevices::dev.off()
  expect_false(inherits(status, "try-error"), info = as.character(status))
  # one shared figure, not one per fit
  expect_length(list.files(dir), 1L)
})

test_that("the ctsem style rejects plot types it does not implement", {
  # A funnel plot needs no estimation engine and passes the compatibility
  # checks, so the style guard is what stops it.
  x <- structure(list(n.studies = 1L, n.latent = 2L, plot.type = "funnel",
    studyList = list(list(originalStudyNo = 1, delta_t = 1)),
    modelResults = list(DRIFT = matrix(c(-.4, 0, 0, -.6), 2, 2)),
    argumentList = list(activeDirectory = tempdir(), scaleTime = 1)),
    class = "CoTiMAFit")
  expect_error(suppressMessages(ctmaPlot(ctmaFitObject = x,
    activeDirectory = tempdir(), style = "ctsem")),
    "implemented for plot.type = \"drift\" only")
})

test_that("the ctsem curves are the discrete-time effects of the drift matrix", {
  drift <- matrix(c(-.4, .3, .1, -.6), 2, 2, byrow = TRUE)
  dd <- function(m, t, j) {
    row <- ceiling(j / 2); col <- j - (row - 1L) * 2L
    expm::expm(m * t)[row, col]
  }
  grid <- seq(0, 6, by = .5)

  # effect 2 is the (1, 2) entry, i.e. V1 -> V2, in row-major order
  expect_equal(.ctmaPlotCtsemCurve(drift, dd, grid, 2L)[, 1],
    vapply(grid, function(t) expm::expm(drift * t)[1, 2], numeric(1)))
  expect_equal(.ctmaPlotCtsemCurve(drift, dd, grid, 3L)[, 1],
    vapply(grid, function(t) expm::expm(drift * t)[2, 1], numeric(1)))
  # interval 0: nothing has had time to act
  expect_equal(.ctmaPlotCtsemCurve(drift, dd, grid, 1L)[1], 1)
  expect_equal(.ctmaPlotCtsemCurve(drift, dd, grid, 2L)[1], 0)
})

test_that("several study profiles stay separate ctsem curves", {
  # Reported on 2026-12-11: an init fit was drawn as one averaged curve, so
  # the individual primary studies were not visible in style = "ctsem".
  dd <- function(m, t, j) m[1, 1] * t
  driftAt <- function(h) matrix(c(h, 0, 0, 0), 2, 2)
  grid <- c(0, 1, 2)

  expect_equal(.ctmaPlotCtsemCurve(driftAt, dd, grid, 1L, profiles = 2L),
    cbind(c(0, 1, 2), c(0, 2, 4)))
  # a single profile is returned as a one-column matrix
  expect_equal(.ctmaPlotCtsemCurve(driftAt(1), dd, grid, 1L, profiles = 1L),
    matrix(c(0, 1, 2), ncol = 1L))
})
