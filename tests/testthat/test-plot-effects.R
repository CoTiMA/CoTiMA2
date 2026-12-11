## `plotEffects` selects individual effects by their DRIFT labels, and a pooled
## fit that lacks statisticsList must still be plottable. Both were added on
## 2026-12-11 after Christian reported that full fits (but not init fits) lost
## their trajectories when yLimitsForEffects was set.

.effects_labels <- c("V1toV1", "V1toV2", "V2toV1", "V2toV2")

.effects_fit <- function(drift = diag(c(-.4, -.6))) {
  model <- list(n.latent = 2L, pars = data.frame(
    matrix = rep("DRIFT", 4L),
    param = .effects_labels,
    indvarying = FALSE, TI1_effect = FALSE))
  native <- structure(
    list(model_spec = list(model = model),
      ctsemjulia_diagnostics = list(population_matrices = list(DRIFT = drift))),
    class = "ctJuliaFit")
  structure(
    list(studyFitList = native, ctModel = model,
      parameterNames = list(DRIFT = .effects_labels),
      argumentList = list(scaleTime = 1, activeDirectory = tempdir()),
      studyList = list(
        list(originalStudyNo = 1, delta_t = 1, sampleSize = 100),
        list(originalStudyNo = 2, delta_t = 2, sampleSize = 100),
        list(originalStudyNo = 3, delta_t = 3, sampleSize = 100))),
    class = c("CoTiMAPooledJuliaFit", "CoTiMAFit"))
}

.effects_pages <- function(object, ...) {
  skip_if_not(capabilities("png"), "PNG device is not available")
  dir <- tempfile("effects-pages"); dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  local_mocked_bindings(.ctmaPlotSave = function(path) invisible(path),
    .package = "CoTiMA2")
  grDevices::png(file.path(dir, "page%02d.png"), width = 640, height = 640)
  status <- try(suppressMessages(ctmaPlot(ctmaFitObject = object,
    activeDirectory = tempdir(), plot.type = "drift", ...)), silent = TRUE)
  grDevices::dev.off()
  expect_false(inherits(status, "try-error"), info = as.character(status))
  length(list.files(dir))
}

test_that("plotEffects resolves DRIFT labels to effect columns", {
  auto <- 1L; cross <- c(2L, 3L); labels <- list(.effects_labels)
  expect_equal(.ctmaPlotEffectColumns("V1toV2", auto, cross, labels, 2L), 2L)
  expect_equal(.ctmaPlotEffectColumns(c("V2toV1", "V1toV1"), auto, cross,
    labels, 2L), c(3L, 1L))
  # the spelling used in the figures is tolerated
  expect_equal(.ctmaPlotEffectColumns("V1 to V2", auto, cross, labels, 2L), 2L)
  # logical shorthand for all / none
  expect_equal(.ctmaPlotEffectColumns(TRUE, auto, cross, labels, 2L),
    c(1L, 2L, 3L))
  expect_equal(.ctmaPlotEffectColumns(FALSE, auto, cross, labels, 2L),
    integer(0))
})

test_that("plotEffects names unknown effects and lists the available ones", {
  args <- list(1L, c(2L, 3L), list(.effects_labels), 2L)
  expect_error(do.call(.ctmaPlotEffectColumns, c(list("V3toV1"), args)),
    "unknown effects: V3toV1")
  expect_error(do.call(.ctmaPlotEffectColumns, c(list("V3toV1"), args)),
    "Available effects are: V1toV1, V1toV2, V2toV1, V2toV2")
  expect_error(do.call(.ctmaPlotEffectColumns, c(list(1:2), args)),
    "character vector")
  expect_error(.ctmaPlotEffectColumns("V1toV1", 1L, c(2L, 3L), list(NULL), 2L),
    "no DRIFT effect labels")
})

test_that("plotEffects limits the figure to the selected effects", {
  # one figure per effect in the CoTiMA layout
  expect_equal(.effects_pages(.effects_fit()), 4L)
  expect_equal(.effects_pages(.effects_fit(),
    plotEffects = c("V1toV2", "V2toV1")), 2L)
  expect_equal(.effects_pages(.effects_fit(), plotEffects = "V1toV1"), 1L)
  # the cross-only selection must not inherit the auto-effect sentinel range
  expect_equal(.effects_pages(.effects_fit(),
    plotEffects = c("V1toV2", "V2toV1")), 2L)
})

test_that("a pooled fit without statisticsList is still plotted", {
  fit <- .effects_fit()
  fit$statisticsList <- NULL
  # the intervals of the three studies are the only remaining source
  expect_equal(.effects_pages(fit), 4L)
})

test_that("yLimitsForEffects warns when it cuts the curves away", {
  skip_if_not(capabilities("png"), "PNG device is not available")
  local_mocked_bindings(.ctmaPlotSave = function(path) invisible(path),
    .package = "CoTiMA2")
  grDevices::png(tempfile(fileext = ".png"), width = 640, height = 640)
  on.exit(grDevices::dev.off(), add = TRUE)
  # the cross effects of this fit are 0, so a window around 0 does not clip;
  # a window far away does
  expect_warning(suppressMessages(ctmaPlot(ctmaFitObject = .effects_fit(),
    activeDirectory = tempdir(), plot.type = "drift",
    yLimitsForEffects = c(.5, .6))), "cuts the cross-effect curves")
  # a window that contains the data must stay silent
  expect_no_warning(suppressMessages(ctmaPlot(ctmaFitObject = .effects_fit(),
    activeDirectory = tempdir(), plot.type = "drift",
    yLimitsForEffects = c(-1, 1))))
})
