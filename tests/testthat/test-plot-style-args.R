## Common R plotting parameters for ctmaPlot() (requested by Christian on
## 2026-12-12): col, lty, lwd, type and pch as arguments, recycled over the fits
## of ctmaFitList(), e.g. col = c("black", "red"). Before 0.17.4 such arguments
## fell into `...` and were silently ignored; the only route was the
## fitAddSpecs list elements (fit$col <- "red"). No engine is needed.

.sty_labels <- c("V1toV1", "V2toV1", "V1toV2", "V2toV2")
.sty_A <- matrix(c(-.50, .30, .05, -.40), 2, 2, byrow = TRUE)

.sty_native <- function(A = .sty_A, moderated = FALSE) {
  pars <- data.frame(matrix = rep("DRIFT", 4L), row = c(1, 1, 2, 2),
    col = c(1, 2, 1, 2), param = .sty_labels, indvarying = FALSE,
    TI1_effect = FALSE)
  model <- list(n.latent = 2L, pars = pars)
  native <- structure(list(model_spec = list(model = model),
    ctsemjulia_diagnostics = list(population_matrices = list(DRIFT = A))),
    class = "ctJuliaFit")
  fit <- structure(list(studyFitList = native, ctModel = model,
    argumentList = list(scaleTime = 1, activeDirectory = tempdir()),
    studyList = list(
      list(originalStudyNo = 1, delta_t = 1, sampleSize = 100),
      list(originalStudyNo = 2, delta_t = 2, sampleSize = 120))),
    class = c("CoTiMAPooledJuliaFit", "CoTiMAFit"))
  if (moderated) {
    fit$argumentList$mod.type <- "cont"; fit$argumentList$mod.number <- 1
    fit$modelResults <- list(MODconditional = function(values)
      lapply(values, function(v) A + v * diag(c(-.01, -.02))))
  }
  fit
}

.sty_init <- function(A = .sty_A) {
  v <- as.numeric(t(A))
  structure(list(n.latent = 2L, n.studies = 2L,
    modelResults = list(DRIFT = list(v, v), DRIFToriginal_time_scale = list(v, v)),
    parameterNames = list(DRIFT = .sty_labels),
    studyList = list(
      list(originalStudyNo = 1, delta_t = 1, sampleSize = 100),
      list(originalStudyNo = 2, delta_t = 2, sampleSize = 120)),
    statisticsList = list(allDeltas = c(1, 2), allSampleSizes = c(100, 120)),
    argumentList = list(scaleTime = 1, activeDirectory = tempdir())),
    class = "CoTiMAFit")
}

.sty_device <- function(env = parent.frame()) {
  file <- tempfile(fileext = ".pdf"); grDevices::pdf(file)
  withr::defer({ grDevices::dev.off(); unlink(file) }, envir = env)
}

## CoTiMA style: every visible trajectory with its graphical parameters.
.sty_record_cotima <- function(object, ..., via = ctmaPlot) {
  calls <- list()
  orig_plot <- graphics::plot
  local_mocked_bindings(.ctmaPlotSave = function(path) invisible(path),
    .package = "CoTiMA2")
  local_mocked_bindings(plot = function(x, y = NULL, ..., type = "p",
      col = NULL, lty = NULL, lwd = NULL, pch = NULL, xaxt = NULL) {
    # trajectories only: the study markers carry a single finite point
    if (!identical(col, "white") && is.matrix(x) && ncol(x) == 2L &&
        sum(is.finite(x[, 2])) > 2L)
      calls[[length(calls) + 1L]] <<- list(type = type, col = col, lty = lty,
        lwd = lwd, pch = pch)
    orig_plot(x, y, ..., type = type, col = col, lty = lty, lwd = lwd,
      pch = pch, xaxt = xaxt)
  }, .package = "CoTiMA2")
  .sty_device()
  suppressMessages(via(object, activeDirectory = tempdir(), ...))
  calls
}

test_that("plot parameters are validated and recycled over the fits", {
  a <- .ctmaPlotStyleArgs(list(col = c("black", "red"), lty = 2, lwd = NULL,
    type = "b", pch = c(1, 17)), n.fitted.obj = 2L)
  expect_identical(a$col, list("black", "red"))
  expect_identical(a$lty, list(2, 2))
  expect_null(a$lwd)
  expect_identical(a$type, list("b", "b"))
  expect_error(.ctmaPlotStyleArgs(list(col = c("a", "b", "c")), 2L),
    "'col' has 3 values, but 2 fitted object")
  expect_error(.ctmaPlotStyleArgs(list(type = "x"), 1L), "invalid value")
  expect_error(.ctmaPlotStyleArgs(list(lwd = -1), 1L), "invalid value")
  expect_error(.ctmaPlotStyleArgs(list(col = NA), 1L), "NA")
  # a single moderated fit may take one value per moderator value
  m <- .ctmaPlotStyleArgs(list(col = c("a", "b", "c")), 1L, n.mod.values = 3L)
  expect_identical(m$col, list(c("a", "b", "c")))
  expect_error(.ctmaPlotStyleArgs(list(col = c("a", "b")), 1L, n.mod.values = 3L),
    "one per moderator value")
})

test_that("CoTiMA style draws each fit with its own col, lty, lwd, type and pch", {
  calls <- .sty_record_cotima(ctmaFitList(.sty_init(), .sty_native()),
    col = c("black", "red"), lty = c(1, 3), lwd = c(1, 4), type = c("l", "b"),
    pch = c(1, 17), plotEffects = "V2toV1")
  # 2 study curves of the init fit, then the pooled curve
  expect_length(calls, 3L)
  for (k in 1:2) {
    expect_identical(calls[[k]][c("type", "col", "lty", "lwd", "pch")],
      list(type = "l", col = "black", lty = 1, lwd = 1, pch = 1))
  }
  expect_identical(calls[[3]][c("type", "col", "lty", "lwd", "pch")],
    list(type = "b", col = "red", lty = 3, lwd = 4, pch = 17))
})

test_that("arguments override the fitAddSpecs list elements", {
  init <- .sty_init(); init$col <- "green"; init$lwd <- 7
  calls <- .sty_record_cotima(ctmaFitList(init, .sty_native()),
    col = "blue", plotEffects = "V2toV1")
  expect_true(all(vapply(calls, function(z) z$col, "") == "blue"))
  # an element that is not overridden still applies
  expect_identical(calls[[1]]$lwd, 7)
  # without arguments the established defaults are unchanged
  calls <- .sty_record_cotima(ctmaFitList(.sty_init(), .sty_native()),
    plotEffects = "V2toV1")
  expect_identical(vapply(calls, function(z) z$col, ""), c("grey", "grey", "black"))
  expect_identical(vapply(calls, function(z) z$lty, 0), c(1, 1, 2))
})

test_that("plot() passes the parameters through to ctmaPlot()", {
  calls <- .sty_record_cotima(ctmaFitList(.sty_init(), .sty_native()),
    col = c("black", "red"), plotEffects = "V2toV1", via = plot)
  expect_identical(vapply(calls, function(z) z$col, ""), c("black", "black", "red"))
})

test_that("a wrong number of values is refused before plotting", {
  .sty_device()
  expect_error(suppressMessages(ctmaPlot(ctmaFitList(.sty_init(), .sty_native()),
    activeDirectory = tempdir(), col = c("a", "b", "c"))),
    "'col' has 3 values, but 2 fitted object")
})

## ctsem style: one figure; matlines()/matpoints() and the legends are recorded.
.sty_record_ctsem <- function(object, ...) {
  rec <- list(lines = list(), points = list(), legends = list())
  orig_matlines <- graphics::matlines; orig_matpoints <- graphics::matpoints
  orig_legend <- graphics::legend
  local_mocked_bindings(.ctmaPlotSave = function(path) invisible(path),
    .package = "CoTiMA2")
  local_mocked_bindings(matlines = function(x, y, ..., col = NULL, lty = NULL,
      lwd = NULL, type = "l") {
    rec$lines[[length(rec$lines) + 1L]] <<- list(col = col, lty = lty, lwd = lwd,
      type = type, n = NCOL(y))
    orig_matlines(x, y, ..., col = col, lty = lty, lwd = lwd, type = type)
  }, matpoints = function(x, y, ..., col = NULL, pch = NULL) {
    rec$points[[length(rec$points) + 1L]] <<- list(col = col, pch = pch, n = NROW(y))
    orig_matpoints(x, y, ..., col = col, pch = pch)
  }, legend = function(x, y = NULL, legend = NULL, ...) {
    rec$legends[[length(rec$legends) + 1L]] <<- c(list(legend = legend), list(...))
    orig_legend(x, y, legend = legend, ...)
  }, .package = "graphics")
  .sty_device()
  suppressMessages(ctmaPlot(object, activeDirectory = tempdir(), style = "ctsem", ...))
  rec
}

test_that("ctsem style: col per fit, effects told apart by line type", {
  rec <- .sty_record_ctsem(ctmaFitList(.sty_init(), .sty_native()),
    col = c("black", "red"), lwd = c(1, 4), plotCrossEffects = TRUE,
    plotAutoEffects = FALSE)
  # 2 cross effects x 2 fits
  expect_length(rec$lines, 4L)
  init <- Filter(function(z) z$n == 2L, rec$lines)
  pooled <- Filter(function(z) z$n == 1L, rec$lines)
  expect_true(all(vapply(init, function(z) z$col,
    "") == grDevices::adjustcolor("black", alpha.f = .6)))
  expect_true(all(vapply(pooled, function(z) z$col, "") == "red"))
  expect_identical(vapply(pooled, function(z) z$lwd, 0), c(4, 4))
  # the two effects differ in line type, identically in both fits
  expect_identical(vapply(pooled, function(z) z$lty, 0), c(1, 2))
  expect_identical(vapply(init, function(z) z$lty, 0), c(1, 2))
  # the fit legend shows the fit colours
  fitLegend <- rec$legends[[2]]
  expect_identical(fitLegend$col, c("black", "red"))
})

test_that("ctsem style: col and lty per fit mark the effects with symbols", {
  rec <- .sty_record_ctsem(ctmaFitList(.sty_init(), .sty_native()),
    col = c("black", "red"), lty = c(1, 3), plotAutoEffects = FALSE)
  expect_identical(sort(unique(vapply(rec$lines, function(z) z$lty, 0))),
    c(1, 3))
  pch <- vapply(rec$points, function(z) z$pch, 0)
  expect_setequal(unique(pch), c(15, 16))
  expect_identical(rec$legends[[1]]$pch, c(15, 16))
})

test_that("ctsem style: type and pch draw sparse point symbols", {
  rec <- .sty_record_ctsem(.sty_native(), type = "b", pch = 17,
    plotAutoEffects = FALSE)
  expect_length(rec$points, 2L)
  expect_true(all(vapply(rec$points, function(z) z$pch, 0) == 17))
  # symbols on a sparse subset, not on all 301 grid points
  expect_true(all(vapply(rec$points, function(z) z$n, 0L) <= 13L))
  rec <- .sty_record_ctsem(.sty_native(), type = "p", plotAutoEffects = FALSE)
  expect_length(rec$lines, 0L)
  expect_length(rec$points, 2L)
})

test_that("ctsem simple slopes take one value per moderator value", {
  rec <- .sty_record_ctsem(.sty_native(moderated = TRUE), mod.values = c(-1, 0, 1),
    col = c("red", "green", "blue"), lwd = 2, plotEffects = "V2toV1")
  expect_identical(vapply(rec$lines, function(z) z$col, ""),
    c("red", "green", "blue"))
  expect_identical(vapply(rec$lines, function(z) z$lwd, 0), c(2, 2, 2))
  # a single colour keeps one line type per moderator value
  rec <- .sty_record_ctsem(.sty_native(moderated = TRUE), mod.values = c(-1, 0, 1),
    col = "black", plotEffects = "V2toV1")
  expect_identical(vapply(rec$lines, function(z) z$lty, 0), c(1, 2, 3))
})
