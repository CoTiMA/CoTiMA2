## Regression tests for the night review of 2026-12-12 (finding 1):
## ctmaPlot(ctmaFitList(initFit, fullFit)) drew the wrong cross-lagged effect of
## a native full fit under the label of the init fit.
##
## Cause: every stored CoTiMA fit (ctmaInit(), Stan ctmaFit(), the bundled
## examples) lists DRIFT row by row (V1toV1, V2toV1, V1toV2, V2toV2), but the
## native plot adapter .ctmaPlotNativePooled() stored it column by column
## (V1toV1, V1toV2, V2toV1, V2toV2). ctmaPlot() indexes overlaid fits by
## position, so column j meant V2toV1 for one fit and V1toV2 for the other. Each
## fit on its own was consistent, which is why no single-fit test caught it.
##
## The tests compare the value of every drawn curve with expm(A * t)[row, col]
## for the effect named in the title or legend. No engine is needed.

.order_labels_rowwise <- c("V1toV1", "V2toV1", "V1toV2", "V2toV2")

## Asymmetric drift so that the two cross effects cannot be confused:
## A[1, 2] = V2toV1 = 0.30, A[2, 1] = V1toV2 = 0.05.
.order_A <- matrix(c(-.50, .30,
                      .05, -.40), 2, 2, byrow = TRUE)

## Native pooled fit (ctmaFit with backend = "ctsemjulia"). The engine reports
## the DRIFT matrix itself; the ctsem parameter table lists it row by row.
.order_native <- function(A = .order_A) {
  model <- list(n.latent = 2L, pars = data.frame(
    matrix = rep("DRIFT", 4L), row = c(1, 1, 2, 2), col = c(1, 2, 1, 2),
    param = .order_labels_rowwise, indvarying = FALSE, TI1_effect = FALSE))
  native <- structure(
    list(model_spec = list(model = model),
      ctsemjulia_diagnostics = list(population_matrices = list(DRIFT = A))),
    class = "ctJuliaFit")
  structure(list(studyFitList = native, ctModel = model,
    argumentList = list(scaleTime = 1, activeDirectory = tempdir()),
    studyList = list(
      list(originalStudyNo = 1, delta_t = 1, sampleSize = 100),
      list(originalStudyNo = 2, delta_t = 2, sampleSize = 120))),
    class = c("CoTiMAPooledJuliaFit", "CoTiMAFit"))
}

## Init fit (ctmaInit) with two studies that both carry A, stored the way
## ctmaInit() stores it: one row-wise DRIFT vector per study.
.order_init <- function(A = .order_A) {
  v <- as.numeric(t(A))
  structure(list(n.latent = 2L, n.studies = 2L,
    modelResults = list(DRIFT = list(v, v), DRIFToriginal_time_scale = list(v, v)),
    parameterNames = list(DRIFT = .order_labels_rowwise),
    studyList = list(
      list(originalStudyNo = 1, delta_t = 1, sampleSize = 100),
      list(originalStudyNo = 2, delta_t = 2, sampleSize = 120)),
    statisticsList = list(allDeltas = c(1, 2), allSampleSizes = c(100, 120)),
    argumentList = list(scaleTime = 1, activeDirectory = tempdir())),
    class = "CoTiMAFit")
}

## Discrete-time effect "VitoVj" of drift A at interval t.
.order_expected <- function(A, label, t) {
  ij <- as.integer(regmatches(label, gregexpr("[0-9]+", label))[[1]])
  vapply(t, function(s) OpenMx::expm(A * s)[ij[2], ij[1]], numeric(1))
}

## CoTiMA style: one figure per effect, title "... Effects of <label>". Records
## every visible trajectory (plot type "l") and files it under the next title.
.order_record_cotima <- function(object, ...) {
  curves <- list(); pending <- list()
  orig_plot <- graphics::plot; orig_title <- graphics::title
  local_mocked_bindings(.ctmaPlotSave = function(path) invisible(path),
    .package = "CoTiMA2")
  local_mocked_bindings(plot = function(x, y = NULL, ..., type = "p", col = NULL) {
    if (identical(type, "l") && !identical(col, "white") && is.matrix(x) &&
        ncol(x) == 2L) pending[[length(pending) + 1L]] <<- x
    orig_plot(x, y, ..., type = type, col = col)
  }, .package = "CoTiMA2")
  local_mocked_bindings(title = function(main = NULL, ...) {
    if (length(pending)) curves[[main]] <<- c(curves[[main]], pending)
    pending <<- list()
    orig_title(main = main, ...)
  }, .package = "graphics")
  file <- tempfile(fileext = ".pdf"); grDevices::pdf(file)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)
  suppressMessages(ctmaPlot(ctmaFitObject = object, activeDirectory = tempdir(), ...))
  curves
}

## ctsem style: one figure, one colour per effect, legend maps colour to label.
.order_record_ctsem <- function(object, ...) {
  lines <- list(); legends <- list()
  orig_matlines <- graphics::matlines; orig_legend <- graphics::legend
  local_mocked_bindings(.ctmaPlotSave = function(path) invisible(path),
    .package = "CoTiMA2")
  local_mocked_bindings(matlines = function(x, y, ..., col = NULL) {
    lines[[length(lines) + 1L]] <<- list(x = x, y = as.matrix(y), col = col)
    orig_matlines(x, y, ..., col = col)
  }, legend = function(x, y = NULL, legend = NULL, ..., col = NULL) {
    legends[[length(legends) + 1L]] <<- list(legend = legend, col = col)
    if (is.null(col)) orig_legend(x, y, legend = legend, ...)
    else orig_legend(x, y, legend = legend, ..., col = col)
  }, .package = "graphics")
  file <- tempfile(fileext = ".pdf"); grDevices::pdf(file)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)
  suppressMessages(ctmaPlot(ctmaFitObject = object, activeDirectory = tempdir(),
    style = "ctsem", ...))
  list(lines = lines, legend = legends[[1L]])
}

.order_check_cotima <- function(curves, A, n_fits) {
  labels <- c("V2toV1", "V1toV2", "V1toV1", "V2toV2")
  for (label in labels) {
    if (label %in% c("V2toV1", "V1toV2")) {
      key <- grep(paste0(label, "$"), names(curves), value = TRUE)
    } else {
      key <- grep(paste0("Auto-regressive Effects of V", substr(label, 2, 2),
        "$"), names(curves), value = TRUE)
    }
    expect_length(key, 1L)
    drawn <- curves[[key]]
    # one curve per study of the init fit plus one for the pooled fit
    expect_length(drawn, n_fits)
    for (xy in drawn) {
      ok <- is.finite(xy[, 1]) & is.finite(xy[, 2])
      expect_equal(xy[ok, 2], .order_expected(A, label, xy[ok, 1]),
        tolerance = 1e-8, label = paste("curve for", label))
    }
  }
}

test_that("the native adapter stores DRIFT row by row like every other fit", {
  x <- suppressMessages(.ctmaPlotCompatible(.order_native()))
  expect_identical(x$parameterNames$DRIFT, .order_labels_rowwise)
  expect_equal(x$modelResults$DRIFT, as.numeric(t(.order_A)))
  # V2toV1 is A[1, 2] = 0.30, V1toV2 is A[2, 1] = 0.05
  names(x$modelResults$DRIFT) <- x$parameterNames$DRIFT
  expect_equal(unname(x$modelResults$DRIFT["V2toV1"]), .30)
  expect_equal(unname(x$modelResults$DRIFT["V1toV2"]), .05)
})

test_that("CoTiMA style draws the same effect of init and native full fit", {
  curves <- .order_record_cotima(ctmaFitList(.order_init(), .order_native()))
  # 2 init studies + 1 pooled curve under every label, all equal to expm(A t)
  .order_check_cotima(curves, .order_A, n_fits = 3L)
})

test_that("CoTiMA style keeps the effects when the native fit comes first", {
  curves <- .order_record_cotima(ctmaFitList(.order_native(), .order_init()))
  .order_check_cotima(curves, .order_A, n_fits = 3L)
})

test_that("ctsem style draws the same effect of init and native full fit", {
  rec <- .order_record_ctsem(ctmaFitList(.order_init(), .order_native()))
  legend <- rec$legend
  expect_setequal(legend$legend,
    c("V1 -> V1", "V2 -> V1", "V1 -> V2", "V2 -> V2"))
  checked <- character()
  for (ln in rec$lines) {
    label <- legend$legend[match(ln$col[1], legend$col)]
    if (is.na(label)) next
    label <- sub(" -> ", "to", label, fixed = TRUE)
    for (k in seq_len(ncol(ln$y))) {
      expect_equal(ln$y[, k], .order_expected(.order_A, label, ln$x),
        tolerance = 1e-8, label = paste("ctsem curve for", label))
    }
    checked <- c(checked, label)
  }
  expect_setequal(unique(checked), .order_labels_rowwise)
})

test_that("a bundled Stan full fit and a native fit with its drift coincide", {
  e <- new.env()
  utils::data(list = "CoTiMAFullFit_3", package = "CoTiMA2", envir = e)
  stan <- e$CoTiMAFullFit_3
  v <- stan$modelResults$DRIFToriginal_time_scale
  if (is.null(v)) v <- stan$modelResults$DRIFT
  A <- matrix(as.numeric(unlist(v)), 2, 2, byrow = TRUE)
  expect_identical(stan$parameterNames$DRIFT, .order_labels_rowwise)
  curves <- .order_record_cotima(ctmaFitList(stan, .order_native(A)))
  for (label in c("V2toV1", "V1toV2")) {
    key <- grep(paste0(label, "$"), names(curves), value = TRUE)
    drawn <- curves[[key]]
    expect_length(drawn, 2L)
    t1 <- drawn[[1]][, 1]; t2 <- drawn[[2]][, 1]
    common <- intersect(round(t1, 8), round(t2, 8))
    expect_gt(length(common), 5L)
    y1 <- drawn[[1]][match(common, round(t1, 8)), 2]
    y2 <- drawn[[2]][match(common, round(t2, 8)), 2]
    expect_equal(y2, y1, tolerance = 1e-8,
      label = paste("native and Stan curve for", label))
    expect_equal(y1, .order_expected(A, label, common), tolerance = 1e-6,
      label = paste("Stan curve for", label))
  }
})

test_that("overlaid fits with a different DRIFT order are refused", {
  expect_error(.ctmaPlotCheckDriftOrder(list(.order_labels_rowwise,
    c("V1toV1", "V1toV2", "V2toV1", "V2toV2"))), "different order")
  expect_true(.ctmaPlotCheckDriftOrder(list(.order_labels_rowwise,
    .order_labels_rowwise)))
  # labels that cannot be matched are left alone
  expect_true(.ctmaPlotCheckDriftOrder(list(.order_labels_rowwise,
    paste0("DRIFT", 1:4))))
})

test_that("the ctsem label fallback names the row-wise cell correctly", {
  # position 2 of a row-wise vector is A[1, 2], the effect of V2 on V1
  ns <- asNamespace("CoTiMA2")
  body <- deparse(body(ns$.ctmaPlotCtsemDrift))
  expect_true(any(grepl('paste0("V", col, " -> V", row)', body, fixed = TRUE)))
})

## The moderator branch of ctmaPlot() receives real DRIFT matrices (from the
## native evaluator or the Stan raw parameters), not row-wise vectors. Its
## curves and titles must name the same effect as the unmoderated branch, and
## plotEffects must select by label there as well.
.order_moderated <- function(A = .order_A) {
  fit <- .order_native(A)
  fit$argumentList$mod.type <- "cont"
  fit$argumentList$mod.number <- 1
  fit$modelResults <- list(MODconditional = function(values)
    lapply(values, function(value) A + value * diag(c(-.01, -.02))))
  fit
}

test_that("moderated native curves carry the label of the effect they show", {
  curves <- .order_record_cotima(.order_moderated(), mod.values = c(-1, 1))
  for (label in c("V2toV1", "V1toV2")) {
    key <- grep(paste0("Effects of ", label, "$"), names(curves), value = TRUE)
    expect_length(key, 1L)
    drawn <- curves[[key]]
    expect_length(drawn, 2L)
    for (k in 1:2) {
      Ak <- .order_A + c(-1, 1)[k] * diag(c(-.01, -.02))
      xy <- drawn[[k]]; ok <- is.finite(xy[, 1]) & is.finite(xy[, 2])
      expect_equal(xy[ok, 2], .order_expected(Ak, label, xy[ok, 1]),
        tolerance = 1e-8, label = paste("moderated curve for", label))
    }
  }
})

test_that("plotEffects selects the named effect in the moderator branch", {
  curves <- .order_record_cotima(.order_moderated(), mod.values = c(-1, 1),
    plotEffects = "V2toV1")
  expect_identical(names(curves), "Moderated Cross-lagged Effects of V2toV1")
  xy <- curves[[1]][[1]]; ok <- is.finite(xy[, 1]) & is.finite(xy[, 2])
  A1 <- .order_A - diag(c(-.01, -.02))
  expect_equal(xy[ok, 2], .order_expected(A1, "V2toV1", xy[ok, 1]),
    tolerance = 1e-8)
})
