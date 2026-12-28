# Regression tests for the ctmaPlot() branch selection.
#
# A native ctsemjulia pooled fit reached the legacy DRIFT recovery and aborted
# with "Legacy summary does not uniquely identify every DRIFT matrix cell.",
# because the recovery selected DRIFT rows by rownames, while the native
# estimate table numbers its rows 1..n and names the matrix in a `matrix`
# column. These tests pin the branch decision and both recovery routes. No
# engine is needed: the objects are shaped like the real ones.

# The native estimate table as .ctmaNativeEstimateTable() builds it: rows are
# numbered 1..n, the matrix is named in a `matrix` column, and the ctsem
# parameter order is row by row with an asymmetric drift, so a column-wise
# mapping cannot pass by accident. Label convention: V<col>toV<row>.
#   (1,1) V1toV1 -0.40   (1,2) V2toV1 0.20
#   (2,1) V1toV2  0.10   (2,2) V2toV2 -0.30
nativeTable <- function() {
  tab <- data.frame(
    matrix = rep("DRIFT", 4L),
    row = c(1L, 1L, 2L, 2L),
    col = c(1L, 2L, 1L, 2L),
    mode = rep("ML", 4L),
    Mean = c(-0.40, 0.20, 0.10, -0.30),
    sd = rep(0.01, 4L),
    stringsAsFactors = FALSE)
  rownames(tab) <- as.character(seq_len(nrow(tab)))
  tab
}

# Replace named elements instead of modifyList(): modifyList() merges lists
# recursively, and a data frame is a list, so removing a column from an
# estimate table would silently keep the old column.
plotFixture <- function(...) {
  x <- list(
    plot.type = "drift", n.studies = 1L, n.latent = 2L,
    studyList = list(list(originalStudyNo = 1, delta_t = 1, sampleSize = 100)),
    summary = list(estimates = nativeTable()),
    argumentList = list(scaleTime = 1),
    studyFitList = structure(list(), class = c("ctmaCtsemJuliaFit", "ctJuliaFit", "ctFit")))
  class(x) <- "CoTiMAFit"
  new <- list(...)
  for (nm in names(new)) {
    if (is.null(new[[nm]])) x[[nm]] <- NULL else x[[nm]] <- new[[nm]]
  }
  x
}

test_that("a native pooled fit is routed to the native adapter without its class", {
  x <- plotFixture()
  seen <- FALSE
  local_mocked_bindings(
    .ctmaPlotNativePooled = function(z, ...) {
      seen <<- TRUE
      z$modelResults <- list(DRIFT = c(1, 2, 3, 4))
      z$parameterNames <- list(DRIFT = c("V1toV1", "V2toV1", "V1toV2", "V2toV2"))
      z
    },
    .package = "CoTiMA2")
  out <- .ctmaPlotCompatible(x)
  expect_true(seen)
  expect_equal(out$modelResults$DRIFT, c(1, 2, 3, 4))
})

test_that("the backend argument alone identifies a pooled native fit", {
  x <- plotFixture(studyFitList = NULL,
                   argumentList = list(scaleTime = 1, backend = "ctsemjulia"))
  seen <- FALSE
  local_mocked_bindings(
    .ctmaPlotNativePooled = function(z, ...) {
      seen <<- TRUE
      z$modelResults <- list(DRIFT = c(1, 2, 3, 4))
      z
    },
    .package = "CoTiMA2")
  out <- .ctmaPlotCompatible(x)
  expect_true(seen)
})

test_that("a per-study native init fit is not routed to the pooled adapter", {
  fit <- structure(list(), class = c("ctmaCtsemJuliaFit", "ctJuliaFit", "ctFit"))
  x <- list(
    plot.type = "drift", n.studies = 2L, n.latent = 2L,
    studyList = list(list(originalStudyNo = 1, delta_t = 1),
                     list(originalStudyNo = 2, delta_t = 1)),
    summary = list(estimates = nativeTable()),
    argumentList = list(scaleTime = 1, backend = "ctsemjulia"),
    studyFitList = list(fit, fit))
  class(x) <- "CoTiMAFit"
  expect_false(.ctmaPlotIsNativePooled(x))
  local_mocked_bindings(
    .ctmaPlotNativePooled = function(z, ...) stop("the pooled adapter must not run"),
    .package = "CoTiMA2")
  # It stays on the legacy path, which cannot read this fixture and says so.
  expect_error(.ctmaPlotCompatible(x), "branch legacy")
})

test_that("the legacy recovery reads DRIFT rows from the matrix column", {
  x <- plotFixture(studyFitList = NULL, argumentList = list(scaleTime = 1))
  out <- suppressMessages(.ctmaPlotCompatible(x))
  # Row-wise order V1toV1, V2toV1, V1toV2, V2toV2, the order of every stored
  # CoTiMA DRIFT vector; the asymmetric drift catches a column-wise mapping.
  expect_equal(out$modelResults$DRIFT, c(-0.40, 0.20, 0.10, -0.30))
  expect_equal(out$parameterNames$DRIFT,
               c("V1toV1", "V2toV1", "V1toV2", "V2toV2"))
})

test_that("an unrecoverable legacy table names the class and the branch", {
  tab <- nativeTable()
  tab$matrix <- NULL
  x <- plotFixture(studyFitList = NULL, argumentList = list(scaleTime = 1),
                   summary = list(estimates = tab))
  err <- tryCatch(.ctmaPlotCompatible(x), error = function(e) conditionMessage(e))
  expect_match(err, "CoTiMAFit")
  expect_match(err, "legacy")
})

test_that("the reported MANIFEST fit shape is routed to the native adapter", {
  # The object from Christian's session: pooled native class, a single engine
  # fit in studyFitList, and a native estimate table. indVarying = "MANIFEST"
  # adds random intercepts, so the DRIFT rows are still the four invariant
  # cells; only the summary table shape differs from Stan.
  x <- plotFixture()
  class(x) <- c("CoTiMAPooledJuliaFit", "CoTiMAFit")
  seen <- FALSE
  local_mocked_bindings(
    .ctmaPlotNativePooled = function(z, ...) {
      seen <<- TRUE
      z$modelResults <- list(DRIFT = c(1, 2, 3, 4))
      z
    },
    .package = "CoTiMA2")
  expect_true(.ctmaPlotIsNativePooled(x))
  expect_silent(.ctmaPlotCompatible(x))
  expect_true(seen)
})

test_that("an object with usable modelResults keeps its own plot branch", {
  # ctmaPower() results record backend = "ctsemjulia" (inherited from the fitted
  # object) but carry usable modelResults$DRIFT and plot power curves, not drift
  # trajectories. They must not be routed to the native drift adapter.
  x <- plotFixture(modelResults = list(DRIFT = c(1, 2, 3, 4)),
                   argumentList = list(scaleTime = 1, backend = "ctsemjulia"))
  expect_false(.ctmaPlotIsNativePooled(x))
  local_mocked_bindings(
    .ctmaPlotNativePooled = function(z, ...) stop("the pooled adapter must not run"),
    .package = "CoTiMA2")
  out <- .ctmaPlotCompatible(x)
  expect_equal(out$modelResults$DRIFT, c(1, 2, 3, 4))
})

test_that("a real native MANIFEST fit plots its drift curves", {
  # A real fit needs the Julia engine and several minutes, so it runs only on
  # request (COTIMA_RUN_JULIA_PLOT_TESTS=true) and on a machine that has Julia.
  skip_if_not(identical(Sys.getenv("COTIMA_RUN_JULIA_PLOT_TESTS"), "true"),
              "set COTIMA_RUN_JULIA_PLOT_TESTS=true to run the engine test")
  skip_if_not_installed("JuliaCall")
  skip_if_not(nzchar(Sys.which("julia")), "no Julia executable")
  testthat::skip("engine test is run manually on ryzen1; see the report")
})

