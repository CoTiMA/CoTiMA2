## Funnel and power plots used to open a page with graphics::plot.new() and then
## let the following plot() open a second one, so every such plot wasted one
## blank page. The drift plots had the same defect and were fixed on 2026-12-10;
## these tests pin the same behaviour for the two remaining plot types.

## Minimal legacy CoTiMAFit fixture, self-contained because testthat sources each
## test file into its own environment (the helpers of test-ctma-plot.R are not
## visible here).
.blank_page_fixture <- function(type = "funnel", studies = 2L, nl = 2L) {
  labels <- paste0("effect", seq_len(nl^2))
  a <- diag(-seq(.2, .4, length.out = nl), nl)
  a[row(a) != col(a)] <- .01
  values <- matrix(rep(as.numeric(a), each = studies), studies, nl^2,
    dimnames = list(NULL, labels))
  avg <- colMeans(values)
  fixed <- rbind(MeanOfDriftValues = avg, FixedEffect_Drift = avg,
    FixedEffect_DriftLowerLimit = avg - .05,
    FixedEffect_DriftUpperLimit = avg + .05)
  structure(list(plot.type = type, n.latent = nl, n.studies = studies,
    activeDirectory = tempdir(),
    studyList = lapply(seq_len(studies), function(i) list(originalStudyNo = i,
      delta_t = i + 1)),
    parameterNames = list(DRIFT = labels),
    modelResults = list(
      DRIFT = if (studies == 1L) avg else values,
      DRIFTSE = matrix(.03, studies, nl^2, dimnames = list(NULL, labels))),
    statisticsList = list(allDeltas = c(1, 2, 3),
      allSampleSizes = rep(100, studies)),
    summary = list(estimates = list(
      `Fixed Effects of Drift Coefficients` = fixed))), class = "CoTiMAFit")
}

## Power plots read the required sample sizes from the summary; the three
## non-numeric summary rows must be ignored by the time filtering.
.blank_page_power_fixture <- function(power = c(.5, .8), times = 1:10,
                                      nl = 2L) {
  x <- .blank_page_fixture("power", studies = 1L, nl = nl)
  n.effects <- nl^2 - nl # off-diagonal effects only
  samples <- matrix(seq_len((length(times) + 3L) * n.effects * length(power)) + 100,
    ncol = n.effects * length(power),
    dimnames = list(c(as.character(times), "summaryA", "summaryB", "summaryC"),
      NULL))
  x$summary$estimates <- list(`Requested Statistical Power` = power,
    `Required Sample Sizes` = samples)
  x
}

.blank_page_bytes <- function(path) readBin(path, "raw", file.info(path)$size)

.blank_page_reference <- function() {
  path <- tempfile(fileext = ".png")
  on.exit(unlink(path), add = TRUE)
  grDevices::png(path, width = 640, height = 640)
  graphics::plot.new()
  grDevices::dev.off()
  .blank_page_bytes(path)
}

## Draws the plot on a numbered multi-page PNG device and returns the page files.
## .ctmaPlotSave() is mocked away on purpose: it copies the page with dev.copy()
## and closes it with dev.off(), and on cairo devices dev.off() then closes this
## recording device, so only the first page would reach the file pattern. The
## blank pages this test looks for are opened by plot.new()/plot(), not by the
## saving, so skipping the save keeps the measurement device independent.
.blank_page_pages <- function(object, ...) {
  testthat::local_mocked_bindings(
    .ctmaPlotSave = function(path) invisible(path), .package = "CoTiMA2")
  dir <- tempfile("blank-pages")
  dir.create(dir)
  grDevices::png(file.path(dir, "page%02d.png"), width = 640, height = 640)
  status <- try(suppressMessages(ctmaPlot(ctmaFitObject = object,
    activeDirectory = tempdir(), ...)), silent = TRUE)
  grDevices::dev.off()
  pages <- sort(list.files(dir, pattern = "[.]png$", full.names = TRUE))
  list(status = status, pages = pages, dir = dir)
}

test_that("funnel plots do not emit blank pages", {
  skip_if_not(capabilities("png"), "PNG device is not available")
  skip_if_not_installed("OpenMx")
  drawn <- .blank_page_pages(.blank_page_fixture("funnel", studies = 2L, nl = 2L))
  on.exit(unlink(drawn$dir, recursive = TRUE), add = TRUE)
  expect_false(inherits(drawn$status, "try-error"),
    info = as.character(drawn$status))
  # one page per effect of the 2x2 drift matrix
  expect_length(drawn$pages, 4L)
  blank <- .blank_page_reference()
  is_blank <- vapply(drawn$pages, function(path)
    identical(.blank_page_bytes(path), blank), logical(1))
  expect_false(any(is_blank), info = paste("blank pages:",
    paste(which(is_blank), collapse = ", ")))
})

test_that("power plots do not emit blank pages", {
  skip_if_not(capabilities("png"), "PNG device is not available")
  skip_if_not_installed("OpenMx")
  # plot.type "power" is expanded to c("power", "drift"), so the drift block is
  # switched off explicitly to count only the pages of the power block.
  drawn <- .blank_page_pages(.blank_page_power_fixture(),
    plot.type = "power", plotAutoEffects = FALSE, plotCrossEffects = FALSE,
    timeRange = c(1, 10, 1))
  on.exit(unlink(drawn$dir, recursive = TRUE), add = TRUE)
  expect_false(inherits(drawn$status, "try-error"),
    info = as.character(drawn$status))
  # one page per off-diagonal (cross-lagged) effect of the 2x2 drift matrix
  expect_length(drawn$pages, 2L)
  blank <- .blank_page_reference()
  is_blank <- vapply(drawn$pages, function(path)
    identical(.blank_page_bytes(path), blank), logical(1))
  expect_false(any(is_blank), info = paste("blank pages:",
    paste(which(is_blank), collapse = ", ")))
})
