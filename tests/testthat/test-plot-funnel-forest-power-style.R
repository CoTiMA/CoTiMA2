## ctmaPlot() accepts col/lty/lwd/type/pch for every plot type, but the funnel,
## forest and power blocks used to ignore them: the style settings reached
## ctmaFitObject[[k]]$col etc. and only the drift plots consumed them. These
## tests compare rendered pages, because an ignored parameter produces a
## byte-identical image.

.style_fixture <- function(type = "funnel", studies = 2L, nl = 2L) {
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

.style_power_fixture <- function(power = c(.5, .8), times = 1:10, nl = 2L) {
  x <- .style_fixture("power", studies = 1L, nl = nl)
  n.effects <- nl^2 - nl
  samples <- matrix(seq_len((length(times) + 3L) * n.effects * length(power)) + 100,
    ncol = n.effects * length(power),
    dimnames = list(c(as.character(times), "summaryA", "summaryB", "summaryC"),
      NULL))
  x$summary$estimates <- list(`Requested Statistical Power` = power,
    `Required Sample Sizes` = samples)
  x
}

## Render to numbered pages with the save mocked away (the saving device must not
## influence the drawing; see test-plot-blank-pages.R).
.style_pages <- function(objects, ...) {
  testthat::local_mocked_bindings(
    .ctmaPlotSave = function(path) invisible(path), .package = "CoTiMA2")
  dir <- tempfile("style-pages")
  dir.create(dir)
  grDevices::png(file.path(dir, "page%02d.png"), width = 480, height = 480)
  status <- try(suppressMessages(ctmaPlot(ctmaFitObject = objects,
    activeDirectory = tempdir(), ...)), silent = TRUE)
  grDevices::dev.off()
  list(status = status,
       pages = sort(list.files(dir, pattern = "[.]png$", full.names = TRUE)),
       dir = dir)
}

.style_bytes <- function(path) readBin(path, "raw", file.info(path)$size)

.style_render <- function(objects, ...) {
  drawn <- .style_pages(objects, ...)
  on.exit(unlink(drawn$dir, recursive = TRUE), add = TRUE)
  if (inherits(drawn$status, "try-error"))
    stop(as.character(drawn$status), call. = FALSE)
  lapply(drawn$pages, .style_bytes)
}


test_that("funnel plots honour col and pch", {
  skip_if_not(capabilities("png"), "PNG device is not available")
  skip_if_not_installed("OpenMx")
  plain <- .style_render(.style_fixture("funnel"))
  red <- .style_render(.style_fixture("funnel"), col = "red")
  open <- .style_render(.style_fixture("funnel"), pch = 3)
  expect_length(plain, 4L)
  expect_false(identical(plain[[1]], red[[1]]), info = "col was ignored")
  expect_false(identical(plain[[1]], open[[1]]), info = "pch was ignored")
  # lty/lwd style the confidence polygon, which every page carries
  dashed <- .style_render(.style_fixture("funnel"), lty = 1, lwd = 3)
  expect_false(identical(plain[[1]], dashed[[1]]), info = "lty/lwd were ignored")
})

test_that("forest plots honour col and lwd", {
  skip_if_not(capabilities("png"), "PNG device is not available")
  skip_if_not_installed("OpenMx")
  plain <- .style_render(.style_fixture("forest"))
  red <- .style_render(.style_fixture("forest"), col = "red")
  thick <- .style_render(.style_fixture("forest"), lwd = 3)
  expect_length(plain, 4L)
  expect_false(identical(plain[[1]], red[[1]]), info = "col was ignored")
  expect_false(identical(plain[[1]], thick[[1]]), info = "lwd was ignored")
})

test_that("power plots fall back to the plot parameters", {
  skip_if_not(capabilities("png"), "PNG device is not available")
  skip_if_not_installed("OpenMx")
  args <- list(plot.type = "power", plotAutoEffects = FALSE,
    plotCrossEffects = FALSE, timeRange = c(1, 10, 1))
  plain <- do.call(.style_render, c(list(.style_power_fixture()), args))
  red <- do.call(.style_render,
    c(list(.style_power_fixture()), args, list(col = "red")))
  thick <- do.call(.style_render,
    c(list(.style_power_fixture()), args, list(lwd = 4)))
  expect_length(plain, 2L)
  expect_false(identical(plain[[1]], red[[1]]), info = "col was ignored")
  expect_false(identical(plain[[1]], thick[[1]]), info = "lwd was ignored")
})

test_that("power-specific settings still win over the plot parameters", {
  skip_if_not(capabilities("png"), "PNG device is not available")
  skip_if_not_installed("OpenMx")
  args <- list(plot.type = "power", plotAutoEffects = FALSE,
    plotCrossEffects = FALSE, timeRange = c(1, 10, 1))
  fitted <- .style_power_fixture()
  fitted$pow.col <- rep("red", 2)
  withPow <- do.call(.style_render, c(list(fitted), args))
  withBoth <- do.call(.style_render, c(list(fitted), args, list(col = "blue")))
  expect_identical(withPow, withBoth)
})

test_that("style parameters are recycled over fitted objects", {
  skip_if_not(capabilities("png"), "PNG device is not available")
  skip_if_not_installed("OpenMx")
  single <- .style_render(.style_fixture("funnel"), col = "red")
  both <- .style_render(list(.style_fixture("funnel"), .style_fixture("funnel")),
    col = c("red", "blue"))
  expect_length(both, 8L)
  expect_identical(both[1:4], single)
})

test_that("NULL style parameters leave the drawn pages unchanged", {
  skip_if_not(capabilities("png"), "PNG device is not available")
  skip_if_not_installed("OpenMx")
  plain <- .style_render(.style_fixture("funnel"))
  explicit <- .style_render(.style_fixture("funnel"), col = NULL, lty = NULL,
    lwd = NULL, type = NULL, pch = NULL)
  expect_identical(plain, explicit)
})
