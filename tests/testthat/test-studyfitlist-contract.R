## Contract for the studyFitList element of CoTiMA fit objects.
##
## The fitting functions do not agree on the shape of studyFitList (checked
## 2026-12-10):
##   ctmaInit()      R/ctmaInit.R, results list    list, one fit per primary study
##   ctmaFit()       R/ctmaFit.R, results list     the pooled fit itself
##   ctmaEqual()     R/ctmaEqual.R, results list   the pooled fit itself
##   ctmaAllInvFit() R/ctmaAllInvFit.R, results    list of length one
##   ctmaPower()     R/ctmaPowerHelpers.R          the complete ctmaAllInvFit object
##   ctmaBiG()       R/ctmaBiG.R                   NULL
##
## The readers resolve all of these shapes through R/ctmaStudyFitLayout.R. These
## tests pin the shapes and the reader behaviour, so that changing either fails
## loudly and forces the documentation to follow. They do not fit any model.

.julia_fit <- function() structure(
  list(standata = list(datalong = 1), stanfit = list(rawest = c(a = .1)),
    coefficients = list(raw = c(a = .1)),
    information = list(covariance = diag(1)),
    optimization = list(loglik = -12)),
  class = "ctJuliaFit")

test_that("ctmaFit and ctmaEqual store the pooled fit itself", {
  fit <- .julia_fit()
  object <- list(studyFitList = fit)
  expect_identical(.ctmaPooledJuliaNative(object), fit)
  expect_true(.ctmaIsNativeFit(object$studyFitList))
  expect_true(.ctmaHasJuliaFit(object))
  expect_identical(.ctmaJuliaExtractFit(object), fit)
})

test_that("ctmaInit stores one fit per primary study", {
  fits <- list(.julia_fit(), .julia_fit())
  object <- list(studyFitList = fits, studyList = list(list(), list()))
  # the list itself is not a ctsem fit, but it contains native fits
  expect_false(.ctmaIsNativeFit(object$studyFitList))
  expect_true(.ctmaStudyFitIsPerStudy(object))
  expect_true(.ctmaHasJuliaFit(object))
  expect_identical(.ctmaJuliaExtractFit(object, study = 2L), fits[[2]])
  # a list of per-study fits is not a pooled fit
  expect_error(.ctmaPooledJuliaNative(object), "supported native Julia fit")
})

test_that("ctmaAllInvFit stores a list of length one", {
  fit <- .julia_fit()
  object <- list(studyFitList = list(fit), n.studies = 1)
  expect_identical(.ctmaJuliaExtractFit(object), fit)
  expect_true(.ctmaHasJuliaFit(object))
  # a list of length one without a studyList is a pooled fit, not an
  # initialization fit, so the pooled readers unwrap it
  expect_false(.ctmaStudyFitIsPerStudy(object))
  expect_identical(.ctmaPooledJuliaNative(object), fit)
})

test_that("a single-study initialization fit is not mistaken for a pooled fit", {
  fit <- .julia_fit()
  object <- list(studyFitList = list(fit), n.studies = 1,
    studyList = list(list(originalStudyNo = 1)))
  expect_true(.ctmaStudyFitIsPerStudy(object))
  expect_identical(.ctmaJuliaExtractFit(object), fit)
  expect_error(.ctmaPooledJuliaNative(object), "supported native Julia fit")
})

test_that("ctmaPower nests the whole all-invariant result", {
  inner <- structure(list(studyFitList = list(.julia_fit())), class = "CoTiMAFit")
  object <- list(studyFitList = inner, studyList = list(list(), list(), list()))
  expect_false(.ctmaIsNativeFit(object$studyFitList))
  # the nesting is resolved, so the readers find the engine fit
  expect_true(.ctmaHasJuliaFit(object))
  expect_identical(.ctmaJuliaExtractFit(object), inner$studyFitList[[1]])
  expect_identical(.ctmaPooledJuliaNative(object), inner$studyFitList[[1]])
})

test_that("a bare list of fits is resolved but never treated as pooled", {
  fits <- list(.julia_fit(), .julia_fit())
  expect_identical(.ctmaJuliaExtractFit(fits, study = 2L), fits[[2]])
  expect_error(.ctmaPooledJuliaNative(fits), "supported native Julia fit")
})

test_that("ctmaBiG returns no studyFitList", {
  object <- list(studyFitList = NULL)
  expect_false(.ctmaIsNativeFit(object$studyFitList))
  expect_false(.ctmaHasJuliaFit(object))
  expect_error(.ctmaPooledJuliaNative(object), "supported native Julia fit")
  expect_error(.ctmaJuliaExtractFit(object), "Could not locate a ctsem fit")
})

test_that("the shipped example fits carry no usable engine fits", {
  # CoTiMAInitFit_* keep one placeholder per study, the pooled examples carry
  # NULL; see tools/validation/guide-reference-20261106/REPORT.md.
  init <- new.env()
  loaded <- tryCatch({
    utils::data("CoTiMAInitFit_6", package = "CoTiMA2", envir = init); TRUE
  }, error = function(e) FALSE, warning = function(w) FALSE)
  skip_if_not(loaded && exists("CoTiMAInitFit_6", envir = init),
    "example data unavailable")
  fits <- get("CoTiMAInitFit_6", envir = init)$studyFitList
  expect_length(fits, 6L)
  expect_true(all(vapply(fits, function(x) !is.null(x$reference_only), logical(1))))
  expect_false(.ctmaHasJuliaFit(list(studyFitList = fits)))
})
