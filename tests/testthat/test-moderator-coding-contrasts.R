## Regression test for the stored moderator coding of contrast and
## transformation fits.
##
## ctmaFit() stored `moderatorCoding` only in the plain branches: for a
## continuous moderator only when `transfMod` was NULL, and for a categorical
## moderator only when both `catsToCompare` and `transfMod` were NULL. With
## either argument the fit carried no coding at all, so
## .ctmaPlotNativeCategoryValues() and .ctmaPlotNativeTranslator() had nothing
## to read, ctmaPlot() fell back to the `mod.values = -2:2` default, and
## ctmaTables(moderatorProfiles = ...) stopped with "This fit has no stored
## moderator coding".
##
## The coding now records the fitted (engine) values in `categories` and, when
## the fitted values differ from the input values, a `categoryMap` with the
## input-to-fitted pairs. `center` stays the centring that ctmaFit() applied to
## the dummy columns.
##
## Fixture: the shipped six-study example. Moderator 1 has the study values
## 1, 1, 2, 2, 1, 1. No estimation engine is needed because the coding is built
## while the pooled model is prepared, so fit = FALSE suffices.

.contrast_fit <- function(...) {
  e <- new.env()
  utils::data("CoTiMAInitFit_6", package = "CoTiMA2", envir = e)
  suppressMessages(suppressWarnings(ctmaFit(
    ctmaInitFit = e$CoTiMAInitFit_6, fit = FALSE, backend = "ctsemjulia",
    activeDirectory = paste0(tempdir(), "/"), ...)))
}

test_that("a categorical contrast fit stores its moderator coding", {
  local_mocked_bindings(.ctmaRequireCtsemJuliaLaplace = function() list(available = TRUE))
  out <- .contrast_fit(mod.number = 1L, mod.type = "cat", catsToCompare = c(1, 2))

  coding <- out$moderatorCoding
  expect_type(coding, "list")
  expect_length(coding, 1L)
  entry <- coding[[1L]]
  expect_identical(entry$study_level, TRUE)
  expect_length(entry$predictors, 1L)

  # ctmaFit() makes the compared categories the largest ones: with the values
  # 1, 1, 2, 2, 1, 1 the offset is max(abs) + min(abs) = 3, so 1 -> -2 and
  # 2 -> -1, and the dummies are built for the sorted fitted values.
  expect_equal(sort(entry$categories), c(-2, -1))
  expect_equal(entry$categoryMap$from, c(1, 2))
  expect_equal(entry$categoryMap$to, c(-2, -1))
  expect_equal(entry$scale, 1)

  # The fitted predictor column is the centred dummy. A dummy in {0, 1}
  # centred by its mean takes exactly the values -center and 1 - center, which
  # pins the stored centring without hard-coding the fixture's row count.
  fitted <- sort(unique(out$data[, entry$predictors]))
  expect_length(fitted, 2L)
  expect_equal(fitted[1L], -entry$center)
  expect_equal(fitted[2L], 1 - entry$center)
  expect_true(entry$center > 0 && entry$center < 1)
})

test_that("the categorical translator accepts the original category values", {
  local_mocked_bindings(.ctmaRequireCtsemJuliaLaplace = function() list(available = TRUE))
  out <- .contrast_fit(mod.number = 1L, mod.type = "cat", catsToCompare = c(1, 2))
  entry <- out$moderatorCoding[[1L]]

  translate <- .ctmaPlotNativeTranslator(out$moderatorCoding, entry$predictors)
  expect_type(translate, "closure")
  # Category 1 is the reference (all dummies zero), category 2 sets its dummy.
  expect_equal(translate(1), -entry$center)
  expect_equal(translate(2), 1 - entry$center)
  # Fitted values are accepted as well, and unknown values are refused.
  expect_equal(translate(-2), -entry$center)
  expect_error(translate(3), "categories")
})

test_that("plotting reads the original category values of a contrast fit", {
  local_mocked_bindings(.ctmaRequireCtsemJuliaLaplace = function() list(available = TRUE))
  out <- .contrast_fit(mod.number = 1L, mod.type = "cat", catsToCompare = c(1, 2))
  expect_equal(.ctmaPlotNativeCategoryValues(out, 1L), c(1, 2))
})

test_that("a continuous transformation fit stores coding on the fitted scale", {
  local_mocked_bindings(.ctmaRequireCtsemJuliaLaplace = function() list(available = TRUE))
  out <- .contrast_fit(mod.number = 1L, mod.type = "cont",
    transfMod = "x - median(x)")

  entry <- out$moderatorCoding[[1L]]
  expect_identical(entry$study_level, TRUE)
  # scaleMod is switched off when transfMod is used, so the predictor enters
  # the model untransformed except for the user transformation.
  expect_equal(entry$center, 0)
  expect_equal(entry$scale, 1)
  expect_null(entry$categories)
  # Values 1, 1, 2, 2, 1, 1 with median 1 give 0, 0, 1, 1, 0, 0.
  expect_equal(entry$reference, c(0, 0, 1, 1, 0, 0))
  expect_equal(entry$categoryMap$from, c(1, 2))
  expect_equal(entry$categoryMap$to, c(0, 1))
})

test_that("a plain categorical fit keeps its unchanged coding", {
  local_mocked_bindings(.ctmaRequireCtsemJuliaLaplace = function() list(available = TRUE))
  out <- .contrast_fit(mod.number = 1L, mod.type = "cat")

  entry <- out$moderatorCoding[[1L]]
  expect_equal(entry$categories, c(1, 2))
  expect_null(entry$categoryMap)
  expect_true(entry$center > 0 && entry$center < 1)
  expect_equal(.ctmaPlotNativeCategoryValues(out, 1L), c(1, 2))
})
