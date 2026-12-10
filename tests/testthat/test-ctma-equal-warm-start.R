# Name-based start values for an equality refit. The mapping is exercised on
# synthetic layouts, so no model is fitted. The decisive property is that a
# merged ("A_eq_B") coordinate is resolved through its components and that an
# unresolvable coordinate is an error rather than a positional guess.

free_fit <- function(pars, raw) {
  structure(
    list(
      model_spec = list(
        parameter_table = transform(pars, parnumber = seq_len(nrow(pars))),
        laplace = NULL,
        ti_effects = data.frame()
      ),
      estimate = list(raw = raw)
    ),
    class = c("ctJuliaFit", "ctFit")
  )
}

two_cell_pars <- function(labels = c("V1toV2", "V2toV1")) {
  data.frame(
    matrix = "DRIFT", row = c(1L, 2L), col = c(2L, 1L), param = labels,
    value = NA_real_, stringsAsFactors = FALSE
  )
}

test_that("a merged coordinate starts at the mean of its components", {
  source <- free_fit(two_cell_pars(), c(-0.20, -0.40))
  target <- free_fit(two_cell_pars(c("V1toV2_eq_V2toV1", "V1toV2_eq_V2toV1")),
    c(NA_real_, NA_real_))
  warm <- CoTiMA2:::.ctmaEqualWarmStart(source, target)
  expect_identical(length(warm), 2L)
  expect_equal(unname(warm), c(-0.30, -0.30))
  expect_identical(names(warm), c("base:V1toV2_eq_V2toV1",
    "base:V1toV2_eq_V2toV1"))
})

test_that("unmerged coordinates are transferred one to one", {
  source <- free_fit(two_cell_pars(), c(-0.20, -0.40))
  target <- free_fit(two_cell_pars(), c(NA_real_, NA_real_))
  warm <- CoTiMA2:::.ctmaEqualWarmStart(source, target)
  expect_equal(unname(warm), c(-0.20, -0.40))
  expect_identical(names(warm), c("base:V1toV2", "base:V2toV1"))
})

test_that("the merged label is resolved from either component", {
  source <- free_fit(two_cell_pars(), c(-0.20, -0.40))
  lookup <- CoTiMA2:::.ctmaEqualLookup(
    CoTiMA2:::.ctmaRawLayout(source), c(-0.20, -0.40))
  expect_equal(CoTiMA2:::.ctmaEqualMappedValue("base:V2toV1_eq_V1toV2", lookup),
    -0.30)
  expect_equal(CoTiMA2:::.ctmaEqualMappedValue("base:V1toV2", lookup), -0.20)
  expect_true(is.na(CoTiMA2:::.ctmaEqualMappedValue("base:unknown", lookup)))
})

test_that("predictor coordinates follow their merged base", {
  pars <- data.frame(
    matrix = "DRIFT", row = 1L, col = 2L, param = c("A", "B"),
    value = NA_real_, indvarying = FALSE, TI1_effect = TRUE,
    stringsAsFactors = FALSE
  )
  spec <- list(
    parameter_table = transform(pars, parnumber = 1:2),
    laplace = NULL,
    ti_effects = data.frame(parameter = c(1L, 2L), predictor = c(1L, 1L),
      coefficient = c(3L, 4L)),
    TIpredNames = "TI1"
  )
  source <- structure(list(model_spec = spec, estimate = list(raw = c(-1, -3, 5, 7))),
    class = c("ctJuliaFit", "ctFit"))
  spec_eq <- spec
  spec_eq$parameter_table$param <- c("A_eq_B", "A_eq_B")
  spec_eq$ti_effects$parameter <- c(1L, 2L)
  target <- structure(list(model_spec = spec_eq,
    estimate = list(raw = rep(NA_real_, 4))), class = c("ctJuliaFit", "ctFit"))
  warm <- CoTiMA2:::.ctmaEqualWarmStart(source, target)
  expect_equal(unname(warm), c(-2, -2, 6, 6))
  expect_identical(names(warm), c("base:A_eq_B", "base:A_eq_B",
    "ti:A_eq_B|TI1", "ti:A_eq_B|TI1"))
})

test_that("a coordinate without a counterpart is an error", {
  source <- free_fit(two_cell_pars(c("A", "B")), c(-0.2, -0.4))
  target <- free_fit(two_cell_pars(c("A_eq_C", "A_eq_C")), c(NA_real_, NA_real_))
  expect_error(
    CoTiMA2:::.ctmaEqualWarmStart(source, target),
    "no counterpart in the supplied fit", fixed = TRUE
  )
})

test_that("overlapping TI coefficients block the transfer", {
  pars <- data.frame(
    matrix = "DRIFT", row = 1L, col = 2L, param = "A", value = NA_real_,
    indvarying = FALSE, TI1_effect = TRUE, stringsAsFactors = FALSE
  )
  spec <- list(
    parameter_table = transform(pars, parnumber = 1L),
    laplace = NULL,
    ti_effects = data.frame(parameter = 1L, predictor = 1L, coefficient = 1L),
    TIpredNames = "TI1"
  )
  fit <- structure(list(model_spec = spec, estimate = list(raw = -1)),
    class = c("ctJuliaFit", "ctFit"))
  expect_error(
    CoTiMA2:::.ctmaEqualWarmStart(fit, fit),
    "TI coefficients overlap other parameters", fixed = TRUE
  )
})

test_that("startValuesFromFit is validated before any fit", {
  expect_error(
    CoTiMA2:::.ctmaEqualFlagArgument("yes", "startValuesFromFit"),
    "must be TRUE or FALSE", fixed = TRUE
  )
  expect_error(
    CoTiMA2:::.ctmaEqualFlagArgument(c(TRUE, FALSE), "startValuesFromFit"),
    "must be TRUE or FALSE", fixed = TRUE
  )
  expect_error(
    CoTiMA2:::.ctmaEqualFlagArgument(NA, "startValuesFromFit"),
    "must be TRUE or FALSE", fixed = TRUE
  )
  expect_true(CoTiMA2:::.ctmaEqualFlagArgument(TRUE, "startValuesFromFit"))
  expect_false(CoTiMA2:::.ctmaEqualFlagArgument(FALSE, "startValuesFromFit"))
})

test_that("ctmaEqual exposes startValuesFromFit with a FALSE default", {
  expect_false(eval(formals(ctmaEqual)$startValuesFromFit))
})
