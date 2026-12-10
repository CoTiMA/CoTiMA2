# The shared raw-layout helper is the single place where the native ctsemjulia
# and the ctsem stan parameter layouts are interpreted. These tests describe the
# coordinates on synthetic specifications, so no model is fitted.

native_spec <- function(extra = list()) {
  pars <- data.frame(
    matrix = "DRIFT", row = 1L, col = 1L, param = "a", value = NA_real_,
    indvarying = FALSE, TI1_effect = TRUE, TI2_effect = TRUE,
    stringsAsFactors = FALSE
  )
  spec <- list(
    parameter_table = transform(pars, parnumber = 1L),
    laplace = NULL,
    ti_effects = data.frame(
      parameter = c(1L, 1L), predictor = 1:2, coefficient = 2:3
    ),
    TIpredNames = c("TI1", "TI2")
  )
  # Direct replacement: modifyList() would recurse into the data frames and
  # replace them column by column.
  for (name in names(extra)) spec[[name]] <- extra[[name]]
  spec
}

stan_fit <- function() {
  pars <- data.frame(
    matrix = c("DRIFT", "DIFFUSION"), row = 1L, col = 1L,
    param = c("a", "q"), value = NA_real_, stringsAsFactors = FALSE
  )
  data <- list(
    nparams = 2L, nindvarying = 0L, nindvaryingoffdiagonals = 0L,
    matsetup = cbind(1L, 1L, 1:2),
    TIPREDEFFECTsetup = matrix(c(1, 3, 2, 4), 2),
    indvaryingindex = integer()
  )
  structure(
    list(
      ctstanmodel = list(pars = pars),
      ctstanmodelbase = list(TIpredNames = c("TI1", "TI2")),
      standata = data, stanfit = list(rawest = 1:6)
    ),
    class = "ctStanFit"
  )
}

test_that("the native layout describes base and predictor coordinates", {
  layout <- CoTiMA2:::.ctmaRawLayoutNative(native_spec())
  expect_identical(layout$backend, "ctsemjulia")
  expect_identical(layout$base$index, 1L)
  expect_identical(layout$base$param, "a")
  expect_identical(layout$ti$index, 2:3)
  expect_identical(layout$ti$base, c("a", "a"))
  expect_identical(layout$ti$predictor, c("TI1", "TI2"))
  expect_identical(layout$ti$base_position, c(1L, 1L))
  expect_identical(layout$n, 3L)
  expect_identical(nrow(layout$sd), 0L)
  expect_identical(nrow(layout$cor), 0L)
})

test_that("the native layout deduplicates repeated evaluation cells", {
  pars <- data.frame(
    matrix = c("DRIFT", "DRIFT", "JAx"), row = c(1L, 1L, 1L),
    col = c(1L, 1L, 1L), param = c("a", "a", NA), parnumber = c(1L, 1L, NA),
    transform = c("param[1]", "param[1]", NA), stringsAsFactors = FALSE
  )
  spec <- native_spec(list(parameter_table = pars, ti_effects = data.frame()))
  layout <- CoTiMA2:::.ctmaRawLayoutNative(spec)
  expect_identical(nrow(layout$base), 1L)
  expect_identical(layout$base$param, "a")
  expect_identical(layout$n, 1L)
})

test_that("the native layout names population SDs and correlations", {
  spec <- native_spec(list(
    laplace = list(levels = list(list(
      re_index = c(1L, 1L), sd_index = c(4L, 5L), cor_index = 6L,
      load_index = integer(), rank = 2L
    ))),
    ti_effects = data.frame()
  ))
  layout <- CoTiMA2:::.ctmaRawLayoutNative(spec)
  expect_identical(layout$sd$index, c(4L, 5L))
  expect_identical(layout$sd$param, c("a", "a"))
  expect_identical(layout$cor$index, 6L)
  expect_identical(layout$cor$a, "a")
  expect_identical(layout$cor$b, "a")
  expect_identical(layout$n, 6L)
})


test_that("the native layout rejects reduced-rank covariance", {
  spec <- native_spec(list(laplace = list(levels = list(list(
    re_index = c(1L, 1L), sd_index = c(4L, 5L), cor_index = 6L,
    load_index = integer(), rank = 1L
  )))))
  expect_error(
    CoTiMA2:::.ctmaRawLayoutNative(spec),
    "Reduced-rank population covariance", fixed = TRUE
  )
})

test_that("the native layout rejects several hierarchical blocks", {
  level <- list(
    re_index = c(1L, 1L), sd_index = c(4L, 5L), cor_index = 6L,
    load_index = integer(), rank = 2L
  )
  spec <- native_spec(list(laplace = list(levels = list(level, level))))
  expect_error(
    CoTiMA2:::.ctmaRawLayoutNative(spec),
    "More than one hierarchical study-effect block", fixed = TRUE
  )
})

test_that("the native layout requires a usable parameter table", {
  expect_error(
    CoTiMA2:::.ctmaRawLayoutNative(list(parameter_table = NULL)),
    "Native Julia parameter layout is unavailable.", fixed = TRUE
  )
  expect_error(
    CoTiMA2:::.ctmaRawLayoutNative(list(parameter_table = data.frame(x = 1L))),
    "Native Julia parameter layout is unavailable.", fixed = TRUE
  )
  # A table without free coordinates is empty rather than an error; the callers
  # decide whether an empty layout is acceptable.
  spec <- native_spec(list(
    parameter_table = data.frame(param = "a", parnumber = NA_integer_),
    ti_effects = data.frame()
  ))
  layout <- CoTiMA2:::.ctmaRawLayoutNative(spec)
  expect_identical(nrow(layout$base), 0L)
  expect_identical(layout$n, 0L)
})

test_that("the native layout reports missing TI-effect columns", {
  spec <- native_spec(list(
    ti_effects = data.frame(coefficient = 2L, parameter = 1L)
  ))
  expect_error(
    CoTiMA2:::.ctmaRawLayoutNative(spec),
    "lacks TI-effect table columns", fixed = TRUE
  )
})

test_that("the stan layout describes base and predictor coordinates", {
  layout <- CoTiMA2:::.ctmaRawLayoutStan(stan_fit())
  expect_identical(layout$backend, "stan")
  expect_identical(layout$base$index, 1:2)
  expect_identical(layout$base$param, c("a", "q"))
  # which(arr.ind = TRUE) reports column-major, so compare the index-sorted view
  # that the callers actually consume.
  ti <- layout$ti[order(layout$ti$index), , drop = FALSE]
  expect_identical(ti$index, c(3, 4, 5, 6))
  expect_identical(ti$base, c("a", "a", "q", "q"))
  expect_identical(ti$predictor, c("TI1", "TI2", "TI1", "TI2"))
  expect_identical(ti$base_position, c(1L, 1L, 2L, 2L))
  expect_identical(layout$n, 6L)
})

test_that("the stan layout names population SDs and correlations", {
  fit <- stan_fit()
  fit$standata$nindvarying <- 2L
  fit$standata$nindvaryingoffdiagonals <- 1L
  fit$standata$indvaryingindex <- c(1L, 2L)
  fit$standata$TIPREDEFFECTsetup <- matrix(numeric(), 0L, 0L)
  fit$stanfit$rawest <- 1:5
  layout <- CoTiMA2:::.ctmaRawLayoutStan(fit)
  expect_identical(layout$sd$index, 3:4)
  expect_identical(layout$sd$param, c("a", "q"))
  expect_identical(layout$cor$index, 5L)
  expect_identical(layout$cor$a, "q")
  expect_identical(layout$cor$b, "a")
  expect_identical(layout$n, 5L)
})

test_that("the stan layout rejects nonstandard covariance layouts", {
  fit <- stan_fit()
  fit$standata$nindvarying <- 2L
  fit$standata$nindvaryingoffdiagonals <- 0L
  fit$standata$indvaryingindex <- c(1L, 2L)
  expect_error(
    CoTiMA2:::.ctmaRawLayoutStan(fit),
    "Nonstandard Stan population covariance layout", fixed = TRUE
  )
})

test_that("the stan layout requires matching pars and matsetup", {
  fit <- stan_fit()
  fit$ctstanmodel$pars <- fit$ctstanmodel$pars[1L, , drop = FALSE]
  expect_error(
    CoTiMA2:::.ctmaRawLayoutStan(fit),
    "Stan generated parameter layout is unavailable.", fixed = TRUE
  )
})

test_that("the dispatcher selects the layout of the pooled fit", {
  native <- structure(
    list(model_spec = native_spec(), estimate = list(raw = c(-0.3, 0.1, 0.2))),
    class = c("ctJuliaFit", "ctFit")
  )
  expect_identical(CoTiMA2:::.ctmaRawLayout(native)$backend, "ctsemjulia")
  expect_identical(
    CoTiMA2:::.ctmaRawLayout(list(studyFitList = native))$backend, "ctsemjulia"
  )
  expect_identical(CoTiMA2:::.ctmaRawLayout(stan_fit())$backend, "stan")
})

test_that("the dispatcher rejects fits without a raw layout", {
  expect_error(
    CoTiMA2:::.ctmaRawLayout(list(a = 1)),
    "Supply one pooled fit", fixed = TRUE
  )
})
