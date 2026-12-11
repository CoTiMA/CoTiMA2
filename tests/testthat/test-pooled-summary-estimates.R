## Stan fits expose the parameter table as $summary$estimates, so user code reads
## that field. Native ctsemjulia fits stored only loglik, minus2ll and
## n.parameters there, and the table was reachable only through summary(). The
## wrapper now adds the same table under the Stan name.

.estimate_engine <- function() {
  list(parmatrices = data.frame(
    matrix = c("DRIFT", "DRIFT", "DIFFUSION"),
    row = c(1, 2, 1), col = c(2, 1, 1),
    param = c("eta1_eta2", "eta2_eta1", "eta1_eta1"),
    mean = c(0.3, -0.2, 0.5), stringsAsFactors = FALSE))
}

test_that("the native estimate table keeps the engine parameter rows", {
  fit <- list(estimate = list(loglik = -100, raw = 1:4))
  setup <- list(argumentList = list(digits = 4))

  table <- .ctmaNativeEstimateTable(fit, setup, engine = .estimate_engine())

  expect_true(is.data.frame(table))
  expect_equal(nrow(table), 3L)
  expect_true(all(c("matrix", "row", "col", "mean") %in% names(table)))
  expect_equal(table$matrix, c("DRIFT", "DRIFT", "DIFFUSION"))
  expect_equal(table$row, c(1, 2, 1))
  expect_equal(table$mean, c(0.3, -0.2, 0.5))
})

test_that("an engine summary without a parameter table yields no estimates", {
  fit <- list(estimate = list(loglik = -100))
  expect_null(.ctmaNativeEstimateTable(fit, list(), engine = list(loglik = -100)))
  expect_null(.ctmaNativeEstimateTable(fit, list(), engine = "not a list"))
})

test_that("the pooled wrapper stores the table under the Stan field name", {
  fit <- list(estimate = list(loglik = -100, raw = 1:4))
  setup <- list(argumentList = list(digits = 4, scaleTime = 1))
  local_mocked_bindings(.ctmaNativeEstimateTable = function(...)
    .estimate_engine()$parmatrices, .package = "CoTiMA2")

  out <- .ctmaWrapPooledJuliaFit(fit, setup)

  expect_true(is.data.frame(out$summary$estimates))
  expect_equal(nrow(out$summary$estimates), 3L)
  # The likelihood fields the wrapper always stored must survive.
  expect_equal(out$summary$loglik, -100)
  expect_equal(out$summary$minus2ll, 200)
  expect_equal(out$summary$n.parameters, 4L)
  expect_s3_class(out, "CoTiMAPooledJuliaFit")
})

test_that("the wrapper omits the field when no table can be built", {
  fit <- list(estimate = list(loglik = -100, raw = 1:4))
  setup <- list(argumentList = list(digits = 4, scaleTime = 1))
  local_mocked_bindings(.ctmaNativeEstimateTable = function(...) NULL,
    .package = "CoTiMA2")

  out <- .ctmaWrapPooledJuliaFit(fit, setup)

  expect_null(out$summary$estimates)
  expect_equal(out$summary$loglik, -100)
})

test_that("an unsummarisable native fit still wraps without estimates", {
  # summary() on this object fails, so the helper has to degrade silently
  # instead of breaking the fit that ctmaFit() has already computed.
  fit <- structure(list(estimate = list(loglik = -100, raw = 1:4)),
    class = "ctJuliaFit")
  setup <- list(argumentList = list(digits = 4, scaleTime = 1))

  out <- suppressWarnings(.ctmaWrapPooledJuliaFit(fit, setup))

  expect_null(out$summary$estimates)
  expect_equal(out$summary$loglik, -100)
  expect_s3_class(out, "CoTiMAPooledJuliaFit")
})
