# Regression tests for the hand-off check of distributed ML candidates
# (.ctmaNativeLikelihoodRejection). Inputs are c(log-likelihood, gradient...).
# No model fits and no Julia start.

reject <- function(...) CoTiMA2:::.ctmaNativeLikelihoodRejection(...)

test_that("a converged candidate that improves the start is accepted", {
  expect_null(reject(0L, c(-100, 5, -3), c(-90, 0.001, -0.002)))
})

test_that("non-converged candidates are rejected first", {
  expect_identical(reject(1L, c(-100, 5), c(-90, 0)), "optimizer did not converge")
  expect_identical(reject(52L, c(-100, 5), c(-200, 50)), "optimizer did not converge")
})

test_that("only worsening beyond 1e-7 is rejected; strict improvement is not required", {
  expect_null(reject(0L, c(-100, 5), c(-100, 0)))
  expect_null(reject(0L, c(-100, 5), c(-100 - 0.5e-7, 0)))
  expect_identical(reject(0L, c(-100, 5), c(-100 - 2e-7, 0)), "objective worsened")
  expect_identical(reject(0L, c(-100, 5), c(-101, 0)), "objective worsened")
})

test_that("gradient bound is max(0.01, 10% of the largest start gradient)", {
  large <- "gradient remains large relative to the start"
  # start gradient 5: bound 0.5
  expect_null(reject(0L, c(-100, 5, 1), c(-90, 0.5, -0.4)))
  expect_identical(reject(0L, c(-100, 5, 1), c(-90, 0.51, 0)), large)
  expect_identical(reject(0L, c(-100, -5, 1), c(-90, 0, -0.6)), large)
  # small start gradient 0.02: floor 0.01 applies
  expect_null(reject(0L, c(-100, 0.02), c(-90, 0.01)))
  expect_identical(reject(0L, c(-100, 0.02), c(-90, 0.011)), large)
  # zero start gradient: still the 0.01 floor
  expect_null(reject(0L, c(-100, 0, 0), c(-100, 0.005, -0.01)))
  expect_identical(reject(0L, c(-100, 0, 0), c(-100, 0, 0.02)), large)
})

test_that("objective is checked before the gradient", {
  expect_identical(reject(0L, c(-100, 5), c(-101, 100)), "objective worsened")
})
