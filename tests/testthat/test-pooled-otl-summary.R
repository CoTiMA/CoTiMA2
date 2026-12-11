## The optimal time lag (Dormann & Griffin, 2015) and the largest effects are
## computed by ctmaFit() before the backend dispatch. Native ctsemjulia fits
## supply their own engine summary, and the pooled wrapper used to drop these
## CoTiMA-level fields, so summary() no longer reported the OTL.

test_that("the pooled native wrapper keeps the optimal time lag", {
  otl <- matrix(c(NA, 2.5, 3.5, NA), 2, 2)
  maxEffect <- matrix(c(NA, 0.4, 0.6, NA), 2, 2)
  native <- structure(
    list(summary = list(loglik = -10, minus2ll = 20, n.parameters = 4L),
         estimate = list(loglik = -10, raw = 1:4)),
    class = "ctJuliaFit"
  )
  setup <- list(
    ctModel = list(n.latent = 2L),
    argumentList = list(scaleTime = 1, activeDirectory = tempdir()),
    summary = list(opt.lag.orig.time = otl, opt.lag.scaled.time = otl,
                   max.effects = maxEffect, estimates = "stan only")
  )

  fit <- .ctmaWrapPooledJuliaFit(native, setup)

  expect_equal(fit$summary$opt.lag.orig.time, otl)
  expect_equal(fit$summary$opt.lag.scaled.time, otl)
  expect_equal(fit$summary$max.effects, maxEffect)
  # The native engine fields survive unchanged.
  expect_equal(fit$summary$loglik, -10)
  expect_equal(fit$summary$n.parameters, 4L)
  # Only the OTL fields are carried over, not the whole Stan summary.
  expect_null(fit$summary$estimates)
})

test_that("missing optimal time lag fields are not fabricated", {
  answer <- list(loglik = -1)
  expect_identical(.ctmaPooledOtlFields(list(), answer), answer)
  expect_identical(.ctmaPooledOtlFields(NULL, answer), answer)
  expect_identical(.ctmaPooledOtlFields(list(estimates = 1), answer), answer)
  expect_identical(.ctmaPooledOtlFields("no model fitted", answer), answer)
})

test_that("the pooled summary reads the stored optimal time lag", {
  otl <- matrix(c(NA, 1.5, 2.5, NA), 2, 2)
  answer <- .ctmaPooledOtlFields(
    list(opt.lag.orig.time = otl, max.effects = otl * 2),
    list(loglik = -3)
  )
  expect_equal(answer$opt.lag.orig.time, otl)
  expect_equal(answer$max.effects, otl * 2)
  expect_equal(answer$loglik, -3)
})
