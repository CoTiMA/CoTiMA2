## The optimal time lag (Dormann & Griffin, 2015) and the largest effects are
## computed by ctmaFit() before the backend dispatch. Native ctsemjulia fits
## supply their own engine summary, and the pooled wrapper used to drop these
## CoTiMA-level fields, so summary() no longer reported the OTL.

test_that("the optimal time lag peaks where the cross-effect peaks", {
  # DRIFT = [[-1, 1], [0, -1]] gives expm(t * DRIFT)[1, 2] = t * exp(-t),
  # which peaks at t = 1 with value exp(-1).
  drift <- matrix(c(-1, 1, 0, -1), 2, 2, byrow = TRUE)
  point <- .ctmaOptimalTimeLag(drift, seq(0, 3, 0.1), 2L)

  expect_equal(point$optimalCrossLag[1, 2], 1)
  expect_equal(point$maxCrossEffect[1, 2], round(exp(-1), 4))
  # The lower triangle effect is exactly zero, so it has no optimal lag.
  expect_true(is.na(point$optimalCrossLag[2, 1]))
  expect_true(all(is.na(diag(point$optimalCrossLag))))
  expect_true(all(is.na(diag(point$maxCrossEffect))))
})

test_that("an early optimum is refined below the coarse grid", {
  # t * exp(-10 t) peaks at t = 0.1, i.e. at the second grid point, so the
  # refinement branch of the ctmaFit() algorithm has to run.
  drift <- matrix(c(-10, 1, 0, -10), 2, 2, byrow = TRUE)
  point <- .ctmaOptimalTimeLag(drift, seq(0, 3, 0.1), 2L)

  expect_lte(point$optimalCrossLag[1, 2], 0.2)
  expect_lt(abs(point$optimalCrossLag[1, 2] - 0.1), 0.011)
})

test_that("native fits report the optimal time lag from their population matrices", {
  drift <- matrix(c(-1, 1, 0, -1), 2, 2, byrow = TRUE)
  fit <- list(ctsemjulia_diagnostics =
                list(population_matrices = list(DRIFT = drift)))
  setup <- list(statisticsList = list(allDeltas = list(1, 2)),
                argumentList = list(scaleTime = 1, digits = 4))

  otl <- .ctmaNativeOptimalTimeLag(fit, setup)

  expect_named(otl, c("opt.lag.orig.time", "opt.lag.scaled.time", "max.effects"))
  expect_equal(otl$opt.lag.orig.time[1, 2], 1)
  expect_equal(otl$opt.lag.scaled.time[1, 2], 1)
  expect_equal(otl$max.effects[1, 2], round(exp(-1), 4))
})

test_that("missing native inputs yield no fabricated optimal time lag", {
  drift <- matrix(c(-1, 1, 0, -1), 2, 2, byrow = TRUE)
  ok_fit <- list(ctsemjulia_diagnostics =
                   list(population_matrices = list(DRIFT = drift)))
  ok_setup <- list(statisticsList = list(allDeltas = list(1)),
                   argumentList = list(scaleTime = 1))

  expect_null(.ctmaNativeOptimalTimeLag(list(), list()))
  expect_null(.ctmaNativeOptimalTimeLag(list(), ok_setup))
  expect_null(.ctmaNativeOptimalTimeLag(ok_fit, list()))
  # No usable time interval means no time grid.
  expect_null(.ctmaNativeOptimalTimeLag(ok_fit, list(statisticsList = list())))
})

test_that("the pooled native wrapper adds the optimal time lag", {
  drift <- matrix(c(-1, 1, 0, -1), 2, 2, byrow = TRUE)
  native <- structure(
    list(summary = list(loglik = -10, minus2ll = 20, n.parameters = 4L),
         ctsemjulia_diagnostics = list(population_matrices = list(DRIFT = drift))),
    class = "ctJuliaFit"
  )
  setup <- list(
    ctModel = list(n.latent = 2L),
    argumentList = list(scaleTime = 1, activeDirectory = tempdir(), digits = 4),
    statisticsList = list(allDeltas = list(1, 2))
  )

  fit <- .ctmaWrapPooledJuliaFit(native, setup)

  expect_equal(fit$summary$opt.lag.orig.time[1, 2], 1)
  expect_equal(fit$summary$max.effects[1, 2], round(exp(-1), 4))
  # The native engine fields survive unchanged.
  expect_equal(fit$summary$loglik, -10)
  expect_equal(fit$summary$n.parameters, 4L)
})

test_that("the pooled wrapper stays silent when the drift matrix is unavailable", {
  native <- structure(
    list(summary = list(loglik = -1, minus2ll = 2, n.parameters = 1L)),
    class = "ctJuliaFit"
  )
  setup <- list(ctModel = list(n.latent = 2L),
                argumentList = list(scaleTime = 1, activeDirectory = tempdir()),
                statisticsList = list(allDeltas = list(1)))

  fit <- .ctmaWrapPooledJuliaFit(native, setup)

  expect_null(fit$summary$opt.lag.orig.time)
  expect_equal(fit$summary$loglik, -1)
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
