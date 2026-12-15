# The -2LL difference (likelihood-ratio) test of ctmaEqual() and ctmaCompFit()
# has a chi-square reference distribution only under maximum likelihood.

mock_fit <- function(minus2ll, n.parameters, optimize = TRUE, priors = FALSE,
                     where = c("argumentList", "stan")) {
  where <- match.arg(where)
  args <- if (identical(where, "argumentList")) {
    list(optimize = optimize, priors = priors)
  } else {
    list(CoTiMAStanctArgs = list(optimize = optimize, priors = priors))
  }
  structure(list(model.type = "stanct", argumentList = args,
                 summary = list(model = "mock", minus2ll = minus2ll,
                                n.parameters = n.parameters)),
            class = "CoTiMAFit")
}

test_that("the estimation mode is read from every supported container", {
  expect_equal(.ctmaFitEstimationMode(mock_fit(1, 1)), "ml")
  expect_equal(.ctmaFitEstimationMode(mock_fit(1, 1, priors = TRUE)), "map")
  expect_equal(.ctmaFitEstimationMode(mock_fit(1, 1, optimize = FALSE,
                                               priors = TRUE)), "bayes")
  expect_equal(.ctmaFitEstimationMode(mock_fit(1, 1, where = "stan")), "ml")
  expect_equal(.ctmaFitEstimationMode(mock_fit(1, 1, priors = TRUE,
                                               where = "stan")), "map")
  expect_equal(.ctmaFitEstimationMode(mock_fit(1, 1, optimize = FALSE,
                                               where = "stan")), "bayes")
  expect_equal(.ctmaFitEstimationMode(
    list(argumentList = list(estimation = "bayes"))), "bayes")
  expect_equal(.ctmaFitEstimationMode(
    list(argumentList = list(estimation = "ml", priors = FALSE))), "ml")
  expect_equal(.ctmaFitEstimationMode(list(argumentList = list(
    optimize = TRUE, backendArgs = list(priors = TRUE)))), "map")
  expect_true(is.na(.ctmaFitEstimationMode(list())))
  expect_true(is.na(.ctmaFitEstimationMode(NULL)))
})

test_that("ctmaCompFit reports a p-value for maximum likelihood fits", {
  out <- expect_silent(ctmaCompFit(mock_fit(100, 10), mock_fit(103, 9)))[[1]]
  prob <- grep("^prob:", out, value = TRUE)
  expect_equal(as.numeric(sub("^prob:\\s+", "", prob)),
               1 - stats::pchisq(3, 1))
  expect_false(any(grepl("^Message3:", out)))
})

test_that("ctmaCompFit withholds the p-value when a fit is Bayesian", {
  expect_warning(
    out <- ctmaCompFit(mock_fit(100, 10, optimize = FALSE, priors = TRUE),
                       mock_fit(103, 9, optimize = FALSE, priors = TRUE))[[1]],
    "no chi-square reference distribution")
  prob <- grep("^prob:", out, value = TRUE)
  expect_match(prob, "not computed")
  expect_true(is.na(suppressWarnings(as.numeric(sub("^prob:\\s+", "", prob)))))
  expect_true(any(grepl("^Message3:.*Bayesian", out)))
  # A single Bayesian model is enough to invalidate the test.
  expect_warning(ctmaCompFit(mock_fit(100, 10),
                             mock_fit(103, 9, optimize = FALSE, where = "stan")),
                 "Bayesian sampling")
})

test_that("ctmaCompFit flags the p-value of MAP fits as approximate", {
  expect_warning(
    out <- ctmaCompFit(mock_fit(100, 10, priors = TRUE),
                       mock_fit(103, 9, priors = TRUE))[[1]],
    "only approximate")
  prob <- grep("^prob:", out, value = TRUE)
  expect_equal(as.numeric(sub("^prob:\\s+", "", prob)),
               1 - stats::pchisq(3, 1))
  expect_true(any(grepl("^Message3:.*MAP", out)))
})

# A Bayesian invariance model with posterior draws of pop_DRIFT. Cells with a
# TI (study) effect vary across studies; the others are invariant.
bayes_fit <- function(draws, labels = c("V1toV1", "V2toV1", "V1toV2", "V2toV2"),
                      ti_effect = c(TRUE, FALSE, FALSE, TRUE)) {
  pars <- data.frame(matrix = "DRIFT", row = c(1L, 1L, 2L, 2L),
    col = c(1L, 2L, 1L, 2L), param = labels, TI1_effect = ti_effect,
    stringsAsFactors = FALSE)
  structure(list(
    model.type = "stanct",
    argumentList = list(optimize = FALSE, priors = TRUE),
    studyFitList = list(
      ctstanmodelbase = list(pars = pars, TIpredNames = "TI1", n.latent = 2L),
      stanfit = list(transformedpars = list(pop_DRIFT = draws)))),
    class = "CoTiMAFit")
}

drift_draws <- function(n, means, sd = 0.01) {
  draws <- array(0, c(n, 2L, 2L))
  for (i in 1:2) for (j in 1:2) draws[, i, j] <- stats::rnorm(n, means[i, j], sd)
  draws
}

test_that("ctmaEqual reports posterior differences instead of a test for Bayesian fits", {
  set.seed(1)
  draws <- drift_draws(4000, matrix(c(-0.5, 0.30, 0.10, -0.4), 2, byrow = TRUE))
  expect_message(res <- ctmaEqual(ctmaInvariantFit = bayes_fit(draws)),
    "no -2LL difference test")
  expect_s3_class(res, "CoTiMAEqualPosterior")
  tab <- res$posteriorDifferences
  expect_equal(nrow(tab), 1L)
  expect_equal(c(tab$effect1, tab$effect2), c("V2toV1", "V1toV2"))
  d <- draws[, 1, 2] - draws[, 2, 1]
  expect_equal(tab$mean, mean(d))
  expect_equal(tab$lower_95, unname(stats::quantile(d, 0.025)))
  expect_equal(tab$upper_99, unname(stats::quantile(d, 0.995)))
  expect_false(tab$zero_in_95)
  expect_false(tab$zero_in_99)
  expect_equal(tab$prob_effect1_larger, 1)
  expect_null(res$summary$ll_diff_test)
  expect_false(any(grepl("simultaneous", names(tab))))
  expect_output(summary(res), "posterior_differences")
})

test_that("equal invariant effects keep 0 inside the credible intervals", {
  set.seed(2)
  draws <- drift_draws(4000, matrix(c(-0.5, 0.2, 0.2, -0.4), 2, byrow = TRUE),
    sd = 0.05)
  res <- suppressMessages(ctmaEqual(ctmaInvariantFit = bayes_fit(draws)))
  expect_true(res$posteriorDifferences$zero_in_95)
  expect_true(res$posteriorDifferences$zero_in_99)
})

test_that("g invariant effects give g(g-1)/2 pairs and a simultaneous band", {
  set.seed(3)
  draws <- drift_draws(4000, matrix(c(-0.5, 0.2, 0.1, -0.4), 2, byrow = TRUE),
    sd = 0.05)
  fit <- bayes_fit(draws, ti_effect = c(FALSE, FALSE, FALSE, TRUE))
  res <- suppressMessages(ctmaEqual(ctmaInvariantFit = fit,
    credibleLevels = c(0.9, 0.95)))
  tab <- res$posteriorDifferences
  expect_equal(nrow(tab), 3L)
  expect_true(all(c("lower_90", "upper_95", "simultaneous_lower_95",
    "simultaneous_zero_in_90") %in% names(tab)))
  expect_true(all(tab$simultaneous_lower_95 <= tab$lower_95 + 1e-12))
  expect_true(all(tab$simultaneous_upper_95 >= tab$upper_95 - 1e-12))
})

test_that("a rope classifies the differences", {
  set.seed(4)
  draws <- drift_draws(4000, matrix(c(-0.5, 0.2, 0.2, -0.4), 2, byrow = TRUE),
    sd = 0.005)
  res <- suppressMessages(ctmaEqual(ctmaInvariantFit = bayes_fit(draws),
    rope = 0.05))
  expect_equal(res$posteriorDifferences$rope_decision, "equal")
  expect_equal(res$posteriorDifferences$prob_in_rope, 1)
  draws[, 1, 2] <- draws[, 1, 2] + 0.3
  res <- suppressMessages(ctmaEqual(ctmaInvariantFit = bayes_fit(draws),
    rope = c(-0.05, 0.05)))
  expect_equal(res$posteriorDifferences$rope_decision, "different")
  draws[, 1, 2] <- draws[, 1, 2] - 0.25 + stats::rnorm(4000, 0, 0.05)
  res <- suppressMessages(ctmaEqual(ctmaInvariantFit = bayes_fit(draws),
    rope = 0.05))
  expect_equal(res$posteriorDifferences$rope_decision, "undecided")
})

test_that("posterior arguments and missing draws are rejected clearly", {
  set.seed(5)
  draws <- drift_draws(100, matrix(c(-0.5, 0.2, 0.1, -0.4), 2, byrow = TRUE))
  fit <- bayes_fit(draws)
  expect_error(ctmaEqual(ctmaInvariantFit = fit, credibleLevels = 95),
    "credibleLevels")
  expect_error(ctmaEqual(ctmaInvariantFit = fit, rope = -1), "half-width")
  expect_error(ctmaEqual(ctmaInvariantFit = fit, rope = c(0.1, -0.1)),
    "lower < upper")
  fit$studyFitList$stanfit$transformedpars$pop_DRIFT <- NULL
  fit$studyFitList$stanfit <- list(transformedpars = list())
  expect_error(suppressWarnings(ctmaEqual(ctmaInvariantFit = fit)),
    "no posterior draws")
})

test_that("ctmaEqual warns that a MAP fit gives only an approximate test", {
  map <- mock_fit(100, 10, priors = TRUE, where = "stan")
  # The mock carries no model, so the call stops after the warning. The
  # warning is collected separately; otherwise the expected error would mask
  # a missing warning.
  seen <- character()
  expect_error(withCallingHandlers(
    ctmaEqual(ctmaInvariantFit = map),
    warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), "model specification")
  expect_true(any(grepl("only approximate", seen)))
})
