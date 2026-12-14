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

test_that("ctmaEqual rejects a Bayesian fit before any refit", {
  bayes <- mock_fit(100, 10, optimize = FALSE, priors = TRUE, where = "stan")
  expect_error(ctmaEqual(ctmaInvariantFit = bayes),
               "no chi-square reference distribution for Bayesian fits")
  bayes_arg <- mock_fit(100, 10, optimize = FALSE, priors = TRUE)
  expect_error(ctmaEqual(ctmaInvariantFit = bayes_arg), "Bayesian sampling")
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
