# Selection models with a priori weights (Vevea & Woods, 2005) in ctmaBiG().

est <- c(-.31, -.12, -.25, -.05, -.40, .03, -.18, -.09, -.52, -.02, -.15, -.22)
se <- c(.10, .05, .14, .04, .21, .06, .07, .08, .25, .03, .12, .09)

# Init fit whose draws reproduce given drift coefficients and SEs exactly.
make_init_fit <- function(drift, drift_se, scale_time = NULL) {
  labels <- c("V1toV1", "V2toV1", "V1toV2", "V2toV2")
  z <- as.vector(scale(seq_len(20)))
  fits <- lapply(seq_len(nrow(drift)), function(i) {
    draws <- array(NA_real_, c(20, 2, 2))
    draws[, 1, 1] <- drift[i, 1] + z * drift_se[i, 1]
    draws[, 1, 2] <- drift[i, 2] + z * drift_se[i, 2]
    draws[, 2, 1] <- drift[i, 3] + z * drift_se[i, 3]
    draws[, 2, 2] <- drift[i, 4] + z * drift_se[i, 4]
    structure(list(stanfit = list(transformedpars = list(
      pop_DRIFT = draws, pop_DIFFUSIONcov = draws + 10,
      pop_T0cov = draws + 20))), class = "ctStanFit")
  })
  values <- function(names) list(stats::setNames(rep(0, 4), names))
  list(model.type = "stanct", n.latent = 2L, activeDirectory = tempdir(),
    studyFitList = fits, studyList = NULL,
    statisticsList = list(allSampleSizes = rep(100, nrow(drift))),
    modelResults = list(DRIFT = values(labels), DIFFUSION = values(paste0("diff_", 1:4)),
      T0VAR = values(paste0("T0var_", 1:4))),
    summary = list(scaleTime = scale_time))
}
drift <- cbind(est - .3, est, -est, est - .2)
drift_se <- cbind(se, se, se, se)
quiet_big <- function(...) {
  suppressMessages(suppressWarnings(CoTiMA2::ctmaBiG(...)))
}

test_that("selection models reproduce the weightr reference values", {
  weights <- .ctmaSelectionWeights()
  common <- t(vapply(weights, function(w) {
    .ctmaSelectionEstimate(est, se, w, direction = -1)
  }, numeric(3)))
  random <- t(vapply(weights, function(w) {
    .ctmaSelectionEstimate(est, se, w, random = TRUE, direction = -1)
  }, numeric(3)))
  # weightr::weightfunct() 2.0.2 with reversed signs
  expect_lt(max(abs(common[, "estimate"] -
    c(-.07687, -.06699, -.04778, -.07622, -.07483))), 1.1e-5)
  expect_lt(max(abs(common[, "SE"] -
    c(.01780, .01831, .02071, .01745, .01710))), 1.1e-5)
  expect_lt(max(abs(random[, "estimate"] -
    c(-.11828, -.09420, -.05410, -.11428, -.10872))), 1e-3)
  # tighter convergence than weightr
  expect_lt(max(abs(random[, "estimate"] -
    c(-.11780, -.09393, -.05390, -.11375, -.10802))), 1.1e-5)
  expect_lt(max(abs(random[, "tau2"] -
    c(.00514, .00423, .00401, .00447, .00369))), 1.1e-5)
})

test_that("estimates mirror with the direction and follow the time unit", {
  w <- .ctmaSelectionWeights()[["Severe one-tailed"]]
  for (random in c(FALSE, TRUE)) {
    negative <- .ctmaSelectionEstimate(est, se, w, random = random,
      direction = -1)
    positive <- .ctmaSelectionEstimate(-est, se, w, random = random)
    expect_equal(positive, negative * c(-1, 1, 1), tolerance = 1e-6)
    scaled <- .ctmaSelectionEstimate(est / 500, se / 500, w, random = random,
      direction = -1)
    expect_equal(scaled, negative / c(500, 500, 500^2), tolerance = 1e-5)
  }
})

test_that("extreme and homogeneous effects are handled", {
  w <- .ctmaSelectionWeights()[["Severe one-tailed"]]
  # The one-tailed p value underflows to zero.
  extreme <- .ctmaSelectionEstimate(c(-50, -49.99, -50.01), rep(.01, 3), w,
    direction = -1)
  expect_equal(extreme[["estimate"]], -50, tolerance = 1e-6)
  # Without between-study variance the random effect equals the common effect.
  expect_equal(
    .ctmaSelectionEstimate(rep(-.1, 8), rep(.05, 8), w, random = TRUE,
      direction = -1),
    .ctmaSelectionEstimate(rep(-.1, 8), rep(.05, 8), w, direction = -1))
  expect_true(all(is.na(.ctmaSelectionEstimate(c(.1, NA), c(.1, .1), w))))
})

test_that("invalid selection settings are rejected", {
  settings <- function(...) {
    .ctmaSelectionSettings(..., parameter_names = c("V1toV1", "V2toV1"))
  }
  expect_error(settings(cuts = c(.05, 1)), "selectionWeights")
  expect_error(settings(cuts = c(.05, .5), weights = list(a = c(1, 1))),
    "ending with 1")
  expect_error(settings(weights = list(c(1, 1))), "unique name")
  expect_error(settings(weights = list(a = c(1, 1))), "6 positive weights")
  expect_error(settings(weights = list(a = c(1, 1, 1, 1, 1, 0))),
    "6 positive weights")
  expect_error(settings(direction = c(V2toV1 = 2)), "only 1")
  expect_error(settings(direction = 1), "must be named")
  expect_error(settings(direction = c(V3toV1 = 1)), "Available: V1toV1")
  expect_named(settings(cuts = c(.05, 1), weights = list(a = c(1, .5)))$weights,
    "a")
})

test_that("ctmaBiG() adds selection models only on request", {
  init <- make_init_fit(drift, drift_se)
  without <- quiet_big(init)
  with <- quiet_big(init, selection = TRUE)
  estimates <- with$summary$estimates
  expect_false("Selection models" %in% names(without$summary$estimates))
  expect_identical(estimates[names(estimates) != "Selection models"],
    without$summary$estimates)

  selection <- estimates[["Selection models"]]
  # Without selection the common effect equals the established analysis.
  fixed <- estimates[["Fixed Effects of Drift Coefficients"]]
  expect_equal(selection[["Common effects"]]["No selection", ],
    fixed["FixedEffect_Drift", ])
  expect_equal(selection[["Common effects"]]["No selection SE", ],
    fixed["FixedEffect_DriftSE", ])
  expect_equal(selection[["Common effects"]]["Severe one-tailed", "V2toV1"],
    -.0478)
  expect_identical(selection[["Expected direction"]]$Expected,
    c("negative", "negative", "positive", "negative"))
  counts <- selection[["Number of studies per one-tailed p value interval"]]
  expect_equal(unname(colSums(counts)), rep(12, 4))
  expect_warning(suppressMessages(CoTiMA2::ctmaBiG(init, selection = TRUE)),
    "three or fewer studies")
  expect_output(suppressMessages(print(summary(with))), "Severe one-tailed")
})

test_that("a specified direction is used and reported", {
  selection <- quiet_big(make_init_fit(drift, drift_se), selection = TRUE,
    selectionDirection = c(V2toV1 = 1)
  )$summary$estimates[["Selection models"]]
  expect_identical(selection[["Expected direction"]]["V2toV1", "Expected"],
    "positive")
  expect_identical(selection[["Expected direction"]]$Source == "specified",
    c(FALSE, TRUE, FALSE, FALSE))
  # Selection for positive effects makes the corrected effect more negative.
  expect_lt(selection[["Common effects"]]["Severe one-tailed", "V2toV1"],
    selection[["Common effects"]]["No selection", "V2toV1"])
})

test_that("excluded studies and undone time scaling are respected", {
  excluded <- quiet_big(make_init_fit(drift, drift_se), selection = TRUE,
    excludeStudies = 9)$summary$estimates[["Selection models"]]
  expect_equal(unname(colSums(
    excluded[["Number of studies per one-tailed p value interval"]])),
    rep(11, 4))
  scaled <- quiet_big(make_init_fit(drift / 2, drift_se / 2, scale_time = 2),
    selection = TRUE)
  expect_equal(scaled$summary$estimates[["Selection models"]],
    quiet_big(make_init_fit(drift, drift_se),
      selection = TRUE)$summary$estimates[["Selection models"]])
})

test_that("selection models cover discrete time effects", {
  z <- as.vector(scale(seq_len(20)))
  study <- 0L
  local_mocked_bindings(ctStanDiscretePars = function(fit, ...) {
    study <<- study + 1L
    # auto-regressive effects are positive in discrete time
    centre <- c(.6 + est[study] / 5, est[study], -est[study],
      .7 + est[study] / 5)
    draws <- array(NA_real_, c(20, 1, 1, 2, 2))
    draws[, 1, 1, 1, 1] <- centre[1] + z * se[study]
    draws[, 1, 1, 1, 2] <- centre[2] + z * se[study]
    draws[, 1, 1, 2, 1] <- centre[3] + z * se[study]
    draws[, 1, 1, 2, 2] <- centre[4] + z * se[study]
    draws
  }, .package = "ctsem")
  estimates <- quiet_big(make_init_fit(drift, drift_se), selection = TRUE,
    dt = 1, selectionDirection = c(V1toV1 = -1, V2toV1 = -1)
  )$summary$estimates
  discrete <- estimates[["Selection models in DISCRETE TIME"]]
  expect_identical(discrete[["Expected direction"]]$Expected,
    c("positive", "negative", "positive", "positive"))
  expect_identical(discrete[["Expected direction"]]$Source[1:2],
    c("sign of the common effect", "specified"))
  expect_equal(discrete[["Common effects"]]["No selection", ],
    estimates[["Fixed Effects of DISCRETE TIME Drift Coefficients"]][
      "FixedEffect_Drift", ])
  expect_equal(
    unname(discrete[["Common effects"]]["Severe one-tailed", "V2toV1"]),
    -.0478)
})
