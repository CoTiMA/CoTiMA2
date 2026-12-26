# ctmaBiG(): selected PET-PEESE estimator, time lag adjustment, OpenMx route,
# and the standard error limit of funnel plots.

labels <- c("V1toV1", "V2toV1", "V1toV2", "V2toV2")

# Effects and SEs that both grow with short lags: asymmetry without bias.
lag_data <- function(k = 12L) {
  lag <- rep(c(1, 2, 3, 6, 12, 24), length.out = k)
  wiggle <- rep(c(-1, 1, 1, -1, 0), length.out = k)
  se <- .3 / lag^.5 * (1 + .1 * rep(c(1, -1, 0), length.out = k))
  effect <- .25 - .06 * log(lag) + .01 * wiggle
  list(lag = lag, effect = cbind(-effect, effect, effect, -effect),
    se = cbind(se, se, se, se))
}

make_big_init <- function(d, lags = d$lag) {
  z <- as.vector(scale(seq_len(20)))
  fits <- lapply(seq_len(nrow(d$effect)), function(i) {
    draws <- array(NA_real_, c(20, 2, 2))
    for (j in 1:4) {
      draws[, (j + 1) %/% 2, 2 - j %% 2] <- d$effect[i, j] + z * d$se[i, j]
    }
    structure(list(stanfit = list(transformedpars = list(pop_DRIFT = draws,
      pop_DIFFUSIONcov = draws + 10, pop_T0cov = draws + 20))),
      class = "ctStanFit")
  })
  zero <- function(names) list(stats::setNames(rep(0, 4), names))
  list(model.type = "ct", n.latent = 2L, activeDirectory = tempdir(),
    studyFitList = fits,
    studyList = lapply(seq_along(lags), function(i) {
      list(originalStudyNo = 100 + i, delta_t = lags[i])
    }),
    statisticsList = list(allSampleSizes = rep(100, length(lags))),
    parameterNames = list(DRIFT = labels),
    modelResults = list(DRIFT = zero(labels),
      DIFFUSION = zero(paste0("diff_", 1:4)),
      T0VAR = zero(paste0("T0var_", 1:4))), summary = list())
}
quiet <- function(expr) suppressMessages(suppressWarnings(expr))

test_that("the selected PET-PEESE estimator is reported with its p value", {
  init <- make_big_init(lag_data())
  for (alpha in c(1e-8, .9999)) {
    estimates <- quiet(ctmaBiG(init, PETPEESEalpha = alpha))$summary$estimates
    choice <- estimates[["PET-PEESE selected estimator"]]
    corrected <- estimates[["PET-PEESE corrections"]]
    expect_identical(rownames(choice), labels)
    expect_identical(choice$Estimator, rep(if (alpha < .5) "PET" else "PEESE", 4))
    for (j in labels) {
      expect_equal(corrected["PET_PEESE_Drift", j],
        corrected[paste0(choice[j, "Estimator"], "_Drift"), j])
    }
    expect_equal(choice$PETPEESEalpha, rep(alpha, 4))
  }
})

test_that("the lag adjustment matches direct regressions", {
  d <- lag_data()
  estimates <- quiet(ctmaBiG(make_big_init(d), lagAdjustment = TRUE,
    digits = 10))$summary$estimates
  adjusted <- estimates[["Egger's tests and PET-PEESE adjusted for time lags"]]
  w <- 1 / d$se[, 2]^2
  log_lag <- log(d$lag) - stats::weighted.mean(log(d$lag), w)
  pet <- stats::coef(summary(stats::lm(d$effect[, 2] ~ d$se[, 2] + log_lag,
    weights = w)))
  expect_equal(unname(adjusted[c("PET_Drift", "PET_SE"), "V2toV1"]),
    unname(pet[1, 1:2]), tolerance = 1e-6)
  expect_equal(unname(adjusted[c("Egger's b0", "SE(b0)", "T", "p"), "V2toV1"]),
    unname(pet[2, ]), tolerance = 1e-6)
  expect_equal(unname(adjusted["log(lag) b", "V2toV1"]), unname(pet[3, 1]),
    tolerance = 1e-6)
  # The asymmetry is due to the lags: significant before, not afterwards.
  expect_lt(estimates[["Egger's tests"]]["p", "V2toV1"], .05)
  expect_gt(adjusted["p", "V2toV1"], .05)
})

test_that("the lag adjustment is optional and leaves other results alone", {
  init <- make_big_init(lag_data())
  without <- quiet(ctmaBiG(init))$summary$estimates
  with <- quiet(ctmaBiG(init, lagAdjustment = TRUE))$summary$estimates
  added <- setdiff(names(with), names(without))
  expect_identical(added, c("Egger's tests and PET-PEESE adjusted for time lags",
    "PET-PEESE selected estimator adjusted for time lags"))
  expect_identical(with[setdiff(names(with), added)], without)
  expect_error(ctmaBiG(init, lagAdjustment = NA), "TRUE or FALSE")
})

test_that("unusable time lags are reported instead of guessed", {
  d <- lag_data()
  expect_warning(
    constant <- suppressMessages(ctmaBiG(make_big_init(d, rep(6, 12)),
      lagAdjustment = TRUE)), "do not differ")
  expect_false(any(grepl("adjusted", names(constant$summary$estimates))))
  partly <- replace(d$lag, 1:2, NA)
  estimates <- quiet(ctmaBiG(make_big_init(d, partly),
    lagAdjustment = TRUE))$summary$estimates
  expect_equal(unname(estimates[[
    "Egger's tests and PET-PEESE adjusted for time lags"]]["AnalysedStudies", ]),
    rep(10, 4))
  expect_warning(suppressMessages(ctmaBiG(
    make_big_init(d, replace(d$lag, 1:9, NA)), lagAdjustment = TRUE)),
    "fewer than five")
})

test_that("OpenMx-fitted Init fits are analysed", {
  skip_if_not_installed("OpenMx")
  d <- lag_data()
  init <- list(model.type = "mx", n.studies = 12L, activeDirectory = tempdir(),
    modelResults = list(DRIFT = list(rep(0, 4))),
    studyList = lapply(1:13, function(i) list(sampleSize = 100)),
    studyFitList = lapply(1:12, function(i) {
      estimate <- stats::setNames(c(d$effect[i, ], rep(.1, 6)),
        c(labels, paste0("diff_", 1:3), paste0("T0var_", 1:3)))
      se <- matrix(c(d$se[i, ], rep(.1, 6)), dimnames = list(names(estimate), NULL))
      list(mxobj = list(output = list(estimate = estimate, standardErrors = se)))
    }))
  local_mocked_bindings(zcurve = function(z, ...) list(z = z),
    .package = "zcurve")
  result <- quiet(ctmaBiG(init))
  expect_s3_class(result, "CoTiMAFit")
  expect_equal(
    result$summary$estimates[["Fixed Effects of Drift Coefficients"]][
      "FixedEffect_Drift", "V2toV1"],
    round(stats::weighted.mean(d$effect[, 2], 1 / d$se[, 2]^2), 4))
  expect_warning(suppressMessages(ctmaBiG(init, lagAdjustment = TRUE)),
    "not available for OpenMx")
})

test_that("funnel plots omit and name studies above the SE limit", {
  se <- c(.05, .06, .08, .07, 5)
  expect_true(all(.ctmaFunnelStudies(se, NULL, 1:5, "V1toV2")$shown))
  for (limit in list("auto", 1)) {
    expect_message(funnel <- .ctmaFunnelStudies(se, limit, 101:105, "V1toV2"),
      "105 (5)", fixed = TRUE)
    expect_identical(funnel$shown, c(TRUE, TRUE, TRUE, TRUE, FALSE))
  }
  expect_null(.ctmaFunnelStudies(se[1:4], "auto", 1:4, "V1toV2")$label)
  many <- suppressMessages(.ctmaFunnelStudies(c(.1, 1:15), .5, 1:16, "V1toV2"))
  expect_match(many$label, "and 10 more$")
  expect_error(.ctmaFunnelStudies(se, .01, 1:5, "V1toV2"), "No study")
  for (bad in list("all", -1, c(1, 2), NA_real_)) {
    expect_error(.ctmaCheckFunnelLimit(bad), "funnelMaxSE")
  }
})

test_that("funnelMaxSE reaches the drawn axis", {
  d <- lag_data()
  d$se[12, ] <- 50
  big <- quiet(ctmaBiG(make_big_init(d)))
  big$plot.type <- "funnel"
  limits <- list()
  local_mocked_bindings(.ctmaPlotSave = function(path) {
    limits[[length(limits) + 1L]] <<- graphics::par("usr")[3:4]
    invisible(path)
  })
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE) # keep the mock clean-up
  quiet(ctmaPlot(big))
  quiet(ctmaPlot(big, funnelMaxSE = "auto"))
  expect_length(limits, 8L)
  expect_gt(max(limits[[1]]), 50)
  expect_lt(max(limits[[5]]), 1)
  expect_error(quiet(ctmaPlot(big, funnelMaxSE = "x")), "funnelMaxSE")
})

test_that("excluded studies are left out of funnel and forest plots", {
  d <- lag_data()
  init <- make_big_init(d)
  init$statisticsList$allSampleSizes <- 100 * seq_len(12)
  big <- quiet(ctmaBiG(init, excludeStudies = c(2, 5)))
  dropped <- .ctmaPlotDropExcluded(big)
  keep <- setdiff(1:12, c(2, 5))
  expect_equal(unname(dropped$modelResults$DRIFT[, "V2toV1"]),
    d$effect[keep, 2])
  expect_equal(vapply(dropped$studyList, `[[`, numeric(1), "originalStudyNo"),
    100 + keep)
  expect_equal(dropped$statisticsList$allSampleSizes, 100 * keep)
  # Without exclusions the object is untouched.
  complete <- quiet(ctmaBiG(init))
  expect_identical(.ctmaPlotDropExcluded(complete), complete)

  for (excluded in list(c(2, 5), 12)) {
    fit <- quiet(ctmaBiG(init, excludeStudies = excluded))
    files <- character()
    local({
      local_mocked_bindings(.ctmaPlotSave = function(path) {
        files <<- c(files, path)
        invisible(path)
      }, .package = "CoTiMA2")
      grDevices::pdf(NULL)
      on.exit(grDevices::dev.off(), add = TRUE)
      quiet(ctmaPlot(fit))
    })
    expect_length(files, 8L)
  }
})
