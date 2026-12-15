# Native pooled fits skip the summary block of ctmaFit(), so the stored
# $summary lacked fields that the original CoTiMA and the Stan backend provide,
# notably estimates_original_time_scale and the moderator effects. These tests
# need no engine: the engine summary is a fixture.

native_estimates <- function() {
  data.frame(matrix = c("LAMBDA", "DRIFT", "DRIFT", "DRIFT", "DRIFT",
      "DIFFUSIONcov", "asymDIFFUSIONcov"),
    row = c(1, 1, 1, 2, 2, 1, 1), col = c(1, 1, 2, 1, 2, 1, 1),
    mode = c(1, -.4, .2, .1, -.3, .5, .9), Mean = c(1, -.41, .21, .11, -.31, .52, .91),
    sd = c(0, .05, .04, .03, .02, .06, .1), `2.5%` = c(1, -.5, .1, .05, -.35, .4, .7),
    `50%` = c(1, -.4, .2, .1, -.3, .5, .9), `97.5%` = c(1, -.3, .3, .15, -.25, .6, 1.1),
    check.names = FALSE)
}

native_engine <- function(predictor = "TI5") {
  tip <- data.frame(mode = c(.1, -1, .5), mean = c(.1, -1.2, .4),
    sd = c(.05, .3, .2), `2.5%` = c(0, -1.8, 0), `50%` = c(.1, -1, .5),
    `97.5%` = c(.2, -.6, .8), mean_over_sd = c(2, -4, 2), check.names = FALSE)
  rownames(tip) <- c("tip_TI1_diff_eta1", paste0("tip_", predictor, c("_V1toV1", "_V2toV1")))
  list(tipreds = tip)
}

test_that("the stored native summary carries the established fields in order", {
  setup <- list(argumentList = list(scaleTime = NULL, randomIntercepts = FALSE,
    pointEstimate = "auto"))
  stored <- list(loglik = -10, minus2ll = 20, n.parameters = 7L,
    estimates = native_estimates())
  out <- .ctmaNativeLegacySummary(stored, setup, engine = list())
  legacy <- .ctmaLegacySummaryFields[.ctmaLegacySummaryFields %in% names(out)]
  expect_identical(names(out)[seq_along(legacy)], legacy)
  # Every established field exists, even when scaleTime was not set.
  expect_true(all(setdiff(.ctmaLegacySummaryFields,
    c("opt.lag.orig.time", "opt.lag.scaled.time", "max.effects")) %in% names(out)))
  expect_identical(out$scaledTime, 1)
  expect_identical(out$randomIntercepts, "Not estimated.")
  expect_null(out$mod.effects)
  expect_identical(out$WEC_estimates_original_time_scale, list())
  orig <- out$estimates_original_time_scale
  expect_identical(as.character(orig$matrix),
    c("DRIFT", "DRIFT", "DRIFT", "DRIFT", "DIFFUSIONcov"))
  expect_equal(orig$Mean, c(-.41, .21, .11, -.31, .52))
  expect_identical(out$loglik, -10)
})

test_that("original-time estimates and moderator effects use scaleTime", {
  coding <- list(list(name = "Control", predictors = "TI5", categories = NULL,
    categoryMap = NULL))
  setup <- list(argumentList = list(scaleTime = .5, pointEstimate = "mean"),
    moderatorCoding = coding)
  out <- .ctmaNativeLegacySummary(list(estimates = native_estimates()), setup,
    native_engine())
  expect_equal(out$estimates_original_time_scale$Mean,
    .5 * c(-.41, .21, .11, -.31, .52))
  expect_equal(out$estimates_original_time_scale$sd,
    .5 * c(.05, .04, .03, .02, .06))
  mod <- out$mod.effects
  expect_identical(rownames(mod), c("Control_on_V1toV1", "Control_on_V2toV1"))
  expect_false("mean_over_sd" %in% names(mod))
  expect_equal(mod$Tvalues, c(-1.2 / .3, .4 / .2))
  orig <- out$mod_effects_original_time_scale
  expect_equal(orig$mean, .5 * mod$mean)
  expect_equal(orig$`97.5%`, .5 * mod$`97.5%`)
  expect_equal(orig$Tvalues, mod$Tvalues)
})

test_that("categorical moderator effects are labelled like Stan fits", {
  coding <- list(list(name = "Burnout Measure", predictors = "TI5",
    categories = c(1, 2), categoryMap = NULL))
  setup <- list(argumentList = list(scaleTime = 1), moderatorCoding = coding)
  out <- .ctmaNativeLegacySummary(list(estimates = native_estimates()), setup,
    native_engine())
  expect_identical(rownames(out$mod.effects),
    paste0("2  (category value) of Burnout Measure_on_", c("V1toV1", "V2toV1")))
  # catsToCompare recodes categories; the label keeps the input value.
  coding[[1]]$categories <- c(1, 9)
  coding[[1]]$categoryMap <- list(from = c(1, 2), to = c(1, 9))
  setup$moderatorCoding <- coding
  out <- .ctmaNativeLegacySummary(list(estimates = native_estimates()), setup,
    native_engine())
  expect_match(rownames(out$mod.effects)[1], "^2  \\(category value\\)")
})

test_that("values already stored are never overwritten", {
  setup <- list(argumentList = list(scaleTime = .5))
  stored <- list(model = "kept", estimates = native_estimates(),
    estimates_original_time_scale = "kept")
  out <- .ctmaNativeLegacySummary(stored, setup, list())
  expect_identical(out$model, "kept")
  expect_identical(out$estimates_original_time_scale, "kept")
})

test_that("printed summaries show the original-time fields when the scales differ", {
  answer <- list(estimates = native_estimates(),
    estimates_original_time_scale = .ctmaOriginalRateTable(native_estimates(), .5))
  object <- list(argumentList = list(scaleTime = .5))
  shown <- capture.output(print(.ctmaAddSummaryTimeScales(answer, object,
    "conventional")))
  expect_true(any(grepl("estimates_original_time_scale", shown, fixed = TRUE)))
  object$argumentList$scaleTime <- 1
  answer$estimates_original_time_scale <- .ctmaOriginalRateTable(native_estimates(), 1)
  shown <- capture.output(print(.ctmaAddSummaryTimeScales(answer, object,
    "conventional")))
  expect_false(any(grepl("estimates_original_time_scale", shown, fixed = TRUE)))
})

native_pars <- function() {
  data.frame(matrix = c("DRIFT", "DRIFT", "DRIFT", "DRIFT", "DIFFUSION", "DIFFUSION",
      "DIFFUSION", "T0VAR", "T0VAR", "T0VAR"),
    row = c(1, 1, 2, 2, 1, 2, 2, 1, 2, 2), col = c(1, 2, 1, 2, 1, 1, 2, 1, 1, 2),
    param = c("V1toV1", "V2toV1", "V1toV2", "V2toV2", "diff_eta1", "diff_eta2_eta1",
      "diff_eta2", "T0var_eta1", "T0var_eta2_eta1", "T0var_eta2"),
    stringsAsFactors = FALSE)
}

native_results_table <- function() {
  table <- native_estimates()
  extra <- data.frame(matrix = c("DIFFUSIONcov", "DIFFUSIONcov", "DIFFUSIONcov",
      "T0cov", "T0cov", "T0cov", "T0cov", "CINT", "CINT"),
    row = c(2, 1, 2, 1, 1, 2, 2, 1, 2), col = c(1, 2, 2, 1, 2, 1, 2, 1, 1),
    mode = c(.1, .1, .6, 1, .4, .4, 1, 0, 0), Mean = c(.11, .11, .62, 1, .41, .41, 1, 0, 0),
    sd = 0, `2.5%` = 0, `50%` = 0, `97.5%` = 0, check.names = FALSE)
  rbind(table, extra)
}

test_that("native pooled fits store modelResults in the Stan layout", {
  setup <- list(argumentList = list(scaleTime = .5, pointEstimate = "auto",
    mod.number = 2, invariantDrift = c("V1toV2", "V2toV1")),
    ctModel = list(pars = native_pars(), latentNames = c("eta1", "eta2")))
  out <- list(n.latent = 2L, ctModel = setup$ctModel,
    summary = list(estimates = native_results_table(),
      mod_effects_original_time_scale = data.frame(mean = 1)))
  out <- .ctmaNativeLegacyResults(out, setup)
  mr <- out$modelResults
  # Row-wise: V1toV1, V2toV1 (row 1, col 2), V1toV2, V2toV2; mode column (auto).
  expect_equal(unname(mr$DRIFT), c(-.4, .2, .1, -.3))
  expect_identical(names(mr$DRIFT), paste("DRIFT", c("V1toV1", "V2toV1", "V1toV2", "V2toV2")))
  expect_equal(unname(mr$DRIFToriginal_time_scale), .5 * c(-.4, .2, .1, -.3))
  expect_equal(unname(mr$DIFFUSION), c(.5, .1, .1, .6))
  expect_identical(names(mr$DIFFUSION), c("diff_eta1", "diff_eta1_eta2", "diff_eta2_eta1", "diff_eta2"))
  expect_equal(unname(mr$DIFFUSIONoriginal_time_scale), .5 * c(.5, .1, .1, .6))
  expect_equal(unname(mr$T0VAR), c(1, .4, .4, 1))
  expect_equal(mr$CINT, c(0, 0))
  expect_identical(mr$MOD, data.frame(mean = 1))
  expect_identical(out$parameterNames$DRIFT, c("V1toV1", "V2toV1", "V1toV2", "V2toV2"))
  expect_identical(out$parameterNames$DIFFUSION,
    c("diff_eta1", "diff_eta2_eta1", "diff_eta2_eta1", "diff_eta2"))
  expect_identical(out$model.type, "ct")
  expect_identical(out$n.moderators, 1L)
  expect_identical(out$invariantDrift, c("V1toV2", "V2toV1"))
  expect_true("invariantDrift" %in% names(.ctmaNativeLegacyResults(
    list(n.latent = 2L, summary = list()), list(argumentList = list()))))
})

test_that("a native pooled fit with modelResults still reaches the native plot adapter", {
  native <- structure(list(), class = c("ctmaCtsemJuliaFit", "ctJuliaFit", "ctFit"))
  marked <- structure(list(DRIFT = c(-.4, .2, .1, -.3)), ctma_native_pooled = TRUE)
  x <- structure(list(studyFitList = native, n.studies = 1L,
    modelResults = marked), class = "CoTiMAFit")
  expect_true(.ctmaPlotIsNativePooled(x))
  stored <- .ctmaNativeLegacyResults(list(n.latent = 2L,
    summary = list(estimates = native_results_table())), list(argumentList = list()))
  expect_true(isTRUE(attr(stored$modelResults, "ctma_native_pooled")))
  legacy <- structure(list(n.studies = 1L, modelResults = list(DRIFT = 1)),
    class = "CoTiMAFit")
  expect_false(.ctmaPlotIsNativePooled(legacy))
})
