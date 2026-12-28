## Continuous and categorical moderators in one ctmaFit() call: mod.type takes
## one type per moderator. No estimation engine is needed: fit = FALSE, and the
## engine call of the plots is mocked.

mixed_first <- c(1, 1, 2, 3, 3, 2)
mixed_second <- c(0.72, 0.70, 0.65, 0.66, 0.71, 0.60)

mixed_fit <- function(...) {
  local_mocked_bindings(
    .ctmaRequireCtsemJuliaLaplace = function() list(available = TRUE),
    .package = "CoTiMA2")
  e <- new.env()
  utils::data("CoTiMAInitFit_6", package = "CoTiMA2", envir = e)
  init <- e$CoTiMAInitFit_6
  for (i in seq_along(init$studyList)) {
    init$studyList[[i]]$moderators <- c(mixed_first[i], mixed_second[i])
  }
  utils::capture.output(out <- suppressMessages(suppressWarnings(ctmaFit(
    ctmaInitFit = init, fit = FALSE, backend = "ctsemjulia",
    activeDirectory = paste0(tempdir(), "/"), ...))))
  out
}

drift_effects <- function(out, predictor) {
  pars <- out$ctModel$pars
  pars[pars$matrix == "DRIFT", paste0(predictor, "_effect")] %in% TRUE
}

test_that("a categorical and a continuous moderator share one model", {
  out <- mixed_fit(mod.number = 1:2, mod.type = c("cat", "cont"),
    mod.names = c("Measure", "Control"))
  expect_equal(out$argumentList$mod.type, c("cat", "cont"))
  expect_equal(out$ctModel$TIpredNames, paste0("TI", 1:8))

  measure <- out$moderatorCoding[[1]]
  control <- out$moderatorCoding[[2]]
  expect_equal(measure$name, "Measure")
  expect_equal(measure$predictors, c("TI6", "TI7"))
  expect_equal(measure$categories, c(1, 2, 3))
  expect_equal(as.numeric(measure$reference), mixed_first)
  expect_equal(control$name, "Control")
  expect_equal(control$predictors, "TI8")
  expect_null(control$categories)
  expect_equal(as.numeric(control$reference), mixed_second)
  for (predictor in paste0("TI", 6:8)) expect_true(all(drift_effects(out, predictor)))

  # The predictors reach the data: centred dummies and standardised values.
  data <- as.data.frame(out$data)
  expect_setequal(round(unique(data$TI6), 8), round(c(0, 1) - measure$center[1], 8))
  expect_setequal(round(unique(data$TI8), 8),
    round((mixed_second - control$center) / control$scale, 8))
})

test_that("moderator tables build profiles for either moderator", {
  out <- mixed_fit(mod.number = 1:2, mod.type = c("cat", "cont"),
    mod.names = c("Measure", "Control"))
  predictors <- out$ctModel$TIpredNames
  profile <- .ctmaModeratorProfiles(out, predictors, "Measure", NULL, NULL, NULL)$values
  centre <- out$moderatorCoding[[1]]$center
  expect_equal(unname(profile[, "TI6"]), c(0, 1, 0) - centre[1])
  expect_equal(unname(profile[, "TI7"]), c(0, 0, 1) - centre[2])
  expect_true(all(profile[, "TI8"] == 0))
  control <- out$moderatorCoding[[2]]
  profile <- .ctmaModeratorProfiles(out, predictors, "Control", 0.7, NULL, NULL)$values
  expect_equal(unname(profile[, "TI8"]), (0.7 - control$center) / control$scale)
  expect_true(all(profile[, c("TI6", "TI7")] == 0))
})

test_that("the predictors follow the order of mod.number", {
  out <- mixed_fit(mod.number = 2:1, mod.type = c("cont", "cat"))
  expect_equal(out$moderatorCoding[[1]]$predictors, "TI6")
  expect_equal(as.numeric(out$moderatorCoding[[1]]$reference), mixed_second)
  expect_equal(out$moderatorCoding[[2]]$predictors, c("TI7", "TI8"))
})

test_that("identical types are the same as a single type", {
  one <- mixed_fit(mod.number = 1:2, mod.type = "cont")
  two <- mixed_fit(mod.number = 1:2, mod.type = c("cont", "cont"))
  expect_equal(two$moderatorCoding, one$moderatorCoding)
  expect_equal(two$argumentList$mod.type, "cont")
  expect_equal(two$data, one$data)
})

test_that("invalid moderator types are reported", {
  expect_error(mixed_fit(mod.number = 1:2, mod.type = c("cat", "cont", "cont")),
    "one type per moderator")
  expect_error(mixed_fit(mod.number = 1:2, mod.type = c("cat", "other")),
    "must be")
})

test_that("a category contrast changes the selected moderator only", {
  out <- mixed_fit(mod.number = 2:1, mod.type = c("cont", "cat"),
    catsToCompare = c(1, 2))
  expect_equal(as.numeric(out$moderatorCoding[[1]]$reference), mixed_second)
  # Categories 1 and 2 share the reference: their dummy has no effect left.
  expect_true(all(drift_effects(out, "TI6")))
  expect_false(any(drift_effects(out, "TI7")))
  expect_true(all(drift_effects(out, "TI8")))
  expect_equal(.ctmaPlotNativeCategoryValues(out, 2L), c(1, 2, 3))
  expect_error(mixed_fit(mod.number = 2:1, mod.type = c("cont", "cat"),
    modsToCompare = 1, catsToCompare = c(1, 2)), "continuous moderator")
  expect_error(mixed_fit(mod.number = 2, mod.type = "cont",
    catsToCompare = c(1, 2)), "only allowed for mod.type")
})

test_that("a contrast between two categorical moderators leaves the other alone", {
  coding <- list(list(predictors = c("TI6", "TI7")), list(predictors = c("TI8", "TI9")))
  expect_equal(.ctmaContrastEffectColumns(coding, 2L, c(1, 2)), "TI8_effect")
  expect_equal(.ctmaContrastEffectColumns(coding, 1:2, c(1, 2)),
    c("TI6_effect", "TI8_effect"))
})

test_that("summary labels name every predictor of a mixed model", {
  coding <- list(
    list(predictors = c("TI6", "TI7"), categories = c(1, 2, 3)),
    list(predictors = "TI8"))
  labels <- c("tip_TI6_V1toV2", "tip_TI7_V1toV2", "tip_TI8_V1toV2")
  expect_equal(.ctmaModeratorEffectLabels(labels, coding, c("Measure", "Control")),
    c("2  (category value) of Measure_on_V1toV2",
      "3  (category value) of Measure_on_V1toV2", "Control_on__V1toV2"))
})

test_that("Stan plots read the selected moderator of a mixed model", {
  fit <- list(
    moderatorCoding = list(
      list(name = "Measure", predictors = c("TI6", "TI7"), categories = c(1, 2, 3)),
      list(name = "Control", predictors = "TI8")),
    studyFitList = list(ctstanmodelbase = list(TIpredNames = paste0("TI", 1:8))),
    modelResults = list(MOD = matrix(0, 3, 1, dimnames = list(c(
      "2  (category value) of Measure_on_V1toV2",
      "3  (category value) of Measure_on_V1toV2", "Control_on__V1toV2"), NULL))))
  expect_equal(.ctmaPlotModeratorType(c("cat", "cont"), 2), "cont")
  expect_error(.ctmaPlotModeratorType(c("cat", "cont"), 3), "mod.number")
  expect_equal(.ctmaPlotPredictorIndex(fit, 1), 6:7)
  expect_equal(.ctmaPlotPredictorIndex(fit, 2), 8L)
  expect_equal(.ctmaPlotStanCategories(fit, 1), c(2, 3))
  expect_equal(.ctmaPlotModeratorRows(fit, 2), "Control_on__V1toV2")
})

test_that("native curves vary the selected moderator and hold the others", {
  seen <- list()
  local_mocked_bindings(.ctBackendPopArrays = function(fit, samples, tipreds) {
    seen[[length(seen) + 1L]] <<- tipreds
    list(pop_DRIFT = array(c(-.4, .1, .1, -.5), c(1L, 2L, 2L)))
  }, .package = "ctsem")
  native <- structure(list(model_spec = list(model = list(TIpredNames = paste0("TI", 1:4))),
    estimate = list(raw = .1, rawposterior = matrix(.1, 1L, 1L))), class = "ctJuliaFit")
  pars <- data.frame(matrix = "DRIFT", param = "V1toV2", TI1_effect = FALSE,
    TI2_effect = TRUE, TI3_effect = TRUE, TI4_effect = TRUE)
  coding <- list(
    list(predictors = c("TI2", "TI3"), categories = c(1, 2, 3), center = c(.2, .3)),
    list(predictors = "TI4"))
  .ctmaPlotNativeConditional(native, pars, 1L, coding, mod.number = 1)(c(1, 3))
  .ctmaPlotNativeConditional(native, pars, 1L, coding, mod.number = 2)(-1)
  expect_equal(unname(seen[[1]][1, ]), c(0, -.2, -.3, 0))
  expect_equal(unname(seen[[2]][1, ]), c(0, -.2, .7, 0))
  expect_equal(unname(seen[[3]][1, ]), c(0, 0, 0, -1))
  expect_error(.ctmaPlotNativeConditional(native, pars, 1L, coding, mod.number = 3),
    "mod.number")
  # Study effects on DRIFT are not covered by the coding.
  pars$TI1_effect <- TRUE
  expect_null(.ctmaPlotNativeConditional(native, pars, 1L, coding, mod.number = 1))
})

test_that("a native categorical fit with a moderator table plots its categories", {
  pars <- data.frame(matrix = rep("DRIFT", 4),
    param = c("V1toV1", "V1toV2", "V2toV1", "V2toV2"), indvarying = FALSE,
    TI1_effect = c(FALSE, TRUE, FALSE, FALSE))
  model <- list(n.latent = 2, pars = pars)
  A <- matrix(c(-.4, .12, -.08, -.6), 2)
  seen <- NULL
  fit <- structure(list(
    studyFitList = structure(list(model_spec = list(model = model),
      ctsemjulia_diagnostics = list(population_matrices = list(DRIFT = A))),
      class = "ctJuliaFit"),
    ctModel = model,
    argumentList = list(scaleTime = 1, activeDirectory = tempdir(), mod.type = "cat",
      mod.number = 1),
    moderatorCoding = list(list(name = "Measure", predictors = "TI1", center = .5,
      scale = 1, categories = c(1, 2))),
    summary = list(mod.effects = matrix(0, 1, 1,
      dimnames = list("2  (category value) of Measure_on_V1toV2", NULL))),
    modelResults = list(MODconditional = function(values) {
      seen <<- values
      lapply(values, function(value) A)
    }),
    studyList = list(list(originalStudyNo = 1, delta_t = 4, sampleSize = 100))),
    class = c("CoTiMAPooledJuliaFit", "CoTiMAFit"))
  local_mocked_bindings(.ctmaPlotSave = function(path) invisible(path),
    .package = "CoTiMA2")
  file <- tempfile(fileext = ".pdf"); grDevices::pdf(file)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)
  suppressMessages(ctmaPlot(fit, plot.type = "drift", activeDirectory = tempdir()))
  # The fitted categories, never the -999 sentinel of the Stan summaries.
  expect_equal(seen, c(1, 2))
})
