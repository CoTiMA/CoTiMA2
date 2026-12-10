make_par_map_fit <- function() {
  matsetup <- matrix(
    c(1, 1, 1, 1, 0, 0),
    nrow = 1L,
    dimnames = list(
      "DRIFT",
      c("row", "col", "param", "transform", "indvarying", "tipred")
    )
  )
  data <- list(
    matsetup = matsetup,
    TIPREDEFFECTsetup = matrix(1L, 1L, 1L),
    nparams = 1L,
    nindvarying = 0L,
    nindvaryingoffdiagonals = 0L,
    intoverpop = 1L,
    nsubjects = 5L,
    ntipredeffects = 1L,
    tipredsdata = matrix(c(0, 1), ncol = 1L,
      dimnames = list(NULL, "TI1")),
    choleskymats = 0L
  )
  list(
    ctstanmodelbase = list(
      pars = data.frame(
        matrix = "DRIFT", row = 1L, col = 1L,
        param = "V1toV1", transform = "param", indvarying = FALSE
      ),
      TIpredNames = "TI1"
    ),
    data = data,
    stanfit = list(rawposterior = cbind(
      rawpopmeans = c(1, 2),
      tipredeffectparams = c(1, 1)
    ))
  )
}

test_that("ctmaParMap accepts a direct ctsem fit", {
  map <- ctmaParMap(make_par_map_fit())
  expect_equal(map$rawpopmeans$rawpopmeans_col, 1L)
  expect_equal(map$rawpopmeans$rawposterior_col, 1L)
  expect_equal(map$tipredeffectparams$effect_label, "TI1_TO_V1toV1")
  expect_equal(map$tipredeffectparams$rawposterior_col, 2L)
  expect_identical(attr(map, "ctsem_fit_source"), "ctsem fit")
})

test_that("ctmaReMoments reconstructs studies and uses equal-weight moments", {
  object <- structure(
    list(studyFitList = make_par_map_fit()),
    class = "CoTiMAFit"
  )
  result <- suppressMessages(ctmaReMoments(
    object,
    include_matrices = FALSE,
    include_individual = FALSE
  ))
  expect_s3_class(result, "CoTiMAReMoments")
  expect_s3_class(result, "CoTiMAFit")
  expect_equal(result$transformedStudyDraws[, 1L, 1L], c(1, 2))
  expect_equal(result$transformedStudyDraws[, 1L, 2L], c(2, 3))
  population <- subset(result$distributionParameters,
    distribution_parameter == "mean")
  heterogeneity <- subset(result$distributionParameters,
    distribution_parameter == "between_study_sd")
  expect_equal(population$mean, 2)
  expect_equal(heterogeneity$mean, sqrt(.5))
  expect_equal(summary(result)$numberOfStudies, 2L)
})

test_that("ctmaReMoments supports inverse-variance study weighting", {
  fit <- make_par_map_fit()
  fit$stanfit$rawposterior[, 2L] <- c(0, 2)
  object <- structure(list(studyFitList = fit), class = "CoTiMAFit")
  result <- ctmaReMoments(
    object,
    SEweighting = TRUE,
    include_matrices = FALSE,
    include_individual = FALSE
  )
  expect_identical(result$weighting, "inverse_variance")
  expect_equal(unname(colSums(result$studyWeights)), 1)
  expect_gt(result$studyWeights[1L, 1L], result$studyWeights[2L, 1L])
  expect_lt(result$effectiveNumberOfStudies[1L], 2)
  population <- subset(result$distributionParameters,
    distribution_parameter == "mean")
  expect_equal(population$mean, 1.6)
  expect_identical(result$covarianceWeighting, "equal study weights")
})

test_that("ctmaParMap extracts one pooled fit from a CoTiMA object", {
  object <- structure(
    list(studyFitList = make_par_map_fit()),
    class = "CoTiMAFit"
  )
  map <- ctmaParMap(object)
  expect_equal(map$rawpopmeans$parameter, "V1toV1")
  expect_identical(attr(map, "ctsem_fit_source"), "CoTiMA fit")
})

test_that("ctmaParMap rejects ambiguous separate-study CoTiMA fits", {
  object <- structure(
    list(studyFitList = list(make_par_map_fit(), make_par_map_fit())),
    class = "CoTiMAFit"
  )
  expect_error(
    ctmaParMap(object),
    "contains 2 separately fitted ctsem models",
    fixed = TRUE
  )
})

make_native_par_map_fit <- function() {
  parameter_table <- data.frame(
    matrix = c("PARS", "DRIFT", "DRIFT", "DRIFT", "DRIFT",
      "JAx", "JAx", "JAx", "JAx"),
    row = c(1L, 1L, 1L, 2L, 2L, 1L, 1L, 2L, 2L),
    col = c(1L, 1L, 2L, 1L, 2L, 1L, 2L, 1L, 2L),
    param = c(NA, "V1toV1", "V2toV1", "V1toV2", "V2toV2",
      "V1toV1", "V2toV1", "V1toV2", "V2toV2"),
    parnumber = c(NA, 1L, 2L, 3L, 4L, 1L, 2L, 3L, 4L),
    transform = c(NA, "param[1]", "param[2]", "param[3]", "param[4]",
      "param[1]", "param[2]", "param[3]", "param[4]"),
    stringsAsFactors = FALSE
  )
  structure(
    list(
      model_spec = list(
        parameter_table = parameter_table,
        ti_effects = data.frame(
          coefficient = 5L, parameter = 1L, predictor = 1L
        ),
        TIpredNames = "TI1",
        laplace = list(levels = list())
      ),
      estimate = list(
        raw = as.numeric(1:5),
        rawposterior = matrix(1, 3L, 5L)
      )
    ),
    class = c("ctmaCtsemJuliaFit", "ctJuliaFit", "ctFit")
  )
}

test_that("ctmaParMap maps a native ctsemjulia fit", {
  map <- ctmaParMap(make_native_par_map_fit())
  expect_equal(map$rawpopmeans$rawpopmeans_col, 1:4)
  expect_equal(map$rawpopmeans$rawposterior_col, 1:4)
  expect_equal(map$rawpopmeans$matrix, rep("DRIFT", 4L))
  expect_equal(map$rawpopmeans$row, c(1L, 1L, 2L, 2L))
  expect_equal(map$rawpopmeans$col, c(1L, 2L, 1L, 2L))
  expect_equal(
    map$rawpopmeans$parameter,
    c("V1toV1", "V2toV1", "V1toV2", "V2toV2")
  )
  expect_equal(map$tipredeffectparams$effect_label, "TI1_TO_V1toV1")
  expect_equal(map$tipredeffectparams$rawposterior_col, 5L)
  expect_equal(map$tipredeffectparams$rawpopmeans_col, 1L)
  expect_equal(nrow(map$individually_varying), 0L)
  expect_equal(nrow(map$random_effect_covariance), 0L)
  expect_identical(attr(map, "ctsem_fit_source"), "native ctsemjulia fit")
})

test_that("ctmaParMap resolves a native fit inside a CoTiMA object", {
  object <- structure(
    list(studyFitList = make_native_par_map_fit()),
    class = "CoTiMAFit"
  )
  map <- ctmaParMap(object)
  expect_equal(nrow(map$rawpopmeans), 4L)
  expect_identical(
    attr(map, "ctsem_fit_source"),
    "native ctsemjulia CoTiMA fit"
  )
})

test_that("ctmaParMap rejects native fits with study random effects", {
  fit <- make_native_par_map_fit()
  fit$model_spec$laplace$levels <- list(list(re_index = 1L))
  expect_error(ctmaParMap(fit), "study random effects", fixed = TRUE)
})

test_that("ctmaParMap checks the native posterior width", {
  fit <- make_native_par_map_fit()
  fit$estimate$rawposterior <- matrix(1, 3L, 4L)
  expect_error(ctmaParMap(fit), "implies 5", fixed = TRUE)
})

test_that("ctmaParMap names the supported backends for unknown input", {
  expect_error(ctmaParMap(list(a = 1)), "native ctsemjulia", fixed = TRUE)
})
