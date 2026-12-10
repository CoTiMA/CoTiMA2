# Native ctsem Julia fits keep their joint raw draws in estimate$rawposterior
# and have no stan-shaped slots. These tests exercise the resolver and the
# backend guards without fitting a model.

make_redhet_native_fit <- function(draws = TRUE) {
  engine <- structure(
    list(
      model_spec = list(
        parameter_table = data.frame(
          matrix = c("DRIFT", "DRIFT"),
          row = c(1L, 2L),
          col = c(1L, 2L),
          param = c("V1toV1", "V2toV2"),
          parnumber = c(1L, 2L),
          transform = c("param[1]", "param[2]"),
          stringsAsFactors = FALSE
        ),
        ti_effects = data.frame(),
        TIpredNames = character(),
        laplace = list(levels = list()),
        tipred_data = NULL
      ),
      estimate = list(
        raw = c(0.1, 0.2),
        rawposterior = if (draws) {
          matrix(c(0.1, 0.2), 3L, 2L)
        } else {
          NULL
        }
      )
    ),
    class = c("ctmaCtsemJuliaFit", "ctJuliaFit", "ctFit")
  )
  structure(
    list(
      studyFitList = engine,
      n.latent = 1L,
      studyList = list(list(originalStudyNo = 1)),
      argumentList = list(scaleTime = 1)
    ),
    class = "CoTiMAFit"
  )
}

test_that(".ctmaRedHetFitObject keeps a native fit unchanged", {
  fit <- make_redhet_native_fit()
  expect_identical(
    CoTiMA2:::.ctmaRedHetFitObject(fit),
    fit$studyFitList
  )
})

test_that(".ctmaRedHetDraws resolves native draws", {
  resolved <- CoTiMA2:::.ctmaRedHetDraws(make_redhet_native_fit())
  expect_false(is.null(resolved))
  expect_true(resolved$native)
  expect_equal(dim(resolved$draws), c(3L, 2L))
})

test_that(".ctmaRedHetDraws resolves stan draws", {
  fit <- structure(
    list(studyFitList = list(
      stanfit = list(rawposterior = matrix(1, 4L, 2L))
    )),
    class = "CoTiMAFit"
  )
  resolved <- CoTiMA2:::.ctmaRedHetDraws(fit)
  expect_false(resolved$native)
  expect_equal(dim(resolved$draws), c(4L, 2L))
})

test_that(".ctmaRedHetDraws returns NULL without usable draws", {
  expect_null(CoTiMA2:::.ctmaRedHetDraws(make_redhet_native_fit(draws = FALSE)))
})

test_that(".ctmaRedHetDraws rejects non-finite draws", {
  fit <- make_redhet_native_fit()
  fit$studyFitList$estimate$rawposterior[1L, 1L] <- NA_real_
  expect_null(CoTiMA2:::.ctmaRedHetDraws(fit))
})

test_that(".ctmaRedHetDriftDraws names both draw slots when draws are missing", {
  fit <- make_redhet_native_fit(draws = FALSE)
  expect_error(
    CoTiMA2:::.ctmaRedHetDriftDraws(fit),
    "estimate\\$rawposterior"
  )
})

test_that("native RedHet draws reject study random effects", {
  fit <- make_redhet_native_fit()
  fit$studyFitList$model_spec$laplace$levels <- list(list(re_index = 1L))
  expect_error(
    CoTiMA2:::.ctmaRedHetDriftDraws(fit),
    "study random effects",
    fixed = TRUE
  )
})

test_that("native RedHet draws require one TI profile per study", {
  fit <- make_redhet_native_fit()
  fit$studyFitList$model_spec$TIpredNames <- "TI1"
  fit$studyFitList$model_spec$tipred_data <- matrix(
    c(1, 0), 2L, 1L, dimnames = list(NULL, "TI1")
  )
  expect_error(
    CoTiMA2:::.ctmaRedHetDriftDraws(fit),
    "exactly one TI-predictor profile per study",
    fixed = TRUE
  )
})

# The predicted study effect must drop the study dummies but keep moderators.
# The stan branch adds moderator effects only, so both backends have to agree.
test_that("the predicted profile zeroes study dummies and keeps moderators", {
  profile <- data.frame(TI1 = 1, TI2 = 0, mod = -0.3)
  out <- CoTiMA2:::.ctmaRedHetPredictedProfile(profile, c("TI1", "TI2"))
  expect_equal(out$TI1, 0)
  expect_equal(out$TI2, 0)
  expect_equal(out$mod, -0.3)
  expect_equal(nrow(out), 1L)
})

test_that("the predicted profile is unchanged without study dummies", {
  profile <- data.frame(mod = -0.3, other = 2)
  out <- CoTiMA2:::.ctmaRedHetPredictedProfile(profile, character())
  expect_equal(out, profile)
})

test_that("the predicted profile ignores dummies absent from the profile", {
  profile <- data.frame(mod = 0.5)
  out <- CoTiMA2:::.ctmaRedHetPredictedProfile(profile, c("TI1", "TI2"))
  expect_equal(out, profile)
})
