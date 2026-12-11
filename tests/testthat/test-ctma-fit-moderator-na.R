## Regression test for the single-moderator NA handling in ctmaFit().
##
## Reported on 2026-12-11 by the end-to-end validation on ryzen1: a pooled fit
## moderated by ONE continuous study-level moderator aborted with
## "Argument der Länge 0" as soon as one study had a missing moderator value.
## CoTiMA drops those studies from the moderator analysis (tmp$casesToDelete),
## but the subsetting lost the matrix dimension because a single-column matrix
## drops to a vector, so the later colnames() call saw dim(currentModerators)
## as NULL. The documented message about a missing moderator value was never
## reached.
##
## The fixture is the shipped six-study example, whose sixth study has no value
## for the second (continuous) moderator. No estimation engine is needed: the
## error occurred while the pooled model was prepared, so fit = FALSE suffices.

test_that("a single moderator with a missing study value keeps its matrix shape", {
  local_mocked_bindings(.ctmaRequireCtsemJuliaLaplace = function() list(available = TRUE))
  e <- new.env()
  utils::data("CoTiMAInitFit_6", package = "CoTiMA2", envir = e)
  init <- e$CoTiMAInitFit_6
  # Precondition of this fixture: the last study has no value for moderator 2.
  expect_true(is.na(init$studyList[[length(init$studyList)]]$moderators[2]))

  out <- suppressMessages(suppressWarnings(ctmaFit(
    ctmaInitFit = init, mod.number = 2L, mod.type = "cont", fit = FALSE,
    backend = "ctsemjulia", activeDirectory = paste0(tempdir(), "/"))))

  # The study without a moderator value is dropped, so the model keeps
  # n.studies - 1 predictors: the remaining study dummies plus one moderator.
  coding <- out$moderatorCoding[[1]]
  expect_identical(coding$study_level, TRUE)
  expect_length(coding$reference, init$n.studies - 1L)
  expect_length(out$ctModel$TIpredNames, init$n.studies - 1L)
  # The moderator is the only predictor that varies the DRIFT, which is what
  # the conditional plotting evaluator keys on.
  pars <- out$ctModel$pars
  effect_cols <- grep("_effect$", names(pars), value = TRUE)
  active <- effect_cols[vapply(pars[pars$matrix == "DRIFT", effect_cols,
    drop = FALSE], function(v) any(v %in% TRUE), logical(1))]
  expect_identical(sub("_effect$", "", active), coding$predictors)
})

test_that("a missing value in the requested moderator is still reported by name", {
  local_mocked_bindings(.ctmaRequireCtsemJuliaLaplace = function() list(available = TRUE))
  e <- new.env()
  utils::data("CoTiMAInitFit_6", package = "CoTiMA2", envir = e)
  init <- e$CoTiMAInitFit_6
  # A missing value that is not in the last study cannot be dropped by the
  # positional rule and must reach the documented error instead of a crash.
  init$studyList[[1]]$moderators[2] <- NA
  expect_error(suppressMessages(suppressWarnings(ctmaFit(
    ctmaInitFit = init, mod.number = 2L, mod.type = "cont", fit = FALSE,
    backend = "ctsemjulia", activeDirectory = paste0(tempdir(), "/")))),
    "does not have a valid value")
})
