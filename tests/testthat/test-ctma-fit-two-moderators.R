## Regression tests for two study-level moderators in one ctmaFit() call.
##
## Reported on 2026-12-28: two continuous moderators stopped with "the condition
## has length > 1", because var() of a two-column matrix is a 2 x 2 matrix. Two
## further faults were hidden behind that error: the moderator values taken from
## ctmaInitFit$studyList were filled by column, which assigned them to the wrong
## study and moderator, and a last study without a moderator value could not be
## dropped. No estimation engine is needed: fit = FALSE.

two_moderator_init <- function(second = c(0.72, 0.70, 0.65, 0.66, 0.71, 0.60)) {
  e <- new.env()
  utils::data("CoTiMAInitFit_6", package = "CoTiMA2", envir = e)
  init <- e$CoTiMAInitFit_6
  first <- c(1, 1, 2, 2, 1, 1)
  for (i in seq_along(init$studyList)) {
    init$studyList[[i]]$moderators <- c(first[i], second[i])
  }
  init
}

two_moderator_fit <- function(init, ...) {
  local_mocked_bindings(
    .ctmaRequireCtsemJuliaLaplace = function() list(available = TRUE),
    .package = "CoTiMA2")
  utils::capture.output(out <- suppressMessages(suppressWarnings(ctmaFit(
    ctmaInitFit = init, fit = FALSE, backend = "ctsemjulia",
    activeDirectory = paste0(tempdir(), "/"), ...))))
  out
}

test_that("two continuous moderators keep their values and studies", {
  out <- two_moderator_fit(two_moderator_init(), mod.number = 1:2,
    mod.type = "cont", mod.names = c("first", "second"))
  coding <- out$moderatorCoding
  expect_length(coding, 2L)
  expect_equal(vapply(coding, `[[`, "", "name"), c("first", "second"))
  expect_equal(unlist(lapply(coding, `[[`, "predictors")), c("TI6", "TI7"))
  expect_true(all(vapply(coding, `[[`, TRUE, "study_level")))
  expect_equal(as.numeric(coding[[1]]$reference), c(1, 1, 2, 2, 1, 1))
  expect_equal(as.numeric(coding[[2]]$reference),
    c(0.72, 0.70, 0.65, 0.66, 0.71, 0.60))

  pars <- out$ctModel$pars
  drift <- pars[pars$matrix == "DRIFT", ]
  expect_true(all(drift$TI6_effect %in% TRUE))
  expect_true(all(drift$TI7_effect %in% TRUE))
})

test_that("two moderators work with random intercepts", {
  out <- two_moderator_fit(two_moderator_init(), mod.number = 1:2,
    mod.type = "cont", indVarying = "MANIFEST", manifestVars = "auto")
  expect_length(out$moderatorCoding, 2L)
})

test_that("the order of mod.number decides the order of the predictors", {
  out <- two_moderator_fit(two_moderator_init(), mod.number = 2:1,
    mod.type = "cont")
  expect_equal(as.numeric(out$moderatorCoding[[1]]$reference),
    c(0.72, 0.70, 0.65, 0.66, 0.71, 0.60))
  expect_equal(as.numeric(out$moderatorCoding[[2]]$reference),
    c(1, 1, 2, 2, 1, 1))
})

test_that("two categorical moderators keep their categories", {
  out <- two_moderator_fit(two_moderator_init(c(1, 2, 3, 1, 2, 3)),
    mod.number = 1:2, mod.type = "cat")
  expect_equal(out$moderatorCoding[[1]]$categories, c(1, 2))
  expect_equal(out$moderatorCoding[[2]]$categories, c(1, 2, 3))
  expect_equal(as.numeric(out$moderatorCoding[[2]]$reference),
    c(1, 2, 3, 1, 2, 3))
})

test_that("one constant moderator among two is reported", {
  expect_error(two_moderator_fit(two_moderator_init(rep(0.7, 6)),
    mod.number = 1:2, mod.type = "cont"), "constant across cases")
})

test_that("a last study without a value is dropped for either order", {
  init <- two_moderator_init(c(0.72, 0.70, 0.65, 0.66, 0.71, NA))
  for (numbers in list(1:2, 2:1)) {
    out <- two_moderator_fit(init, mod.number = numbers, mod.type = "cont")
    reference <- lapply(out$moderatorCoding, function(x) as.numeric(x$reference))
    expect_equal(reference[[which(numbers == 1L)]], c(1, 1, 2, 2, 1))
    expect_equal(reference[[which(numbers == 2L)]],
      c(0.72, 0.70, 0.65, 0.66, 0.71))
    # Four study dummies for the remaining five studies plus two moderators.
    expect_length(out$ctModel$TIpredNames, 6L)
  }
})
