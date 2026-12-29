## ctsem 4.0.0 changed the default of ctModel(tipredDefault = ) from TRUE to
## FALSE (reported on 2026-12-28). ctmaFit() only switches effects off, so
## parameters it does not touch lost the effects of the study
## dummies without any error. No estimation engine is needed: fit = FALSE.

effect_counts <- function(...) {
  local_mocked_bindings(
    .ctmaRequireCtsemJuliaLaplace = function() list(available = TRUE),
    .package = "CoTiMA2")
  e <- new.env()
  utils::data("CoTiMAInitFit_6", package = "CoTiMA2", envir = e)
  utils::capture.output(out <- suppressMessages(suppressWarnings(ctmaFit(
    ctmaInitFit = e$CoTiMAInitFit_6, fit = FALSE,
    activeDirectory = paste0(tempdir(), "/"), ...))))
  pars <- out$ctModel$pars
  pars <- pars[!is.na(pars$param), ]
  effects <- as.matrix(pars[grep("^TI[0-9]+_effect$", names(pars))])
  # Number of TI predictors acting on each free parameter, by matrix.
  split(unname(rowSums(effects == "TRUE")), pars$matrix)
}

test_that("study dummies affect the matrices that vary between studies", {
  counts <- effect_counts()
  expect_equal(counts$DRIFT, rep(0, 4))
  expect_equal(counts$DIFFUSION, rep(5, 3))
  expect_equal(counts$T0VAR, rep(5, 3))
})

test_that("studyVarying = NULL keeps the study effects outside DRIFT", {
  counts <- effect_counts(studyVarying = NULL)
  expect_equal(counts$DRIFT, rep(0, 4))
  expect_equal(counts$DIFFUSION, rep(5, 3))
  expect_equal(counts$T0VAR, rep(5, 3))
})

test_that("study dummies affect the random intercept means", {
  for (type in c("MANIFEST", "CINT")) {
    counts <- effect_counts(randomIntercepts = type)
    expect_equal(counts$T0MEANS, c(0, 0, 5, 5), info = type)
    expect_equal(counts$DRIFT, rep(0, 4), info = type)
    expect_equal(counts$DIFFUSION, rep(5, 3), info = type)
    expect_equal(counts$T0VAR, rep(5, 10), info = type)
  }
})

# The study dummies already explain all differences between clusters there.
test_that("the cluster dummy affects DRIFT only", {
  cluster <- c(1, 1, 2, 2, 1, 1)
  counts <- effect_counts(cluster = cluster)
  expect_equal(counts$DRIFT, rep(1, 4))
  expect_equal(counts$DIFFUSION, rep(5, 3))
  expect_equal(counts$T0VAR, rep(5, 3))

  counts <- effect_counts(cluster = cluster, randomIntercepts = "MANIFEST")
  expect_equal(counts$T0MEANS, c(0, 0, 5, 5))
  expect_equal(counts$DRIFT, rep(1, 4))
  expect_equal(counts$DIFFUSION, rep(5, 3))
  expect_equal(counts$T0VAR, rep(5, 10))
})

test_that("the all-invariant model has no effects of the dummies", {
  counts <- effect_counts(allInvModel = TRUE)
  expect_equal(unlist(counts, use.names = FALSE), rep(0, 10))
  counts <- effect_counts(allInvModel = TRUE, cluster = c(1, 1, 2, 2, 1, 1))
  expect_equal(unlist(counts, use.names = FALSE), rep(0, 10))
})
