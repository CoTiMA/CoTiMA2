# The joint engine is optional: Rcpp and a C++ toolchain are only needed for a
# positive proposal budget with something to calibrate. There is deliberately no
# silent fallback to another engine, so a missing compiler must fail with an
# actionable message instead of returning uncalibrated data.

joint_fallback_fixture <- function(columns = c("x_T0", "x_T1")) {
  dir <- tempfile("jointfallback"); dir.create(dir)
  set.seed(29); n <- 30L
  d <- data.frame(id = seq_len(n))
  for (v in columns) d[[v]] <- round(stats::rnorm(n), 2)
  saveRDS(d, file.path(dir, "source.rds"))
  dir
}

test_that("nothing to calibrate needs no compiler even with a positive budget", {
  # One wave and one variable produce no calibration edges, so the engine must
  # not be requested at all.
  local_mocked_bindings(
    .ctmaPRawJointEngine = function() stop("engine must not be loaded"),
    .package = "CoTiMA2"
  )
  dir <- joint_fallback_fixture("x_T0")
  ans <- ctmaPRaw(activeDirectory = dir, primaryRawData = "source.rds",
                  method = "joint", seed = 3,
                  synthesisControl = list(proposals = 5000L))
  expect_equal(nrow(ans$data), 30L)
  # Values are permuted across rows by design (no positional link to the source
  # rows); the marginal multiset must be unchanged.
  expect_identical(sort(ans$data$x_T0), sort(readRDS(file.path(dir, "source.rds"))$x_T0))
  # The engine ran no proposals, but the requested budget must stay visible.
  expect_equal(ans$calibration$proposals, 0L)
  expect_equal(ans$calibration$requested, 5000L)
  expect_false(ans$calibration$calibrated)
  expect_equal(ans$calibration$control$proposals, 5000L)
})

test_that("a failing engine stops the synthesis instead of returning raw values", {
  local_mocked_bindings(
    .ctmaPRawJointEngine = function()
      stop("Cannot compile the optional joint-synthesis engine. Check Rcpp and the C++ toolchain: boom", call. = FALSE),
    .package = "CoTiMA2"
  )
  dir <- joint_fallback_fixture()
  expect_error(
    ctmaPRaw(activeDirectory = dir, primaryRawData = "source.rds",
             method = "joint", seed = 3,
             synthesisControl = list(proposals = 500L)),
    "Cannot compile the optional joint-synthesis engine"
  )
  # no export file may be left behind by the aborted run
  expect_false(file.exists(file.path(dir, "synthesized.rds")))
})

test_that("the compiled engine is cached for the session", {
  skip_if_not_installed("Rcpp")
  first <- CoTiMA2:::.ctmaPRawJointEngine()
  second <- CoTiMA2:::.ctmaPRawJointEngine()
  expect_identical(first, second)
  expect_true(exists("engine", CoTiMA2:::.ctmaPRawJointCache, inherits = FALSE))
})
