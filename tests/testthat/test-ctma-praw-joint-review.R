# Review of the joint synthesis engine (R/ctmaPRawJoint.R and
# inst/cpp/ctmaPRawJoint.cpp): masks, marginals, preserved tuples, RNG and
# resource limits. These assertions pin behaviour that the review verified by
# hand, including the cases the older joint tests do not cover.

joint_review_fixture <- function() {
  set.seed(13); n <- 60L
  state0 <- sample(c(-1, .5, 2), n, TRUE)
  state1 <- ifelse(stats::runif(n) < .75, state0, sample(c(-1, .5, 2), n, TRUE))
  x0 <- round(stats::rnorm(n), 2); x1 <- round(stats::rnorm(n), 2)
  d <- data.frame(x_T0 = x0, state_T0 = state0, flag_T0 = as.numeric(state0 == 2),
                  x_T1 = x1, state_T1 = state1, flag_T1 = as.numeric(state1 == 2),
                  age = round(stats::rnorm(n, 40, 8)), gender = rep(0:1, length.out = n))
  d[1:3, c("x_T0", "state_T0", "flag_T0")] <- NA
  d[4:7, c("x_T1", "state_T1", "flag_T1")] <- NA
  d[8, "age"] <- NA
  dir <- tempfile("jointreview"); dir.create(dir)
  saveRDS(d, file.path(dir, "source.rds"))
  list(data = d, dir = dir)
}

joint_review_args <- function(f, ...) {
  args <- list(primaryRawData = "source.rds", activeDirectory = f$dir,
               method = "joint", binaries = c(0, 0, 1), includeTIPreds = "age",
               categorical = list(state = c(-1, .5, 2)), seed = 17)
  extra <- list(...)
  args[names(extra)] <- extra
  args
}

test_that("joint synthesis preserves masks, marginals and pairwise N", {
  skip_if_not_installed("Rcpp")
  f <- joint_review_fixture()
  ans <- do.call(ctmaPRaw, joint_review_args(f, synthesisControl = list(proposals = 5000L)))
  original <- as.matrix(f$data[, names(ans$data)]); storage.mode(original) <- "double"
  expect_equal(nrow(ans$data), nrow(f$data))
  expect_identical(ans$N, crossprod(1 * !is.na(original)))
  expect_identical(ans$N, ans$original_N)
  expect_identical(sort(apply(is.na(original), 1L, paste0, collapse = "")),
                   sort(apply(is.na(ans$data), 1L, paste0, collapse = "")))
  for (j in seq_len(ncol(original)))
    expect_identical(sort(original[, j], na.last = TRUE),
                     sort(ans$data[[j]], na.last = TRUE))
  expect_true(ans$calibration$final_loss <= ans$calibration$initial_loss + 1e-8)
  again <- do.call(ctmaPRaw, joint_review_args(f, synthesisControl = list(proposals = 5000L)))
  expect_identical(ans$data, again$data)
})

test_that("preserveJoint keeps the joint tuple of every wave separately", {
  skip_if_not_installed("Rcpp")
  f <- joint_review_fixture()
  ans <- do.call(ctmaPRaw, joint_review_args(f,
    constraints = list(preserveJoint = list(c("state", "x"))),
    synthesisControl = list(proposals = 5000L)))
  # preserveJoint names base variables, so the check is reported per wave.
  expect_equal(nrow(ans$constraintChecks), 2L)
  expect_setequal(ans$constraintChecks$wave, 0:1)
  expect_true(all(ans$constraintChecks$valid))
  for (w in 0:1) {
    columns <- paste0(c("state_T", "x_T"), w)
    before <- paste(f$data[[columns[1L]]], f$data[[columns[2L]]])
    after <- paste(ans$data[[columns[1L]]], ans$data[[columns[2L]]])
    expect_identical(sort(before), sort(after))
  }
})

test_that("a preserveJoint group cannot mix time-varying and TI variables", {
  f <- joint_review_fixture()
  expect_error(do.call(ctmaPRaw, joint_review_args(f,
    constraints = list(preserveJoint = list(c("age", "state"))))),
    "cannot mix")
})

test_that("joint and legacy keep the same columns when no TI predictor is named", {
  skip_if_not_installed("Rcpp")
  f <- joint_review_fixture()
  args <- joint_review_args(f); args$includeTIPreds <- NULL
  joint <- do.call(ctmaPRaw, args)
  legacy <- ctmaPRaw(activeDirectory = f$dir, primaryRawData = "source.rds",
                     binaries = c(0, 0, 1), seed = 17)
  expect_identical(names(joint$data), names(legacy$data))
  expect_false("age" %in% names(joint$data))
  named <- do.call(ctmaPRaw, joint_review_args(f))
  expect_true("age" %in% names(named$data))
})

test_that("joint resource limits fail explicitly", {
  skip_if_not_installed("Rcpp")
  f <- joint_review_fixture()
  expect_error(do.call(ctmaPRaw, joint_review_args(f,
    synthesisControl = list(maxTargets = 1L))), "maxTargets")
  expect_error(do.call(ctmaPRaw, joint_review_args(f,
    synthesisControl = list(maxFeatures = 1L))), "maxFeatures")
})
