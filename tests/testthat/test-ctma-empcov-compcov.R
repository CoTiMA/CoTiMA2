## Tests for ctmaEmpCov(compCov = TRUE), the analytic composite route.
##
## Requested by Christian on 2026-12-15. With compCov = TRUE (default) the
## composites are computed as C = W' S W (unweighted means, weight 1/k), and
## cov2cor() is applied only when the input is a correlation matrix. With
## compCov = FALSE the original route is used: data are synthesised with
## MASS::mvrnorm(empirical = TRUE), averaged and correlated. Because
## empirical = TRUE reproduces the input matrix exactly, both routes agree for
## positive definite correlation input; the analytic route additionally works
## for a matrix that is not positive definite, where mvrnorm() fails.
## No estimation engine is needed.

.empcov17 <- function() {
  m <- matrix(
    c( 1.00, -0.60, -0.36,  0.20,  0.62, -0.47, -0.18,  0.20,
      -0.60,  1.00,  0.55, -0.38, -0.43,  0.52,  0.27, -0.21,
      -0.36,  0.55,  1.00, -0.47, -0.26,  0.37,  0.51, -0.28,
       0.20, -0.38, -0.47,  1.00,  0.15, -0.28, -0.35,  0.56,
       0.62, -0.43, -0.26,  0.15,  1.00, -0.63, -0.30,  0.27,
      -0.47,  0.52,  0.37, -0.28, -0.63,  1.00,  0.55, -0.37,
      -0.18,  0.27,  0.51, -0.35, -0.30,  0.55,  1.00, -0.51,
       0.20, -0.21, -0.28,  0.56,  0.27, -0.37, -0.51,  1.00),
    nrow = 8, ncol = 8)
  rownames(m) <- colnames(m) <-
    c("Workload_1", "Exhaustion_1", "Cynicism_1", "Values_1",
      "Workload_2", "Exhaustion_2", "Cynicism_2", "Values_2")
  m
}

.args17 <- function(...) {
  # plain replacement, not utils::modifyList(), which would merge list arguments
  # such as combineVariables element by element
  overrides <- list(...)
  base <- list(
    targetVariables = c("Workload_1", "Exhaustion_1", "Cynicism_1",
                        "Workload_2", "Exhaustion_2", "Cynicism_2"),
    recodeVariables = c("Workload_1", "Workload_2"),
    combineVariables = list("Workload_1", c("Exhaustion_1", "Cynicism_1"),
                            "Workload_2", c("Exhaustion_2", "Cynicism_2")),
    combineVariablesNames = c("Demands_1", "Burnout_1", "Demands_2", "Burnout_2"),
    n.latent = 2, sampleSize = 440, Tpoints = 2, empcov = .empcov17())
  base[names(overrides)] <- overrides
  base
}

test_that("compCov defaults to TRUE and is validated", {
  expect_identical(formals(ctmaEmpCov)$compCov, TRUE)
  expect_error(do.call(ctmaEmpCov, .args17(compCov = NA)), "compCov")
  expect_error(do.call(ctmaEmpCov, .args17(compCov = "yes")), "compCov")
})

test_that("the analytic route reproduces the synthesis route for correlation input", {
  a <- do.call(ctmaEmpCov, .args17(compCov = TRUE))
  b <- do.call(ctmaEmpCov, .args17(compCov = FALSE))
  expect_equal(a$r, b$r, tolerance = 1e-10)
  expect_equal(a$rNew, b$rNew, tolerance = 1e-10)
  expect_identical(a$pairwiseNNew, b$pairwiseNNew)
  expect_identical(dim(a$r), c(4L, 4L))
  expect_null(dimnames(a$r))
  expect_equal(diag(a$r), rep(1, 4))
})

test_that("the analytic route equals the closed-form composite correlation", {
  R <- .empcov17()[.args17()$targetVariables, .args17()$targetVariables]
  R[c(1, 4), ] <- -R[c(1, 4), ]
  R[, c(1, 4)] <- -R[, c(1, 4)]
  W <- matrix(0, 6, 4)
  W[1, 1] <- 1; W[2:3, 2] <- 1 / 2; W[4, 3] <- 1; W[5:6, 4] <- 1 / 2
  expected <- stats::cov2cor(t(W) %*% R %*% W)
  a <- do.call(ctmaEmpCov, .args17())
  expect_equal(a$r, unname(expected), tolerance = 1e-12)
})

test_that("missingVariables and pairwiseN behave as in the synthesis route", {
  argsMiss <- .args17(missingVariables = c(3, 6), Tpoints = 3)
  a <- do.call(ctmaEmpCov, c(argsMiss, compCov = TRUE))
  b <- do.call(ctmaEmpCov, c(argsMiss, compCov = FALSE))
  expect_equal(a, b, tolerance = 1e-10)
  expect_true(all(is.na(a$r[3, ])) && all(is.na(a$r[, 6])))

  pw <- matrix(440, 8, 8, dimnames = dimnames(.empcov17()))
  pw[1:3, 5:8] <- pw[5:8, 1:3] <- 400
  a <- do.call(ctmaEmpCov, .args17(pairwiseN = pw, compCov = TRUE))
  b <- do.call(ctmaEmpCov, .args17(pairwiseN = pw, compCov = FALSE))
  expect_equal(a, b, tolerance = 1e-10)
})

test_that("numeric positions in combineVariables refer to the selected variables", {
  byName <- do.call(ctmaEmpCov, .args17())
  byPos <- do.call(ctmaEmpCov, .args17(combineVariables = list(1, c(2, 3), 4, c(5, 6))))
  expect_equal(byPos$r, byName$r, tolerance = 1e-12)
  expect_error(do.call(ctmaEmpCov, .args17(combineVariables = list(1, c(2, 9)))),
               "positions outside")
  expect_error(do.call(ctmaEmpCov, .args17(combineVariables = list("Workload_1", "Values_1"))),
               "not among the target")
})

test_that("covariance input returns the covariance matrix of the composites", {
  sds <- c(2, 0.5, 1.5, 3, 1, 0.8, 1.2, 2.5)
  S <- diag(sds) %*% .empcov17() %*% diag(sds)
  dimnames(S) <- dimnames(.empcov17())
  a <- do.call(ctmaEmpCov, .args17(empcov = S, compCov = TRUE))

  Ssel <- S[.args17()$targetVariables, .args17()$targetVariables]
  Ssel[c(1, 4), ] <- -Ssel[c(1, 4), ]
  Ssel[, c(1, 4)] <- -Ssel[, c(1, 4)]
  W <- matrix(0, 6, 4)
  W[1, 1] <- 1; W[2:3, 2] <- 1 / 2; W[4, 3] <- 1; W[5:6, 4] <- 1 / 2
  expected <- t(W) %*% Ssel %*% W
  expect_equal(a$r, unname(expected), tolerance = 1e-12)
  expect_false(isTRUE(all.equal(diag(a$r), rep(1, 4))))

  # its standardisation is what the synthesis route returns (always correlations)
  b <- do.call(ctmaEmpCov, .args17(empcov = S, compCov = FALSE))
  expect_equal(stats::cov2cor(a$r), b$r, tolerance = 1e-10)
})

test_that("without combineVariables a covariance input stays a covariance matrix", {
  sds <- c(2, 0.5, 1.5, 3, 1, 0.8, 1.2, 2.5)
  S <- diag(sds) %*% .empcov17() %*% diag(sds)
  dimnames(S) <- dimnames(.empcov17())
  a <- ctmaEmpCov(targetVariables = colnames(S)[1:4], empcov = S, sampleSize = 100,
                  n.latent = 2, Tpoints = 2)
  expect_equal(a$r, unname(S[1:4, 1:4]), tolerance = 1e-12)
})

test_that("a non positive definite input is handled analytically with a warning", {
  R <- matrix(0.5, 6, 6); diag(R) <- 1
  R[1, 2] <- R[2, 1] <- -0.6; R[1, 3] <- R[3, 1] <- 0.95; R[2, 3] <- R[3, 2] <- 0.9
  dimnames(R) <- rep(list(c("a1", "a2", "a3", "b1", "b2", "b3")), 2)
  expect_lt(min(eigen(R, only.values = TRUE)$values), 0)
  args <- list(targetVariables = colnames(R),
               combineVariables = list(c("a1", "a2", "a3"), c("b1", "b2", "b3")),
               combineVariablesNames = c("A_1", "B_1"),
               n.latent = 1, Tpoints = 2, sampleSize = 50, empcov = R)

  expect_warning(a <- do.call(ctmaEmpCov, args), "not positive definite")
  expect_equal(a$r[1, 2], 0.7833495, tolerance = 1e-6)
  expect_gt(min(eigen(a$r, only.values = TRUE)$values), 0)

  # the original route still fails there, unchanged
  expect_error(do.call(ctmaEmpCov, c(args, compCov = FALSE)))
})

test_that("a positive definite input raises no warning", {
  expect_no_warning(do.call(ctmaEmpCov, .args17()))
})
