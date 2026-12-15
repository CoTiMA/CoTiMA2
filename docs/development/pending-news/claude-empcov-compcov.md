- `ctmaEmpCov()` computes composites analytically by default. The new argument
  `compCov = TRUE` builds the composite covariance matrix as `C = W' S W`, with
  weight `1/k` for each of the `k` variables of a composite (the unweighted
  mean, as before), and standardises it with `cov2cor()` only when the input is
  a correlation matrix (unit diagonal). A covariance input therefore returns the
  covariance matrix of the composite means. No data are synthesised, so the
  result is exact and also available for an input that is not positive
  definite, which is common for correlation matrices based on pairwise
  deletion; a warning then reports the smallest eigenvalue, and a second warning
  is given if the composite matrix is not positive definite either.
  `compCov = FALSE` restores the original procedure unchanged (synthesis with
  `MASS::mvrnorm(empirical = TRUE)`, averaging, correlating), which always
  returns correlations and fails for a non positive definite input.
  `targetVariables`, `recodeVariables`, `missingVariables` and `pairwiseN` are
  handled identically in both routes. Because `empirical = TRUE` reproduces the
  input exactly, both routes return the same matrix for a positive definite
  correlation input (verified on the documentation example, on study 128 of the
  User Guide and in the tests); the analytic route differs only where the old
  one failed (non positive definite input) or where the input is a covariance
  matrix. Reported for a 33 x 33 correlation matrix with six negative
  eigenvalues, whose 6 x 6 composite matrix is positive definite.
- New engine-free test file `tests/testthat/test-ctma-empcov-compcov.R`
  (26 assertions): agreement of both routes, the closed-form composite
  correlation, `missingVariables`/`pairwiseN`, numeric positions, covariance
  input, and the non positive definite case.
