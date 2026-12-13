make_praw_primary <- function(dir) {
  set.seed(11)
  n <- 200
  S <- matrix(.4, 4, 4); diag(S) <- 1
  Y <- MASS::mvrnorm(n, rep(0, 4), S)
  d <- data.frame(id = 5000 + seq_len(n), V1_T0 = Y[, 1], V2_T0 = rbinom(n, 1, .4),
                  V1_T1 = Y[, 3], V2_T1 = rbinom(n, 1, .5), dT1 = runif(n, 1, 3),
                  age = round(rnorm(n, 40, 10)), sex = rbinom(n, 1, .5))
  d$V1_T1[1:40] <- NA; d$V2_T1[1:40] <- NA
  d$V1_T0[41:70] <- NA; d$V2_T0[41:70] <- NA
  d$age[71:75] <- -99
  utils::write.csv(d, file.path(dir, "orig.csv"), row.names = FALSE)
  d
}

test_that("ctmaPRaw synthesizes from primary raw data and exports wide data", {
  dir <- tempfile("praw"); dir.create(dir)
  d <- make_praw_primary(dir)
  res <- suppressMessages(ctmaPRaw(activeDirectory = dir, primaryRawData = "orig.csv",
    missingIn = -99, includeTIPreds = c("age", "sex"), binaries = c(0, 1),
    seed = 3, export = "syn.csv", includeTimePoints = TRUE,
    includeTimeIntervals = TRUE))
  out <- utils::read.csv(file.path(dir, "syn.csv"))
  expect_identical(names(out), c("V1_T0", "V2_T0", "V1_T1", "V2_T1", "age", "sex",
                                 "T0", "T1", "dT1"))
  expect_true(all(out$sex %in% c(0, 1)))
  expect_true(all(out$V2_T0 %in% c(0, 1, NA)))
  expect_false(any(out$V1_T0[!is.na(out$V1_T0)] %in% d$V1_T0))
  expect_equal(res$exportFile, paste0(dir, "/syn.csv"))
  expect_true(all(out$T0 == 0 | is.na(out$T1)))
  expect_true(all(res$lostN >= 0))
})

test_that("ctmaPRaw exports long data with id and time first", {
  dir <- tempfile("praw"); dir.create(dir)
  make_praw_primary(dir)
  suppressMessages(ctmaPRaw(activeDirectory = dir, primaryRawData = "orig.csv",
    missingIn = -99, includeTIPreds = "age", binaries = c(0, 1), seed = 3,
    export = "syn.rds", exportFormat = "long", includeTimeIntervals = TRUE))
  out <- readRDS(file.path(dir, "syn.rds"))
  expect_identical(names(out), c("id", "time", "dT", "V1", "V2", "age"))
  expect_true(all(!is.na(out$time)))
  expect_true(all(out$dT[!duplicated(out$id)] == 0))
  expect_true(all(out$dT >= 0))
})

test_that("ctmaPRaw export arguments are validated", {
  S <- matrix(.3, 4, 4); diag(S) <- 1
  expect_warning(ctmaPRaw(empCovMat = S, empN = 30, includeTimePoints = TRUE),
                 "can only be added if the synthesized data are exported")
  expect_error(ctmaPRaw(empCovMat = S, empN = 30, export = "x.csv"),
               "No active directory")
  expect_error(ctmaPRaw(empCovMat = S, empN = 30, activeDirectory = tempdir(),
                        export = "x.csv", exportFormat = "long"), "delta_t")
  expect_error(ctmaPRaw(empCovMat = S, empN = 30, includeTIPreds = "age"),
               "primaryRawData")
  dir <- tempfile("praw"); dir.create(dir)
  make_praw_primary(dir)
  expect_error(ctmaPRaw(empCovMat = S, activeDirectory = dir,
                        primaryRawData = "orig.csv"), "cannot be combined")
})

test_that("ctmaPRaw Gaussian results are unchanged by the new arguments", {
  S <- matrix(.3, 4, 4); diag(S) <- 1
  set.seed(5); a <- ctmaPRaw(empCovMat = S, empN = 40)
  set.seed(5); b <- ctmaPRaw(empCovMat = S, empN = 40, activeDirectory = tempdir())
  expect_identical(a, b)
  expect_false(withVisible(ctmaPRaw(empCovMat = S, empN = 40))$visible)
  dir <- tempfile("praw"); dir.create(dir)
  set.seed(5)
  r <- suppressMessages(ctmaPRaw(empCovMat = S, empN = 40, activeDirectory = dir,
    export = "g.dat", delta_t = 2, exportFormat = "long"))
  out <- utils::read.table(file.path(dir, "g.dat"), header = TRUE)
  expect_identical(names(out), c("id", "time", "V1", "V2"))
  expect_equal(sort(unique(out$time)), c(0, 2))
})

test_that("export cannot overwrite the primary raw data file", {
  dir <- tempfile("praw"); dir.create(dir)
  make_praw_primary(dir)
  before <- readLines(file.path(dir, "orig.csv"))
  expect_error(suppressMessages(ctmaPRaw(activeDirectory = dir,
    primaryRawData = "orig.csv", missingIn = -99, binaries = c(0, 1),
    export = "orig.csv")), "must not name the primaryRawData file")
  expect_error(suppressMessages(ctmaPRaw(activeDirectory = dir,
    primaryRawData = "orig.csv", missingIn = -99, binaries = c(0, 1),
    export = "./orig.csv")), "must not name the primaryRawData file")
  expect_identical(readLines(file.path(dir, "orig.csv")), before)
})

test_that("named moment columns keep their variable and wave assignment", {
  set.seed(21)
  n <- 200
  X <- cbind(A_T0 = rnorm(n, 0), A_T1 = rnorm(n, 10), B_T0 = rnorm(n, 20),
             B_T1 = rnorm(n, 30))
  dir <- tempfile("praw"); dir.create(dir)
  suppressMessages(ctmaPRaw(empCovMat = cov(X), empN = n, empMeanVector = colMeans(X),
    activeDirectory = dir, export = "m.rds", exportFormat = "long", delta_t = 2))
  out <- readRDS(file.path(dir, "m.rds"))
  expect_identical(names(out), c("id", "time", "A", "B"))
  m <- aggregate(cbind(A, B) ~ time, out, mean)
  expect_equal(m$A, unname(colMeans(X)[c("A_T0", "A_T1")]), tolerance = 1e-6)
  expect_equal(m$B, unname(colMeans(X)[c("B_T0", "B_T1")]), tolerance = 1e-6)
  suppressMessages(ctmaPRaw(empCovMat = cov(X), empN = n, empMeanVector = colMeans(X),
    activeDirectory = dir, export = "w.rds", delta_t = 2, includeTimeIntervals = TRUE))
  w <- readRDS(file.path(dir, "w.rds"))
  expect_identical(names(w), c("A_T0", "B_T0", "A_T1", "B_T1", "dT1"))
  expect_equal(unname(colMeans(w[, 1:4])),
               unname(colMeans(X)[c("A_T0", "B_T0", "A_T1", "B_T1")]), tolerance = 1e-6)
  Y <- X; colnames(Y) <- c("A_T0", "A_T1", "B_T0", "x")
  expect_error(ctmaPRaw(empCovMat = cov(Y), empN = n, activeDirectory = dir,
    export = "e.rds", delta_t = 2), "all or none")
  expect_error(ctmaPRaw(empCovMat = cov(X), empN = n, activeDirectory = dir,
    export = "e.rds", delta_t = c(1, 2)), "interval")
})

test_that("ambiguous export column names are rejected", {
  dir <- tempfile("praw"); dir.create(dir)
  d <- make_praw_primary(dir)
  d$time <- d$age; d$T1 <- d$sex
  saveRDS(d, file.path(dir, "orig2.rds"))
  expect_error(suppressMessages(ctmaPRaw(activeDirectory = dir,
    primaryRawData = "orig2.rds", missingIn = -99, binaries = c(0, 1),
    includeTIPreds = "time", export = "l.rds", exportFormat = "long")),
    "duplicated column names \\(time\\)")
  expect_error(suppressMessages(ctmaPRaw(activeDirectory = dir,
    primaryRawData = "orig2.rds", missingIn = -99, binaries = c(0, 1),
    includeTIPreds = "T1", export = "w.rds", includeTimePoints = TRUE)),
    "duplicated column names \\(T1\\)")
  expect_false(file.exists(file.path(dir, "l.rds")))
})

test_that("duplicated primary column names are rejected", {
  dir <- tempfile("praw"); dir.create(dir)
  d <- as.data.frame(matrix(rnorm(90), 30, 3))
  names(d) <- c("A_T0", "A_T1", "A_T0")
  saveRDS(d, file.path(dir, "dup.rds"))
  expect_error(ctmaPRaw(activeDirectory = dir, primaryRawData = "dup.rds"),
               "duplicated column names: A_T0")
})

test_that("missingIn and missingOut recode missing values", {
  dir <- tempfile("praw"); dir.create(dir)
  d <- make_praw_primary(dir)
  d$age[76:80] <- -999
  d[is.na(d)] <- -99
  utils::write.csv(d, file.path(dir, "codes.csv"), row.names = FALSE)
  res <- suppressMessages(ctmaPRaw(activeDirectory = dir, primaryRawData = "codes.csv",
    missingIn = c(-99, -999), includeTIPreds = "age", binaries = c(0, 1), seed = 3,
    export = "out.csv", missingOut = -77))
  expect_false(any(res$data$age %in% c(-99, -999), na.rm = TRUE))
  expect_true(all(res$audit$N_original[res$audit$status == "retained"] >= 20))
  out <- utils::read.csv(file.path(dir, "out.csv"))
  expect_false(anyNA(out))
  expect_true(any(out$V1_T1 == -77))
  expect_identical(is.na(as.matrix(res$data)), as.matrix(out) == -77)
  expect_error(ctmaPRaw(activeDirectory = dir, primaryRawData = "codes.csv",
    missingIn = c(-99, -999), binaries = c(0, 1), export = "x.csv",
    missingOut = 1), "also occurs")
  expect_error(ctmaPRaw(empCovMat = diag(2), empN = 30, missingOut = c(-9, -8)),
               "missingOut")
})

test_that("an interval of 0.001 marks a missing time point", {
  dir <- tempfile("praw"); dir.create(dir)
  set.seed(31)
  n <- 120
  S <- matrix(.4, 6, 6); diag(S) <- 1
  Y <- MASS::mvrnorm(n, rep(0, 6), S)
  d <- data.frame(V1_T0 = Y[, 1], V2_T0 = Y[, 2], V1_T1 = Y[, 3], V2_T1 = Y[, 4],
                  V1_T2 = Y[, 5], V2_T2 = Y[, 6], dT1 = 2, dT2 = 3)
  d$dT1[1:30] <- 0.001                    # T1 missing for these cases
  saveRDS(d, file.path(dir, "o.rds"))
  res <- suppressMessages(ctmaPRaw(activeDirectory = dir, primaryRawData = "o.rds",
    seed = 1, export = "w.rds", includeTimeIntervals = TRUE))
  expect_equal(res$N["V1_T1", "V1_T1"], 90)
  w <- readRDS(file.path(dir, "w.rds"))
  expect_false(any(w[, c("dT1", "dT2")] == 0.001, na.rm = TRUE))
  expect_true(all(w$dT1 == 2))             # scheduled grid: T1 is not shifted
  expect_true(all(w$dT2 == 3))
  expect_equal(sum(is.na(w$V1_T1)), 30)
  expect_true(all(!is.na(w$V1_T2)))
  # delta_t = 0.001 for all cases: T2 is exported as missing
  X <- Y; colnames(X) <- names(d)[1:6]
  suppressMessages(ctmaPRaw(empCovMat = cov(X), empN = n, activeDirectory = dir,
    export = "l.rds", exportFormat = "long", delta_t = c(2, 0.001)))
  l <- readRDS(file.path(dir, "l.rds"))
  expect_identical(sort(unique(l$time)), c(0, 2))
})

test_that("integer variables and integer intervals stay integers", {
  dir <- tempfile("praw"); dir.create(dir)
  set.seed(41)
  n <- 300
  S <- matrix(.5, 4, 4); diag(S) <- 1
  Y <- MASS::mvrnorm(n, rep(0, 4), S)
  d <- data.frame(V1_T0 = round(3 + Y[, 1]), V2_T0 = Y[, 2],
                  V1_T1 = round(3 + Y[, 3]), V2_T1 = Y[, 4],
                  dT1 = sample(c(6, 6, 6, 12), n, TRUE),
                  age = round(40 + 10 * rnorm(n)))
  d$V1_T1[1:50] <- NA; d$V2_T1[1:50] <- NA
  saveRDS(d, file.path(dir, "o.rds"))
  expect_message(res <- ctmaPRaw(activeDirectory = dir, primaryRawData = "o.rds",
    includeTIPreds = "age", seed = 2, export = "w.rds", includeTimeIntervals = TRUE),
    "keepIntegerVariables")
  w <- readRDS(file.path(dir, "w.rds"))
  for (v in c("V1_T0", "V1_T1", "age"))
    expect_true(all(w[[v]] == round(w[[v]]), na.rm = TRUE))
  expect_false(all(w$V2_T0 == round(w$V2_T0)))
  expect_true(all(w$dT1 %in% c(6, NA)))
  expect_equal(res$integerTime$used, 6)
  expect_identical(res$integerRounding$column, c("V1_T0", "V1_T1", "age"))
  expect_true(all(abs(res$integerRounding$mean_change) < 1e-8))
  expect_equal(mean(res$data$V1_T0), mean(d$V1_T0), tolerance = 1e-8)
  res2 <- suppressMessages(ctmaPRaw(activeDirectory = dir, primaryRawData = "o.rds",
    includeTIPreds = "age", seed = 2, keepIntegerVariables = FALSE,
    keepIntegerTime = FALSE, delta_t = NULL))
  expect_null(res2$integerRounding)
  expect_false(all(res2$data$age == round(res2$data$age)))
})

test_that("keepRangeOfVariables keeps the observed range and the moments", {
  dir <- tempfile("praw"); dir.create(dir)
  set.seed(51)
  n <- 400
  z <- MASS::mvrnorm(n, rep(0, 4), matrix(.5, 4, 4) + diag(.5, 4))
  d <- data.frame(V1_T0 = pmin(5, pmax(1, round(1.8 + z[, 1]))),
                  V2_T0 = rbinom(n, 1, plogis(z[, 2])),
                  V1_T1 = pmin(5, pmax(1, round(1.8 + z[, 3]))),
                  V2_T1 = rbinom(n, 1, plogis(z[, 4])), dT1 = 1)
  d$V1_T1[1:60] <- NA; d$V2_T1[1:60] <- NA
  saveRDS(d, file.path(dir, "o.rds"))
  res0 <- suppressMessages(ctmaPRaw(activeDirectory = dir, primaryRawData = "o.rds",
    binaries = c(0, 1), seed = 4, keepRangeOfVariables = FALSE,
    keepIntegerVariables = FALSE))
  expect_true(any(res0$data$V1_T0 < 1 | res0$data$V1_T0 > 5, na.rm = TRUE))
  expect_message(res <- ctmaPRaw(activeDirectory = dir, primaryRawData = "o.rds",
    binaries = c(0, 1), seed = 4, keepIntegerVariables = FALSE),
    "keepRangeOfVariables")
  for (v in c("V1_T0", "V1_T1"))
    expect_true(all(res$data[[v]] >= 1 & res$data[[v]] <= 5, na.rm = TRUE))
  expect_true(all(res$rangeAudit$converged))
  expect_true(all(res$rangeAudit$max_covariance_error < 1e-8))
  expect_identical(res$data$V2_T0, res0$data$V2_T0)
  comp <- !is.na(res$data$V1_T1)
  expect_equal(cov(res$data[comp, 1:4]), cov(res0$data[comp, 1:4]), tolerance = 1e-8)
  resI <- suppressMessages(ctmaPRaw(activeDirectory = dir, primaryRawData = "o.rds",
    binaries = c(0, 1), seed = 4))
  expect_true(all(resI$data$V1_T0 %in% 1:5))
})
