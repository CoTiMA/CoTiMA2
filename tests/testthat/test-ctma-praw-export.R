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
    missingValues = -99, includeTIPreds = c("age", "sex"), binaries = c(0, 1),
    seed = 3, export = "syn.csv", includeTimePoints = TRUE,
    includeTimeIntervals = TRUE))
  out <- utils::read.csv(file.path(dir, "syn.csv"))
  expect_identical(names(out), c("V1_T0", "V2_T0", "V1_T1", "V2_T1", "age", "sex",
                                 "T0", "T1", "dT1"))
  expect_true(all(out$sex %in% c(0, 1)))
  expect_true(all(out$V2_T0 %in% c(0, 1, NA)))
  expect_false(any(out$V1_T0 %in% d$V1_T0))
  expect_equal(res$exportFile, paste0(dir, "/syn.csv"))
  expect_true(all(out$T0 == 0 | is.na(out$T1)))
  expect_true(all(res$lostN >= 0))
})

test_that("ctmaPRaw exports long data with id and time first", {
  dir <- tempfile("praw"); dir.create(dir)
  make_praw_primary(dir)
  suppressMessages(ctmaPRaw(activeDirectory = dir, primaryRawData = "orig.csv",
    missingValues = -99, includeTIPreds = "age", binaries = c(0, 1), seed = 3,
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
    primaryRawData = "orig.csv", missingValues = -99, binaries = c(0, 1),
    export = "orig.csv")), "must not name the primaryRawData file")
  expect_error(suppressMessages(ctmaPRaw(activeDirectory = dir,
    primaryRawData = "orig.csv", missingValues = -99, binaries = c(0, 1),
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
    primaryRawData = "orig2.rds", missingValues = -99, binaries = c(0, 1),
    includeTIPreds = "time", export = "l.rds", exportFormat = "long")),
    "duplicated column names \\(time\\)")
  expect_error(suppressMessages(ctmaPRaw(activeDirectory = dir,
    primaryRawData = "orig2.rds", missingValues = -99, binaries = c(0, 1),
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
