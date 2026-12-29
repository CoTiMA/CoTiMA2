# Checkpoints of ctmaFit() and ctmaInit(). No engine is needed: a stand-in for
# ctsem::ctFit() writes and reads the file as ctsem does.

ck_say <- function(expr) {
  out <- character()
  withCallingHandlers(expr, message = function(m) {
    out <<- c(out, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  paste(out, collapse = "")
}

ck_args <- function(shift = 0, inits = NULL) list(
  datalong = data.frame(id = rep(1:2, each = 3), time = rep(0:2, 2),
    V1 = c(.1, .2, .3, .4, .5, .6) + shift),
  model = list(pars = data.frame(matrix = "DRIFT", param = "V1toV1"),
    latentNames = "V1"),
  priors = FALSE, intoverpop = "auto", inits = inits,
  optimcontrol = list(uncertainty = "hessian"))

ck_request <- function(checkpoint = NULL, directory = NULL, ...) {
  request <- .ctmaCheckpointRequest(checkpoint, "ctsemjulia", ...)$request
  request$directory <- directory
  request
}

ck_write <- function(path, iteration = 12L) saveRDS(list(
  format = "ctsem checkpoint", iteration = iteration, objective = -123.45,
  written = as.POSIXct("2026-12-28 15:30:00")), path)

# Behaves like ctFit(): saves its state, or stops where `interrupt` is TRUE.
ck_engine <- function(interrupt = FALSE) function(...) {
  args <- list(...)
  path <- args$optimcontrol[["checkpoint"]]
  resumed <- file.exists(path)
  if (resumed) message("Resuming from the checkpoint at ", path)
  ck_write(path)
  saveRDS(1, paste0(path, ".hessian"))
  if (interrupt) stop("interrupted")
  list(resumed = resumed, args = list(input = args, resolved = args))
}

local_supported <- function(env = parent.frame()) {
  withr::local_options(CoTiMA.verbose = 1, .local_envir = env)
  local_mocked_bindings(.ctmaCheckpointSupported = function() TRUE, .env = env)
}

test_that("ctmaFit() and ctmaInit() have the argument, off for refits", {
  expect_null(formals(ctmaFit)$checkpoint)
  expect_true("checkpoint" %in% names(formals(ctmaFit)))
  expect_true("checkpoint" %in% names(formals(ctmaInit)))
  text <- function(f) gsub("\\s", "", paste(deparse(body(f)), collapse = ""))
  expect_length(gregexpr("checkpoint=FALSE", text(ctmaOptimizeFit))[[1L]], 2L)
  expect_match(text(ctmaOptimizeInit), "checkpoint=FALSE", fixed = TRUE)
})

test_that("an interrupted fit continues, says so, and is cleaned up", {
  local_supported()
  dir <- withr::local_tempdir()
  request <- ck_request(directory = dir, label = "initFit")
  said <- ck_say(expect_error(
    .ctmaCheckpointFit(ck_args(), request, engine = ck_engine(TRUE)), "interrupted"))
  path <- request$files
  expect_match(basename(path), "^checkpoint_initFit_[0-9a-f]{10}[.]rds$")
  expect_match(said, path, fixed = TRUE)
  expect_true(file.exists(path))

  # The same call in a new session finds the file.
  request <- ck_request(directory = dir, label = "initFit")
  said <- ck_say(fit <- .ctmaCheckpointFit(ck_args(), request, engine = ck_engine()))
  expect_true(fit$resumed)
  expect_identical(request$files, path)
  expect_match(said, "Checkpoint found", fixed = TRUE)
  expect_match(said, "2026-12-28 15:30:00", fixed = TRUE)
  expect_match(said, path, fixed = TRUE)
  expect_match(said, "checkpoint = \"new\"", fixed = TRUE)
  expect_no_match(said, "Resuming from")
  # A refit replays the stored arguments and must not start from the file.
  expect_null(fit$args$input$optimcontrol[["checkpoint"]])
  expect_null(fit$args$resolved$optimcontrol[["checkpoint"]])
  expect_identical(fit$args$input$optimcontrol$uncertainty, "hessian")

  expect_true(file.exists(path))
  .ctmaCheckpointDone(request)
  expect_length(list.files(dir, all.files = TRUE, no.. = TRUE), 0L)
})

test_that("other data, start values and labels get their own file", {
  local_supported()
  dir <- withr::local_tempdir()
  file <- function(args, ...) suppressMessages(
    .ctmaCheckpointFile(ck_request(directory = dir, ...), args))
  base <- file(ck_args())
  expect_identical(file(ck_args()), base)
  expect_false(file(ck_args(shift = 1)) == base)
  expect_false(file(ck_args(inits = c(0, 1))) == base)
  # Classes, row names and the number of cores say nothing about the fit.
  args <- ck_args()
  rownames(args$datalong) <- letters[1:6]
  class(args$datalong) <- c("special", "data.frame")
  args$model$helper <- function(x) x
  args$cores <- 8L
  expect_identical(file(args), base)
})

test_that("\"new\" starts afresh and renames the earlier checkpoint", {
  local_supported()
  dir <- withr::local_tempdir()
  suppressMessages(try(.ctmaCheckpointFit(ck_args(), ck_request(directory = dir),
    engine = ck_engine(TRUE)), silent = TRUE))
  request <- ck_request("new", dir)
  said <- ck_say(fit <- .ctmaCheckpointFit(ck_args(), request, engine = ck_engine()))
  expect_false(fit$resumed)
  old <- list.files(dir, "_old-[0-9]{8}-[0-9]{6}[.]rds$", full.names = TRUE)
  expect_length(old, 1L)
  expect_match(said, basename(old), fixed = TRUE)
  .ctmaCheckpointDone(request)
  expect_setequal(list.files(dir), basename(paste0(old, c("", ".hessian", ".info"))))
  # The renamed file can still be used by name.
  fit <- suppressMessages(.ctmaCheckpointFit(ck_args(), ck_request(old),
    engine = ck_engine()))
  expect_true(fit$resumed)
})

test_that("a named file is used as given, kept, and checked against the data", {
  local_supported()
  dir <- withr::local_tempdir()
  path <- file.path(dir, "sub", "my fit.rds")
  request <- ck_request(path)
  suppressMessages(.ctmaCheckpointFit(ck_args(), request, engine = ck_engine()))
  .ctmaCheckpointDone(request)
  expect_true(file.exists(path))
  expect_error(.ctmaCheckpointFile(ck_request(path), ck_args(shift = 1)),
    "other data or another model")
  # Other start values are allowed for a file the user names.
  expect_identical(suppressMessages(.ctmaCheckpointFile(ck_request(path),
    ck_args(inits = 1))), path)
  # Without a description it is used only where it is set in backendArgs, and
  # not silently.
  unlink(paste0(path, ".info"))
  expect_error(.ctmaCheckpointFile(ck_request(path), ck_args()), "cannot be checked")
  inner <- ck_request(backendArgs = list(optimcontrol = list(checkpoint = path)))
  expect_match(ck_say(.ctmaCheckpointFile(inner, ck_args(shift = 1))),
    "could not be checked")
  saveRDS(1, path)
  expect_error(.ctmaCheckpointFile(ck_request(path), ck_args()), "not a checkpoint")
})

test_that("each primary study has its own file", {
  local_supported()
  dir <- withr::local_tempdir()
  auto <- ck_request(directory = dir)
  said <- ck_say(for (s in c(3, 18)) .ctmaCheckpointFile(auto, ck_args(), s))
  expect_match(basename(auto$files), "_study(3|18)_")
  expect_length(gregexpr("## Note", said)[[1L]], 1L)
  expect_match(said, "set.seed()", fixed = TRUE)
  own <- ck_request(file.path(dir, "x.rds"))
  suppressMessages(for (s in c(3, 18)) .ctmaCheckpointFile(own, ck_args(), s))
  expect_identical(basename(own$files), c("x_study3.rds", "x_study18.rds"))
})

test_that("a missing activeDirectory is reported, not fatal", {
  local_supported()
  request <- ck_request(directory = file.path(tempdir(), "does-not-exist"))
  said <- ck_say(path <- .ctmaCheckpointFile(request, ck_args()))
  expect_null(path)
  expect_match(said, "does-not-exist", fixed = TRUE)
  expect_silent(.ctmaCheckpointFile(request, ck_args()))
})

test_that("messages appear only where the user asked for a checkpoint", {
  local_supported()
  ask <- function(checkpoint, backend = "stan", ...) {
    said <- ck_say(r <- .ctmaCheckpointRequest(checkpoint, backend, ...))
    expect_identical(r$request$mode, "off")
    said
  }
  expect_match(ask("x.rds"), "no effect with backend = \"stan\"", fixed = TRUE)
  expect_match(ask("new"), "no effect", fixed = TRUE)
  expect_match(ask("new", "julia"), "no effect", fixed = TRUE)
  expect_identical(ask(NULL), "")
  expect_identical(ask(FALSE), "")
  expect_match(ask("new", "ctsemjulia", optimize = FALSE), "sampling", fixed = TRUE)
  expect_identical(ask(NULL, "ctsemjulia", optimize = FALSE), "")
  expect_match(ask("new", "ctsemjulia", compute = list(tasks = "studies")), "studies")
  expect_identical(ask("new", "ctsemjulia", fit = FALSE), "")
  expect_error(.ctmaCheckpointRequest(TRUE, "ctsemjulia"), "checkpoint must be")
  expect_error(.ctmaCheckpointRequest(c("a", "b"), "ctsemjulia"), "checkpoint must be")
})

test_that("a file set in backendArgs is taken over, not overwritten", {
  local_supported()
  inner <- list(optimcontrol = list(checkpoint = "/tmp/a.rds", checkpoint_every = 5))
  r <- .ctmaCheckpointRequest(NULL, "ctsemjulia", inner)
  expect_identical(r$request$mode, "path")
  expect_identical(r$request$path, "/tmp/a.rds")
  expect_identical(r$backendArgs, list(optimcontrol = list(checkpoint_every = 5)))
  expect_error(.ctmaCheckpointRequest("/tmp/b.rds", "ctsemjulia", inner), "Use only")
  expect_error(.ctmaCheckpointRequest(FALSE, "ctsemjulia", inner), "Use only")
  every <- list(optimcontrol = list(checkpoint_every = 5))
  expect_identical(.ctmaCheckpointRequest(NULL, "ctsemjulia", every)$request$mode, "auto")
})

test_that("only a plain object name labels the file", {
  f <- function(x) .ctmaCheckpointLabel(substitute(x), "fit")
  expect_identical(f(initFit3001to3088), "initFit3001to3088")
  expect_identical(f(a$b), "fit")
  expect_identical(do.call(f, list(1:3)), "fit")
  expect_identical(f(), "fit")
})

test_that("only files written by the fit are removed", {
  local_supported()
  dir <- withr::local_tempdir()
  request <- ck_request(directory = dir)
  suppressMessages(.ctmaCheckpointFit(ck_args(), request, engine = ck_engine()))
  path <- request$files
  written <- basename(tempfile(paste0(basename(path), c(".", ".hessian.")), dir))
  written[!grepl("[a-f][0-9a-f]*$", written)] <- paste0(basename(path), ".1a2b3c4d5e6f")
  own <- c(".backup", ".notes.txt", ".20261228", ".20261228153000", ".old", " copy")
  file.create(file.path(dir, written), paste0(path, own))
  .ctmaCheckpointDone(request)
  expect_setequal(list.files(dir, all.files = TRUE, no.. = TRUE),
    paste0(basename(path), own))
})

test_that("settings that change the likelihood are part of the check", {
  local_supported()
  dir <- withr::local_tempdir()
  with_control <- function(...) {
    args <- ck_args()
    args$optimcontrol <- c(args$optimcontrol, list(...))
    args
  }
  auto <- function(args) suppressMessages(
    .ctmaCheckpointFile(ck_request(directory = dir), args))
  base <- auto(ck_args())
  expect_identical(auto(with_control(maxiter = 5)), base)
  expect_false(auto(with_control(laplace_onestep = TRUE)) == base)

  path <- file.path(dir, "own.rds")
  suppressMessages(.ctmaCheckpointFit(ck_args(), ck_request(path), engine = ck_engine()))
  expect_identical(suppressMessages(
    .ctmaCheckpointFile(ck_request(path), with_control(maxiter = 5))), path)
  expect_error(.ctmaCheckpointFile(ck_request(path), with_control(laplace_onestep = TRUE)),
    "change the likelihood")
  # Descriptions of version 0.22.0 do not hold these settings.
  info <- readRDS(paste0(path, ".info"))
  info$control <- NULL
  saveRDS(info, paste0(path, ".info"))
  expect_identical(suppressMessages(
    .ctmaCheckpointFile(ck_request(path), with_control(laplace_onestep = TRUE))), path)
})
