# coresToUse = "auto" (R/ctmaAutoCores.R). No engine is needed: the trial is
# replaced through options(CoTiMA2.autoCores = list(trial = ...)) or passed
# directly to the search.

test_that("auto is recognised case-insensitively and only as one string", {
  expect_true(.ctmaIsAutoCores("auto"))
  expect_true(.ctmaIsAutoCores("AUTO"))
  expect_false(.ctmaIsAutoCores(c("auto", "auto")))
  expect_false(.ctmaIsAutoCores(4L))
  expect_false(.ctmaIsAutoCores(NA_character_))
  # other strings are still rejected by the integer check
  expect_error(.ctmaResolveCores("2", announce = FALSE), "one integer")
})

test_that("available cores honour SLURM_CPUS_PER_TASK as an upper bound", {
  local_mocked_bindings(.ctmaAvailableCores = function(...) 128L)
  withr::local_envvar(SLURM_CPUS_PER_TASK = "64")
  a <- .ctmaAutoAvailableCores()
  expect_identical(a$cores, 64L)
  expect_identical(a$source, "SLURM_CPUS_PER_TASK")
  withr::local_envvar(SLURM_CPUS_PER_TASK = NA)
  a <- .ctmaAutoAvailableCores()
  expect_identical(a$cores, 128L)
  expect_identical(a$source, "parallelly::availableCores()")
})

test_that("candidates are multiples of the chains plus all available cores", {
  expect_identical(.ctmaAutoCoresCandidates(128L, 4L),
    c(4L, 8L, 16L, 32L, 64L, 128L))
  expect_identical(.ctmaAutoCoresCandidates(10L, 4L), c(4L, 8L, 10L))
  expect_identical(.ctmaAutoCoresCandidates(3L, 4L), c(1L, 2L, 3L))
  expect_identical(.ctmaAutoCoresCandidates(6L, 1L), c(1L, 2L, 4L, 6L))
  expect_identical(.ctmaAutoCoresCandidates(1L, 4L), 1L)
})

test_that("the heuristic follows subjects per thread, chains and Stan tasks", {
  ctl <- .ctmaAutoCoresControl()
  h <- .ctmaAutoCoresHeuristic(128L, "ctsemjulia", chains = 4L, n_units = 320L,
    control = ctl)
  expect_identical(h$cores, 40L)              # 4 chains x 10 threads
  h <- .ctmaAutoCoresHeuristic(16L, "ctsemjulia", chains = 4L, n_units = 320L,
    control = ctl)
  expect_identical(h$cores, 16L)              # capped by availability
  h <- .ctmaAutoCoresHeuristic(128L, "ctsemjulia", chains = 1L, n_units = 20L,
    control = ctl)
  expect_identical(h$cores, 1L)               # at least one thread per chain
  h <- .ctmaAutoCoresHeuristic(128L, "ctsemjulia", chains = 2L, control = ctl)
  expect_identical(h$cores, 8L)               # unknown subjects: 4 per chain
  h <- .ctmaAutoCoresHeuristic(128L, "stan", chains = 1L, task_count = 6L)
  expect_identical(h$cores, 6L)
  h <- .ctmaAutoCoresHeuristic(3L, "stan", chains = 4L)
  expect_identical(h$cores, 3L)
})

test_that("chains come from sampleControl, then chains, then the default 4", {
  expect_identical(.ctmaAutoCoresChains("ML", 8L), 1L)
  expect_identical(.ctmaAutoCoresChains("Bayes", NULL), 4L)
  expect_identical(.ctmaAutoCoresChains("bayes", 2L), 2L)
  expect_identical(.ctmaAutoCoresChains("Bayes", 2L, list(chains = 6L)), 6L)
})

test_that("subjects are counted from the id column", {
  d <- data.frame(id = rep(1:7, each = 3), x = 1)
  expect_identical(.ctmaAutoCoresUnits(d), 7L)
  expect_null(.ctmaAutoCoresUnits(data.frame(x = 1)))
  expect_null(.ctmaAutoCoresUnits(NULL))
  expect_identical(.ctmaAutoCoresMaxSample(list(100, NA, 250)), 250L)
  expect_null(.ctmaAutoCoresMaxSample(NULL))
})

test_that(".ctmaResolveCores resolves auto and records the selection", {
  local_mocked_bindings(.ctmaAvailableCores = function(...) 16L)
  withr::local_envvar(SLURM_CPUS_PER_TASK = NA)
  r <- .ctmaResolveCores("auto", backend = "ctsemjulia", announce = FALSE,
    estimation = "Bayes", chains = 4L, n_units = 64L)
  expect_identical(r$requested, "auto")
  expect_identical(r$resolved, 8L)            # 4 chains x 2 threads
  expect_s3_class(r$selection, "ctmaCoreSelection")
  expect_identical(r$selection$method, "heuristic")
  expect_identical(r$selection$available, 16L)
  # numeric requests are unchanged and are recorded as fixed
  r <- .ctmaResolveCores(3L, backend = "ctsemjulia", announce = FALSE)
  expect_identical(r$resolved, 3L)
  expect_identical(r$selection$method, "fixed")
  # the safe Stan worker limit also applies to auto
  local_mocked_bindings(.ctmaAvailableCores = function(...) 100L)
  r <- .ctmaResolveCores("auto", backend = "stan", task_count = 80L,
    announce = FALSE)
  expect_identical(r$resolved, 32L)
})

test_that("the search picks the smallest count within the tolerance", {
  times <- c(`4` = 100, `8` = 55, `16` = 31, `32` = 30, `64` = 29.5)
  calls <- integer()
  trial <- function(cores) { calls <<- c(calls, cores); times[[as.character(cores)]] }
  res <- suppressMessages(.ctmaAutoCoresSearch(c(4L, 8L, 16L, 32L, 64L),
    trial, tolerance = 0.1))
  expect_identical(res$chosen, 16L)
  # warm-up at the largest count first, then from the largest down; the
  # search stops at 8 cores, which is outside the tolerance, so 4 is skipped
  expect_identical(calls, c(64L, 64L, 32L, 16L, 8L))
  expect_identical(res$results$cores, c(4L, 8L, 16L, 32L, 64L))
  expect_identical(res$results$status[1L], "skipped (slower trend)")
  expect_equal(res$results$seconds[res$results$cores == 16L], 31)
})

test_that("failed trials are recorded and do not stop the search", {
  trial <- function(cores) if (cores == 8L) stop("boom") else 10 / cores
  res <- suppressMessages(.ctmaAutoCoresSearch(c(4L, 8L, 16L), trial))
  expect_identical(res$chosen, 16L)
  expect_match(res$results$status[res$results$cores == 8L], "failed: boom")
  # a failing warm-up ends the search without a choice
  res <- suppressMessages(.ctmaAutoCoresSearch(c(4L, 8L),
    function(cores) stop("no engine")))
  expect_true(is.na(res$chosen))
})

test_that("the trial stage uses the option override and reports to the console", {
  local_mocked_bindings(.ctmaAvailableCores = function(...) 32L)
  withr::local_envvar(SLURM_CPUS_PER_TASK = NA)
  withr::local_options(CoTiMA2.autoCores = list(
    trial = function(cores) c(`4` = 40, `8` = 20, `16` = 12, `32` = 11.5)[[as.character(cores)]]))
  sel <- .ctmaAutoCores("ctsemjulia", workflow = "ctmaFit", chains = 4L,
    announce = FALSE)
  msgs <- testthat::capture_messages(
    out <- .ctmaAutoCoresTrial(sel, trial = function(cores) stop("not used"),
      chains = 4L, workflow = "ctmaFit"))
  # messages are wrapped at 81 characters, so compare without line breaks
  text <- gsub("\\s+", " ", paste(msgs, collapse = " "))
  expect_match(text, "determining the number of cores by short timed trials",
    fixed = TRUE)
  expect_match(text, "trial with 16 cores: 12.0 s", fixed = TRUE)
  expect_match(text, "using 16 of 32 available cores", fixed = TRUE)
  expect_s3_class(out, "ctmaCoreSelection")
  expect_identical(out$requested, "auto")
  expect_identical(out$chosen, 16L)
  expect_identical(out$available, 32L)
  expect_identical(out$method, "trial")
  expect_true(is.data.frame(out$trials))
  expect_identical(out$trials$cores, c(4L, 8L, 16L, 32L))
  expect_identical(out$trialSettings$chains, 4L)
  expect_output(print(out), "cores used:           16 of 32")
})

test_that("trials can be switched off and fall back to the heuristic", {
  local_mocked_bindings(.ctmaAvailableCores = function(...) 32L)
  withr::local_envvar(SLURM_CPUS_PER_TASK = NA)
  withr::local_options(CoTiMA2.autoCores = list(trialEnabled = FALSE))
  sel <- .ctmaAutoCores("ctsemjulia", chains = 4L, announce = FALSE)
  out <- suppressMessages(.ctmaAutoCoresTrial(sel,
    trial = function(cores) stop("must not run"), chains = 4L))
  expect_identical(out$method, "heuristic")
  expect_identical(out$chosen, 16L)
  withr::local_options(CoTiMA2.autoCores = list(trial = function(cores) stop("x")))
  out <- suppressMessages(.ctmaAutoCoresTrial(sel,
    trial = function(cores) stop("x"), chains = 4L))
  expect_identical(out$method, "heuristic (trial failed)")
  expect_identical(out$chosen, 16L)
  expect_error(withr::with_options(list(CoTiMA2.autoCores = list(bogus = 1)),
    .ctmaAutoCoresControl()), "Unknown entries")
})

test_that("ctmaFit(model = ...) runs the trial for a Bayesian native fit", {
  local_mocked_bindings(.ctmaAvailableCores = function(...) 8L)
  withr::local_envvar(SLURM_CPUS_PER_TASK = NA)
  seen <- integer()
  local_mocked_bindings(
    .ctmaVersionNote = function(...) invisible(NULL),
    .ctmaFitCtsemJuliaBackend = function(setup, args, cores, ...) {
      seen <<- c(seen, cores); list(cores = cores)
    })
  withr::local_options(CoTiMA2.autoCores = list(
    trial = function(cores) c(`2` = 9, `4` = 5, `8` = 4.8)[[as.character(cores)]]))
  model <- list(data = data.frame(id = rep(1:50, each = 2), Y1 = 0, time = 0),
    ctModel = list(pars = data.frame(matrix = "DRIFT")))
  fit <- suppressMessages(.ctmaFitExistingModel(model, quote(ctmaFit()),
    "ctsemjulia", list(), optimize = FALSE, priors = TRUE, fit = TRUE,
    cores = "auto", chains = 2L, iter = NULL, inits = NULL, verbose = 0))
  expect_identical(seen, 4L)                  # only the real fit reaches it
  expect_identical(fit$coreSelection$chosen, 4L)
  expect_identical(fit$coreSelection$method, "trial")
  expect_identical(fit$coreSelection$trials$cores, c(2L, 4L, 8L))
})

test_that("ctmaInit's per-study choice follows each study's subject count", {
  base <- .ctmaCoreSelection("auto", 16L, 128L, "SLURM_CPUS_PER_TASK",
    "heuristic", rule = "provisional", backend = "ctsemjulia")
  msgs <- character()
  sel <- withCallingHandlers(
    .ctmaAutoCoresPerStudy(base, c(148L, NA, 127810L),
      study_numbers = c("1", "4", "313"), backend = "ctsemjulia", chains = 4L),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage")
    })
  expect_s3_class(sel, "ctmaCoreSelection")
  expect_identical(sel$studies$cores, c(16L, 16L, 128L))
  expect_identical(sel$studies$subjects, c(148L, NA, 127810L))
  expect_identical(sel$studies$originalStudyNo, c("1", "4", "313"))
  expect_identical(sel$chosen, 128L)
  expect_identical(sel$method, "heuristic per study")
  # the previous fields stay in place
  expect_identical(sel$requested, "auto")
  expect_identical(sel$available, 128L)
  out <- gsub("\\s+", " ", paste(msgs, collapse = " "))
  expect_match(out, "Study 1 (study no. 1): 148 subjects -> 4 chain(s) x 4 thread(s) = 16 core(s)", fixed = TRUE)
  expect_match(out, "Study 2 (study no. 4): subject count unknown -> 4 chain(s) x 4 thread(s) = 16 core(s)", fixed = TRUE)
  expect_match(out, "Study 3 (study no. 313): 127810 subjects -> 4 chain(s) x 3994 thread(s), capped at 128 available core(s)", fixed = TRUE)
  expect_output(print(sel), "per study")
})

test_that("ctmaInit(coresToUse = 'auto') chooses cores per study after reading raw data", {
  e <- new.env(); utils::data("CoTiMAstudyList_3", package = "CoTiMA2", envir = e)
  ps <- e$CoTiMAstudyList_3
  dir <- withr::local_tempdir()
  # study 2 (study no. 4) becomes a raw-data study without a sample size
  set.seed(1)
  raw <- cbind(matrix(round(stats::rnorm(200 * 4), 3), 200, 4), 3)
  f <- file.path(dir, "raw4.dat")
  utils::write.table(raw, f, row.names = FALSE, col.names = FALSE, sep = " ")
  ps$sampleSizes[[2]] <- NA
  ps$rawData[[2]]$fileName <- f
  ps$rawData[[2]]$studyNumbers <- 4
  seen <- NULL
  local_mocked_bindings(
    .ctmaAutoAvailableCores = function() list(cores = 128L, source = "SLURM_CPUS_PER_TASK"),
    .ctmaRequireCtsemJuliaLaplace = function() list(available = TRUE),
    # record the first study fit and stop before the engine would run
    .ctmaInitCtsemJuliaStudyFit = function(..., cores) {
      seen <<- list(cores = cores, width = getOption("mc.cores"))
      stop("recorded")
    })
  withr::local_options(mc.cores = NULL)
  run <- function(cores) {
    msgs <- character()
    err <- tryCatch(withCallingHandlers(
      suppressWarnings(ctmaInit(primaryStudies = ps, n.latent = 2,
        coresToUse = cores, backend = "ctsemjulia", optimize = FALSE,
        priors = TRUE, chains = 4, activeDirectory = paste0(dir, "/"),
        silentOverwrite = TRUE)),
      message = function(m) {
        msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage")
      }), error = function(e) conditionMessage(e))
    list(error = err, out = gsub("\\s+", " ", paste(msgs, collapse = " ")))
  }

  r <- run("auto")
  expect_identical(r$error, "recorded")
  expect_match(r$out, "128 cores available (SLURM_CPUS_PER_TASK); cores chosen per study", fixed = TRUE)
  expect_match(r$out, "Study 1 (study no. 1): 148 subjects -> 4 chain(s) x 4 thread(s) = 16 core(s)", fixed = TRUE)
  # the raw-data study is counted from its data, not from the prep file
  expect_match(r$out, "Study 2 (study no. 4): 200 subjects -> 4 chain(s) x 6 thread(s) = 24 core(s)", fixed = TRUE)
  expect_match(r$out, "Study 3 (study no. 313): 335 subjects -> 4 chain(s) x 10 thread(s) = 40 core(s)", fixed = TRUE)
  expect_false(grepl("subject count unknown", r$out, fixed = TRUE))
  # study 1 is fitted with its own choice in a Julia session sized for all
  expect_identical(seen$cores, 16L)
  expect_identical(seen$width, 40L)
  expect_null(getOption("mc.cores"))

  # numeric coresToUse is unchanged and leaves the session width alone
  seen <- NULL
  r <- run(2)
  expect_identical(r$error, "recorded")
  expect_identical(seen$cores, 2L)
  expect_null(seen$width)
  expect_false(grepl("cores chosen per study", r$out, fixed = TRUE))
})
