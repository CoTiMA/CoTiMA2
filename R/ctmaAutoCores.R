# Automatic choice of the number of cores (coresToUse = "auto").
#
# Every workflow resolves coresToUse through .ctmaResolveCores(). For "auto"
# that function asks .ctmaAutoCores() for a value, which works in two stages:
#
# 1. A heuristic that needs no engine run. It is used for every workflow and
#    backend and is the final answer for maximum likelihood, for Stan and for
#    every workflow other than a Bayesian ctmaFit() with the native backend.
# 2. A timed trial for Bayesian ctmaFit() with backend = "ctsemjulia": short
#    NUTS runs with the real model and the real number of chains are timed for
#    a set of candidate core counts, and the smallest count that is within a
#    tolerance of the fastest one is used for the actual fit.
#
# Why a trial only for Bayesian native fits: there the run time is long (hours
# on a cluster node), the engine parallelises both across chains (Julia
# threads) and within a chain (chunks of the likelihood over subjects), and the
# gain from more cores flattens out at a point that depends on the model and
# the data. A trial of a few minutes is cheap in comparison. A maximum
# likelihood fit, in contrast, usually takes about as long as such a trial
# would, so testing would double the cost; the heuristic is used instead.
#
# Overrides (mainly for tests and for experts), all through
# options(CoTiMA2.autoCores = list(...)):
#   trial      function(cores) returning elapsed seconds; replaces the engine
#              trial, so tests run without Julia.
#   candidates integer vector of core counts to try.
#   warmup, draws, seed   size and seed of each trial run (default 10/10/1).
#   tolerance  relative slack when choosing the smallest fast candidate
#              (default 0.1, i.e. within 10 % of the fastest time).
#   unitsPerThread  subjects per thread in the heuristic (default 32).
#   threadsPerChain threads per chain in the heuristic when the number of
#              subjects is unknown (default 4).
#   trialEnabled FALSE skips the trial and keeps the heuristic.

.ctmaIsAutoCores <- function(x) {
  is.character(x) && length(x) == 1L && !is.na(x) && identical(tolower(x), "auto")
}

.ctmaAutoCoresControl <- function() {
  defaults <- list(trial = NULL, candidates = NULL, warmup = 10L, draws = 10L,
    seed = 1L, tolerance = 0.1, unitsPerThread = 32L, threadsPerChain = 4L,
    trialEnabled = TRUE)
  user <- getOption("CoTiMA2.autoCores", list())
  if (!is.list(user)) stop("options(CoTiMA2.autoCores) must be a named list.",
    call. = FALSE)
  unknown <- setdiff(names(user), names(defaults))
  if (length(unknown)) stop("Unknown entries in options(CoTiMA2.autoCores): ",
    paste(unknown, collapse = ", "), ".", call. = FALSE)
  utils::modifyList(defaults, user)
}

# Cores available to this R process. parallelly::availableCores() already
# honours Slurm (SLURM_CPUS_PER_TASK), PBS, cgroups, affinity masks and R CMD
# check limits; parallel::detectCores() would report all cores of the node.
# SLURM_CPUS_PER_TASK is read in addition as an explicit upper bound, so a
# job never uses more than it was granted, and the source is reported.
.ctmaAutoAvailableCores <- function() {
  detected <- .ctmaAvailableCores()
  slurm <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "")))
  if (length(slurm) == 1L && !is.na(slurm) && slurm >= 1L) {
    return(list(cores = min(detected, slurm),
      source = "SLURM_CPUS_PER_TASK"))
  }
  list(cores = detected, source = "parallelly::availableCores()")
}

# Number of subjects in a long data set (NULL if it cannot be determined).
.ctmaAutoCoresUnits <- function(data) {
  if (is.null(data)) return(NULL)
  if (!is.data.frame(data) && !is.matrix(data)) return(NULL)
  cols <- colnames(data)
  if (is.null(cols) || !"id" %in% cols) return(NULL)
  n <- length(unique(data[, "id"]))
  if (!is.finite(n) || n < 1L) NULL else as.integer(n)
}

.ctmaAutoCoresChains <- function(estimation = NULL, chains = NULL,
    sampleControl = NULL) {
  if (is.null(estimation) || !identical(tolower(estimation), "bayes")) return(1L)
  value <- if (!is.null(sampleControl$chains)) sampleControl$chains else chains
  value <- suppressWarnings(as.integer(value)[1L])
  if (length(value) != 1L || is.na(value) || value < 1L) 4L else value
}

# Heuristic without an engine run.
# - Stan/R workers: one worker per chain or parallel task, nothing more,
#   because additional R workers stay idle.
# - Native engine: chains run in parallel as Julia threads, and each chain
#   splits the likelihood into chunks of subjects. Below roughly
#   `unitsPerThread` subjects per chunk the scheduling overhead outweighs the
#   gain, so the threads per chain are floor(subjects / unitsPerThread),
#   at least one. Without a subject count `threadsPerChain` is used.
.ctmaAutoCoresHeuristic <- function(available, backend = "ctsemjulia",
    chains = 1L, n_units = NULL, task_count = NULL,
    control = .ctmaAutoCoresControl()) {
  available <- max(1L, as.integer(available))
  chains <- max(1L, as.integer(chains))
  if (identical(backend, "stan")) {
    tasks <- suppressWarnings(as.integer(task_count)[1L])
    want <- if (length(tasks) == 1L && !is.na(tasks) && tasks > 0L)
      max(chains, tasks) else chains
    return(list(cores = min(available, want), rule = sprintf(
      "one R worker per chain or parallel task (%d)", want)))
  }
  if (!is.null(n_units)) {
    per_chain <- max(1L, as.integer(n_units) %/% as.integer(control$unitsPerThread))
    rule <- sprintf("%d chain(s) x %d thread(s) (%d subjects / %d per thread)",
      chains, per_chain, as.integer(n_units), as.integer(control$unitsPerThread))
  } else {
    per_chain <- max(1L, as.integer(control$threadsPerChain))
    rule <- sprintf("%d chain(s) x %d thread(s) (subject count unknown)",
      chains, per_chain)
  }
  list(cores = min(available, chains * per_chain), rule = rule,
    per_chain = per_chain)
}

# Candidates for the timed trial: multiples of the number of chains
# (chains, 2*chains, 4*chains, ...) up to the available cores, plus the
# available cores themselves. Fewer cores than chains would run chains one
# after another, which is never faster, so such counts are tried only when
# fewer cores than chains are available.
.ctmaAutoCoresCandidates <- function(available, chains = 1L) {
  available <- max(1L, as.integer(available))
  chains <- max(1L, as.integer(chains))
  if (available <= chains) {
    out <- unique(c(2L^(0:floor(log2(available))), available))
  } else {
    out <- chains * 2L^(0:floor(log2(available / chains)))
    out <- c(out[out <= available], available)
  }
  sort(unique(as.integer(out)))
}

# Timed search. `trial(cores)` returns elapsed seconds (or fails). The
# candidates are run from the largest to the smallest: the Julia session is
# started once with the largest thread count, and smaller counts only lower
# the engine's chunk limit, so no restart is needed. The first, untimed run
# pays the compilation cost. The search stops as soon as a candidate is
# slower than the fastest one by more than the tolerance, because fewer cores
# will not be faster. The chosen count is the smallest candidate whose time
# is within the tolerance of the fastest time.
.ctmaAutoCoresSearch <- function(candidates, trial, tolerance = 0.1,
    warm = TRUE, workflow = "CoTiMA", clock = function() proc.time()[["elapsed"]]) {
  candidates <- sort(unique(as.integer(candidates)), decreasing = TRUE)
  results <- data.frame(cores = candidates, seconds = NA_real_,
    status = "not run", stringsAsFactors = FALSE)
  run_one <- function(cores) {
    start <- clock()
    value <- tryCatch(trial(cores), error = function(e) e)
    if (inherits(value, "error")) return(list(seconds = NA_real_,
      status = paste("failed:", conditionMessage(value))))
    seconds <- if (is.numeric(value) && length(value) == 1L && is.finite(value))
      as.numeric(value) else clock() - start
    list(seconds = seconds, status = "timed")
  }
  warmup_seconds <- NA_real_
  if (isTRUE(warm)) {
    .ctmaNote("Note: ", workflow, ": coresToUse = \"auto\" - warm-up run with ",
      candidates[1L], " cores (compilation, not timed for the choice) ...")
    w <- run_one(candidates[1L])
    warmup_seconds <- w$seconds
    if (!identical(w$status, "timed")) {
      results$status[1L] <- w$status
      return(list(results = results, chosen = NA_integer_, best = NA_real_,
        warmup_seconds = warmup_seconds))
    }
  }
  best <- Inf
  for (i in seq_along(candidates)) {
    r <- run_one(candidates[i])
    results$seconds[i] <- r$seconds
    results$status[i] <- r$status
    if (identical(r$status, "timed")) {
      .ctmaNote("Note: ", workflow, ": trial with ", candidates[i], " cores: ",
        sprintf("%.1f", r$seconds), " s.")
      best <- min(best, r$seconds)
      if (r$seconds > best * (1 + tolerance) && i < length(candidates)) {
        results$status[(i + 1L):length(candidates)] <- "skipped (slower trend)"
        break
      }
    }
  }
  timed <- results[results$status == "timed", , drop = FALSE]
  if (!nrow(timed)) return(list(results = results, chosen = NA_integer_,
    best = NA_real_, warmup_seconds = warmup_seconds))
  best <- min(timed$seconds)
  ok <- timed$cores[timed$seconds <= best * (1 + tolerance)]
  results <- results[order(results$cores), , drop = FALSE]
  rownames(results) <- NULL
  list(results = results, chosen = min(ok), best = best,
    warmup_seconds = warmup_seconds)
}

.ctmaCoreSelection <- function(requested, chosen, available, available_source,
    method, rule = NULL, trials = NULL, settings = NULL, backend = NULL) {
  structure(list(
    requested = requested, chosen = as.integer(chosen),
    available = as.integer(available), availableSource = available_source,
    method = method, rule = rule, backend = backend,
    trials = trials, trialSettings = settings
  ), class = "ctmaCoreSelection")
}

#' @export
print.ctmaCoreSelection <- function(x, ...) {
  cat("coresToUse requested: ", format(x$requested), "\n", sep = "")
  cat("cores used:           ", x$chosen, " of ", x$available, " available (",
    x$availableSource, ")\n", sep = "")
  cat("method:               ", x$method,
    if (!is.null(x$rule)) paste0(" - ", x$rule), "\n", sep = "")
  if (!is.null(x$studies)) {
    cat("per study:\n")
    print(x$studies[, c("study", "originalStudyNo", "subjects", "cores")],
      row.names = FALSE)
  }
  if (!is.null(x$trials)) {
    cat("trials:\n")
    print(x$trials, row.names = FALSE)
  }
  invisible(x)
}

# Heuristic stage: called from .ctmaResolveCores() for "auto".
.ctmaAutoCores <- function(backend, workflow = "CoTiMA", chains = 1L,
    n_units = NULL, task_count = NULL, announce = TRUE) {
  control <- .ctmaAutoCoresControl()
  available <- .ctmaAutoAvailableCores()
  h <- .ctmaAutoCoresHeuristic(available$cores, backend = backend,
    chains = chains, n_units = n_units, task_count = task_count,
    control = control)
  if (isTRUE(announce)) .ctmaNote(
    "Note: ", workflow, ": coresToUse = \"auto\" - ", available$cores,
    " cores available (", available$source, "); heuristic: ", h$rule,
    " -> ", h$cores, " core(s).")
  .ctmaCoreSelection("auto", h$cores, available$cores, available$source,
    "heuristic", rule = h$rule, backend = backend)
}

# Trial stage for a Bayesian native ctmaFit(). `selection` is the heuristic
# result from .ctmaResolveCores(); `trial` is a function(cores) that runs the
# shortened fit. Returns an updated ctmaCoreSelection.
.ctmaAutoCoresTrial <- function(selection, trial, chains, workflow = "ctmaFit") {
  control <- .ctmaAutoCoresControl()
  if (!is.null(control$trial)) trial <- control$trial
  if (!isTRUE(control$trialEnabled)) {
    .ctmaNote("Note: ", workflow, ": coresToUse = \"auto\" - trials disabled ",
      "(options(CoTiMA2.autoCores)); using the heuristic choice of ",
      selection$chosen, " of ", selection$available, " cores (",
      selection$rule, ").")
    return(selection)
  }
  candidates <- if (!is.null(control$candidates)) {
    cand <- as.integer(control$candidates)
    cand[!is.na(cand) & cand >= 1L & cand <= selection$available]
  } else .ctmaAutoCoresCandidates(selection$available, chains)
  if (length(candidates) < 2L) {
    .ctmaNote("Note: ", workflow, ": coresToUse = \"auto\" - only ",
      length(candidates), " candidate core count; no trial needed.")
    if (length(candidates) == 1L) selection$chosen <- candidates
    return(selection)
  }
  .ctmaNote("Note: ", workflow, ": coresToUse = \"auto\" - determining the ",
    "number of cores by short timed trials (", control$warmup, " warm-up + ",
    control$draws, " draws, ", chains, " chain(s)) with candidates ",
    paste(sort(candidates), collapse = ", "), " of ", selection$available,
    " available cores.")
  search <- .ctmaAutoCoresSearch(candidates, trial, tolerance = control$tolerance,
    workflow = workflow)
  settings <- list(warmup = control$warmup, draws = control$draws,
    seed = control$seed, chains = chains, tolerance = control$tolerance,
    warmupSeconds = search$warmup_seconds)
  if (is.na(search$chosen)) {
    .ctmaNote("Note: ", workflow, ": coresToUse = \"auto\" - no trial ",
      "succeeded; keeping the heuristic choice of ", selection$chosen,
      " core(s).")
    selection$trials <- search$results
    selection$trialSettings <- settings
    selection$method <- "heuristic (trial failed)"
    return(selection)
  }
  .ctmaNote("Note: ", workflow, ": coresToUse = \"auto\" - using ",
    search$chosen, " of ", selection$available, " available cores (fastest ",
    "trial ", sprintf("%.1f", search$best), " s; smallest count within ",
    round(100 * control$tolerance), " % of it).")
  .ctmaCoreSelection("auto", search$chosen, selection$available,
    selection$availableSource, "trial",
    rule = sprintf("smallest candidate within %d %% of the fastest trial",
      as.integer(round(100 * control$tolerance))),
    trials = search$results, settings = settings, backend = selection$backend)
}

# The shortened native fit used as the trial in ctmaFit().
.ctmaAutoCoresCtsemJuliaTrial <- function(setup, backend_args, inits = NULL,
    priors = FALSE, estimation = "Bayes", control = .ctmaAutoCoresControl()) {
  force(setup); force(backend_args)
  function(cores) {
    args <- backend_args
    sc <- if (is.null(args$sampleControl)) list() else args$sampleControl
    sc$warmup <- as.integer(control$warmup)
    sc$draws <- as.integer(control$draws)
    sc$maxDraws <- as.integer(control$draws)
    sc$seed <- as.integer(control$seed)
    sc$callback <- NULL
    args$sampleControl <- sc
    args$verbose <- 0L
    start <- proc.time()[["elapsed"]]
    utils::capture.output(suppressMessages(suppressWarnings(
      .ctmaFitCtsemJuliaBackend(setup = setup, backend_args = args,
        cores = cores, inits = inits, priors = priors, verbose = 0L,
        estimation = estimation))))
    proc.time()[["elapsed"]] - start
  }
}

# Largest primary-study sample size (NULL if none is known).
.ctmaAutoCoresMaxSample <- function(sampleSizes) {
  n <- suppressWarnings(as.numeric(unlist(sampleSizes)))
  n <- n[is.finite(n) & n > 0]
  if (!length(n)) NULL else as.integer(max(n))
}

# Per-study choice for ctmaInit(). Studies are fitted one after another, so
# each study gets the heuristic choice for its own subject count once its
# raw or pseudo-raw data are known. `n_units` is one subject count per study
# (NA when unknown). Returns the updated selection: `chosen` is the largest
# per-study choice (the width a Julia session needs), `studies` holds one row
# per study. The heuristic per study is the one described above.
.ctmaAutoCoresPerStudy <- function(selection, n_units, study_numbers = NULL,
    backend = "ctsemjulia", chains = 1L, workflow = "ctmaInit",
    announce = TRUE) {
  control <- .ctmaAutoCoresControl()
  n_units <- suppressWarnings(as.integer(unlist(n_units)))
  n_studies <- length(n_units)
  if (is.null(study_numbers)) study_numbers <- seq_len(n_studies)
  study_numbers <- unlist(study_numbers)
  available <- selection$available
  cores <- integer(n_studies)
  rules <- shown <- character(n_studies)
  for (i in seq_len(n_studies)) {
    n_i <- if (is.na(n_units[i]) || n_units[i] < 1L) NULL else n_units[i]
    h <- .ctmaAutoCoresHeuristic(available, backend = backend,
      chains = chains, n_units = n_i, control = control)
    cores[i] <- h$cores
    rules[i] <- h$rule
    shown[i] <- if (is.null(h$per_chain)) {
      paste0(h$cores, " core(s) (", h$rule, ")")
    } else if (h$cores < chains * h$per_chain) {
      sprintf("%d chain(s) x %d thread(s), capped at %d available core(s)",
        as.integer(chains), h$per_chain, h$cores)
    } else {
      sprintf("%d chain(s) x %d thread(s) = %d core(s)",
        as.integer(chains), h$per_chain, h$cores)
    }
  }
  studies <- data.frame(study = seq_len(n_studies),
    originalStudyNo = study_numbers, subjects = n_units, cores = cores,
    rule = rules, stringsAsFactors = FALSE)
  if (isTRUE(announce)) {
    .ctmaNote("Note: ", workflow, ": coresToUse = \"auto\" - ", available,
      " cores available (", selection$availableSource, "); cores chosen per ",
      "study from its subject count (one thread per ",
      as.integer(control$unitsPerThread), " subjects per chain):")
    for (i in seq_len(n_studies)) .ctmaNote("Study ", i,
      " (study no. ", studies$originalStudyNo[i], "): ",
      if (is.na(n_units[i])) "subject count unknown" else
        paste0(n_units[i], " subjects"), " -> ", shown[i], ".")
  }
  selection$chosen <- if (n_studies) max(cores) else selection$chosen
  selection$method <- "heuristic per study"
  selection$rule <- "per study, see $studies"
  selection$studies <- studies
  selection
}

# Evaluate `expr` with options(mc.cores = width): ctsem sizes a Julia session
# it starts as max(getOption("mc.cores"), cores). NULL leaves options alone.
.ctmaWithJuliaWidth <- function(width, expr) {
  if (is.null(width)) return(expr)
  old <- options(mc.cores = as.integer(width))
  on.exit(options(old), add = TRUE)
  expr
}
