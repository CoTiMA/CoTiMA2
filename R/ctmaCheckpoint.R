# Checkpoints of long native fits.
#
# ctsem's julia optimiser can save its current point while it runs and start
# again from it (optimcontrol$checkpoint). CoTiMA2 adds what a user of
# ctmaFit() and ctmaInit() needs around that: a file name that the same call
# finds again, one file per primary study, a check that a file belongs to the
# data and model at hand (ctsem compares parameter names only), messages, and
# removal once the fit is complete.
#
# A request is an environment, because the files it used are collected in the
# estimation routine and removed at the end of ctmaFit() or ctmaInit().
# `mode` is "auto" (checkpoint = NULL), "new", "path" or "off".

.ctmaCheckpointSupported <- function() {
  is.function(get0(".ctJuliaCheckpoint", envir = asNamespace("ctsem"),
    inherits = FALSE))
}

# The name of an argument's value for the file name: only a plain object name
# is usable; an expression or a value passed by do.call() is not.
.ctmaCheckpointLabel <- function(expression, fallback) {
  if (!is.symbol(expression) || !nzchar(as.character(expression))) return(fallback)
  label <- gsub("[^A-Za-z0-9._-]+", "-", as.character(expression))
  if (nzchar(label)) label else fallback
}

# Validate the argument, take over a file set in backendArgs$optimcontrol, and
# say so where a requested checkpoint has no effect. Returns the request and
# backendArgs without the file, so that it is never stored with the results
# and picked up by a later analysis.
.ctmaCheckpointRequest <- function(checkpoint, backend, backendArgs = list(),
    optimize = TRUE, fit = TRUE, compute = NULL, label = "fit") {
  valid <- is.null(checkpoint) || identical(checkpoint, FALSE) ||
    (is.character(checkpoint) && length(checkpoint) == 1L &&
       !is.na(checkpoint) && nzchar(checkpoint))
  if (!valid) stop("checkpoint must be NULL (automatic), \"new\", a file path, ",
    "or FALSE.", call. = FALSE)
  native <- identical(tolower(as.character(backend)[1L]), "ctsemjulia")
  # `[[`: `$checkpoint` would also match `checkpoint_every`.
  inner <- if (native && is.list(backendArgs) &&
      is.list(backendArgs[["optimcontrol"]]))
    backendArgs[["optimcontrol"]][["checkpoint"]]
  if (!is.null(inner)) {
    if (!is.null(checkpoint) && !identical(checkpoint, inner)) stop(
      "A checkpoint file is set in backendArgs$optimcontrol$checkpoint and the ",
      "argument checkpoint asks for something else. Use only the argument ",
      "checkpoint.", call. = FALSE)
    if (!is.character(inner) || length(inner) != 1L || is.na(inner) || !nzchar(inner))
      stop("backendArgs$optimcontrol$checkpoint must be a file path.", call. = FALSE)
    checkpoint <- inner
    backendArgs[["optimcontrol"]][["checkpoint"]] <- NULL
  }
  request <- new.env(parent = emptyenv())
  request$mode <- if (is.null(checkpoint)) "auto" else
    if (identical(checkpoint, FALSE)) "off" else
    if (identical(checkpoint, "new") && is.null(inner)) "new" else "path"
  request$path <- if (identical(request$mode, "path"))
    .ctmaCheckpointAbsolute(checkpoint)
  # A file set in backendArgs may come from ctsem itself, without a description.
  request$undescribed <- !is.null(inner)
  request$label <- label
  request$directory <- NULL
  request$files <- character()
  request$announced <- FALSE
  asked <- request$mode %in% c("new", "path")
  reason <- if (!native) {
    paste0("The argument checkpoint has no effect with backend = \"",
      tolower(as.character(backend)[1L]), "\": intermediate states can only be ",
      "saved with backend = \"ctsemjulia\". This fit is not saved while it runs.")
  } else if (!isTRUE(as.logical(optimize)[1L])) {
    paste0("The argument checkpoint has no effect with optimize = FALSE: ",
      "sampling cannot be continued from a saved state. This fit is not saved ",
      "while it runs.")
  } else if (!is.null(compute) && compute$tasks %in% c("studies", "likelihood")) {
    paste0("The argument checkpoint has no effect with compute tasks = \"",
      compute$tasks, "\". This fit is not saved while it runs.")
  } else if (!.ctmaCheckpointSupported()) {
    paste0("The installed ctsem version cannot save intermediate states. ",
      "Update ctsem to use the argument checkpoint.")
  }
  if (!is.null(reason) || identical(fit, FALSE)) {
    if (asked && !is.null(reason)) .ctmaSay(reason, level = "note")
    request$mode <- "off"
  }
  list(request = request, backendArgs = backendArgs)
}

.ctmaCheckpointAbsolute <- function(path) {
  path <- path.expand(path)
  if (!grepl("^(/|\\\\|[A-Za-z]:)", path)) path <- file.path(getwd(), path)
  path
}

# Data and model as plain vectors, so that the checksum does not depend on
# classes, row names, attributes or environments, which can differ between two
# sessions with the same content.
.ctmaCheckpointPlain <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.factor(x)) return(as.character(x))
  if (is.list(x)) {
    keep <- !vapply(x, function(e) is.function(e) || is.environment(e) ||
      is.language(e) || typeof(e) == "externalptr", logical(1))
    labels <- names(x)[keep]
    plain <- lapply(unclass(x)[keep], .ctmaCheckpointPlain)
    attributes(plain) <- NULL
    return(list(names = labels, values = plain))
  }
  dims <- dim(x)
  x <- as.vector(unclass(x))
  names(x) <- NULL
  if (is.null(dims)) x else list(dim = dims, values = x)
}

.ctmaCheckpointHash <- function(x) {
  file <- tempfile("ctma_checkpoint_")
  on.exit(unlink(file), add = TRUE)
  saveRDS(x, file, version = 2, compress = FALSE)
  unname(tools::md5sum(file))
}

# `target` identifies data and model, `call` additionally the start values and
# the ctsem version. An automatic file is named by `call`; a file the user
# names is compared by `target` and `control`, the optimiser settings that
# change the objective; all others may differ between a fit and its continuation.
.ctmaCheckpointFingerprint <- function(args) {
  target <- .ctmaCheckpointHash(.ctmaCheckpointPlain(args[intersect(
    c("datalong", "model", "intoverpop", "priors", "stationary",
      "sameInitialTimes", "popblocks"), names(args))]))
  control <- args[["optimcontrol"]]
  control <- control[sort(intersect(c("laplace_onestep", "laplace_soft_directions",
    "saem", "tipredMissing", "tipredMissingIncludeOutcome"), names(control)))]
  control <- if (length(control)) .ctmaCheckpointHash(.ctmaCheckpointPlain(control)) else ""
  sha <- utils::packageDescription("ctsem")$RemoteSha
  # Without such settings the name is the one of earlier versions.
  call <- .ctmaCheckpointHash(c(list(target, as.numeric(args$inits),
    as.character(utils::packageVersion("ctsem")),
    if (is.null(sha)) "" else as.character(sha)),
    if (nzchar(control)) list(control)))
  list(target = target, control = control, call = call)
}

# "fit.rds" -> "fit_study3.rds"
.ctmaCheckpointInsert <- function(path, text) {
  extension <- regmatches(basename(path), regexpr("[.][A-Za-z0-9]+$", basename(path)))
  if (!length(extension)) extension <- ""
  stem <- substr(path, 1L, nchar(path) - nchar(extension))
  paste0(stem, text, extension)
}

.ctmaCheckpointInfo <- function(path) paste0(path, ".info")

# The checkpoint, its Hessian, its description, and what an interrupted write
# may have left behind: ctsem writes to tempfile("<name>.") first, i.e. a suffix
# of hexadecimal digits. Every other file is the user's, e.g. "<name>.backup" or
# "<name>.20261228", so a suffix without a letter does not count.
.ctmaCheckpointFiles <- function(path) {
  found <- list.files(dirname(path), all.files = TRUE, no.. = TRUE)
  own <- paste0(basename(path), c("", ".hessian", ".info"))
  partial <- vapply(found, function(name) any(vapply(own[1:2], function(stem) {
    if (!startsWith(name, paste0(stem, "."))) return(FALSE)
    suffix <- substring(name, nchar(stem) + 2L)
    grepl("^[0-9a-f]{9,}$", suffix) && grepl("[a-f]", suffix)
  }, logical(1))), logical(1))
  file.path(dirname(path), found[found %in% own | partial])
}

# Move a checkpoint aside. It keeps its description, so that it can still be
# used by naming it in the argument checkpoint.
.ctmaCheckpointSetAside <- function(path) {
  stamp <- format(Sys.time(), "_old-%Y%m%d-%H%M%S")
  aside <- .ctmaCheckpointInsert(path, stamp)
  count <- 1L
  while (file.exists(aside)) {
    count <- count + 1L
    aside <- .ctmaCheckpointInsert(path, paste0(stamp, "-", count))
  }
  for (suffix in c("", ".hessian", ".info")) {
    if (file.exists(paste0(path, suffix)) &&
        !file.rename(paste0(path, suffix), paste0(aside, suffix)))
      stop("The earlier checkpoint could not be renamed: ", path, call. = FALSE)
  }
  aside
}

# One line per sentence, never wrapped: a path must stay in one piece.
.ctmaCheckpointSay <- function(...) {
  .ctmaSay(paste(c(...), collapse = "\n"), level = "note", width = 10000L)
}

# The file for one fit, or NULL for none. Says where the fit is saved, or that
# it continues from an earlier state.
.ctmaCheckpointFile <- function(request, args, study = NULL) {
  if (is.null(request) || identical(request$mode, "off")) return(NULL)
  own <- identical(request$mode, "path")
  if (!own) {
    directory <- request$directory
    usable <- is.character(directory) && length(directory) == 1L &&
      !is.na(directory) && nzchar(directory) && dir.exists(directory) &&
      file.access(directory, 2L) == 0L
    if (!usable) {
      if (!request$announced) .ctmaCheckpointSay(
        "This fit is not saved while it runs, because there is no writable activeDirectory:",
        if (length(directory) && !is.na(directory[1L]) && nzchar(directory[1L]))
          directory[1L] else "(none given)",
        "Set activeDirectory to an existing directory, or name a file in the argument checkpoint.")
      request$announced <- TRUE
      return(NULL)
    }
    directory <- normalizePath(directory, winslash = "/")
  }
  id <- .ctmaCheckpointFingerprint(args)
  part <- if (is.null(study)) "" else
    paste0("_study", gsub("[^A-Za-z0-9._-]+", "-", as.character(study)[1L]))
  path <- if (own) .ctmaCheckpointInsert(request$path, part) else
    file.path(directory, paste0("checkpoint_", request$label, part, "_",
      substr(id$call, 1L, 10L), ".rds"))
  if (own && !dir.exists(dirname(path)) &&
      !dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE))
    stop("The directory for the checkpoint could not be created: ",
      dirname(path), call. = FALSE)

  saved <- NULL
  if (file.exists(path)) {
    if (identical(request$mode, "new")) {
      .ctmaCheckpointSay("checkpoint = \"new\": the fit starts afresh. The earlier checkpoint was renamed to:",
        .ctmaCheckpointSetAside(path))
    } else {
      saved <- tryCatch(suppressWarnings(readRDS(path)), error = function(e) NULL)
      if (!is.list(saved) || !identical(saved$format, "ctsem checkpoint")) {
        if (own) stop("This file is not a checkpoint; remove it or name another file: ",
          path, call. = FALSE)
        .ctmaCheckpointSay("The checkpoint could not be read, so the fit starts afresh. The file was renamed to:",
          .ctmaCheckpointSetAside(path))
        saved <- NULL
      }
    }
  }
  if (!is.null(saved)) {
    info <- tryCatch(suppressWarnings(readRDS(.ctmaCheckpointInfo(path))),
      error = function(e) NULL)
    if (is.null(info$target)) {
      if (own && !isTRUE(request$undescribed)) stop(
        "No description (", basename(.ctmaCheckpointInfo(path)), ") was found ",
        "beside this checkpoint, so it cannot be checked whether it belongs to ",
        "the same data and model: ", path, "\nName another file, or, if you are ",
        "sure that it belongs to this analysis, use backendArgs = ",
        "list(optimcontrol = list(checkpoint = \"<file>\")).", call. = FALSE)
      .ctmaCheckpointSay("No description was found beside this checkpoint, so it could not be checked whether it belongs to the same data:",
        path)
    } else if (!identical(info$target, id$target)) {
      stop("The checkpoint was saved for other data or another model: ", path,
        "\nName another file in the argument checkpoint, or remove this one.",
        if (!is.null(study)) paste0("\nPseudo raw data are drawn at random: ",
          "call set.seed() with the same value before each ctmaInit()."),
        call. = FALSE)
    } else if (!is.null(info$control) && !identical(info$control, id$control)) {
      stop("The checkpoint was saved with other settings in optimcontrol that ",
        "change the likelihood: ", path, "\nName another file in the argument ",
        "checkpoint, or remove this one.", call. = FALSE)
    }
    .ctmaCheckpointSay(
      paste0("Checkpoint found. The fit continues from the state saved on ",
        format(saved$written, "%Y-%m-%d %H:%M:%S"),
        " (iteration ", saved$iteration, ", log posterior ",
        format(saved$objective, digits = 10), "):"),
      path,
      if (own) "To start afresh instead, name another file, or set checkpoint = FALSE." else
        "To start afresh instead, set checkpoint = \"new\".")
  } else {
    saveRDS(list(format = "CoTiMA2 checkpoint description", target = id$target,
      control = id$control, call = id$call, cotima = as.character(utils::packageVersion("CoTiMA2")),
      created = Sys.time()), .ctmaCheckpointInfo(path))
    if (!request$announced) .ctmaCheckpointSay(
      if (is.null(study)) "The state of this fit is saved regularly while it runs, in:" else
        "The state of each study's fit is saved regularly while it runs, one file per study, the first in:",
      path,
      paste0("After an interruption, the same call continues from there.",
        if (!is.null(study)) paste0(" Pseudo raw data are drawn at random: call ",
          "set.seed() before ctmaInit(), or a restart cannot find its files.")),
      if (!own) "The file is removed once the fit is complete.")
    request$announced <- TRUE
  }
  request$files <- union(request$files, path)
  path
}

# Run ctsem::ctFit() with the checkpoint, and take the file out of the
# arguments the fit keeps: a refit replays them, and would start from the file.
.ctmaCheckpointFit <- function(args, request = NULL, study = NULL,
    engine = ctsem::ctFit) {
  path <- .ctmaCheckpointFile(request, args, study)
  if (is.null(path)) return(do.call(engine, args))
  if (is.null(args$optimcontrol)) args$optimcontrol <- list()
  args$optimcontrol[["checkpoint"]] <- path
  result <- withCallingHandlers(do.call(engine, args),
    message = function(m) {
      # Said above, with how to start afresh.
      if (startsWith(conditionMessage(m), "Resuming from the checkpoint at "))
        invokeRestart("muffleMessage")
    })
  for (part in c("input", "resolved")) {
    if (is.list(result$args) && is.list(result$args[[part]]) &&
        is.list(result$args[[part]][["optimcontrol"]]))
      result$args[[part]][["optimcontrol"]][["checkpoint"]] <- NULL
  }
  result
}

# The analysis is complete: remove automatic files, keep those the user named.
.ctmaCheckpointDone <- function(request) {
  if (is.null(request) || !request$mode %in% c("auto", "new"))
    return(invisible(NULL))
  for (path in request$files) unlink(.ctmaCheckpointFiles(path))
  invisible(NULL)
}
