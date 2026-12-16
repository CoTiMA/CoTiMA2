# Console output of CoTiMA2.
#
# Every informational line that CoTiMA2 writes while it works goes through
# .ctmaSay(), always via message(), so it can be silenced with
# suppressMessages() and never pollutes stdout. Do not add print() banners or
# hand-centred strrep("#", ...) frames any more; call .ctmaSay() instead.

#' Console options of CoTiMA2
#'
#' CoTiMA2 writes all informational console output through
#' \code{message()}, so \code{suppressMessages()} silences it. How much is
#' shown is controlled by the following options.
#'
#' \describe{
#'   \item{\code{CoTiMA.verbose}}{Verbosity level, default \code{1}.
#'     \code{0} shows only warnings and errors; \code{1} shows section
#'     headings, notes and a sign of life during long sampling runs (the NUTS
#'     progress block); \code{2} additionally shows step-by-step progress lines
#'     and the full backend output (e.g. the optimiser trace of the legacy
#'     Julia backend). \code{TRUE} is read as \code{2} and \code{FALSE} as
#'     \code{0}.}
#'   \item{\code{CoTiMA.progress_interval}}{Seconds between two NUTS progress
#'     blocks, default \code{15}.}
#'   \item{\code{CoTiMA.progress_style}}{\code{"block"} (default) prints the
#'     NUTS sampling progress of the \code{ctsemjulia} backend as a labelled
#'     block of new lines every \code{CoTiMA.progress_interval} seconds, which
#'     works in every console including RStudio. \code{"line"} keeps the
#'     engine's original one-line display, which is redrawn in place in a
#'     terminal.}
#' }
#'
#' Functions whose own \code{verbose} argument controls CoTiMA messages
#' (\code{ctmaRePrep()}, \code{ctmaReFit()}, \code{ctmaReMLFit()}) treat a
#' numeric \code{verbose} as the level for that call. Their default
#' \code{verbose = TRUE} shows progress lines, unless
#' \code{options(CoTiMA.verbose = 0)} silences the session. In
#' \code{ctmaInit()}, \code{ctmaFit()} and the other fitting functions
#' \code{verbose} is passed to the estimation engine and does not change the
#' CoTiMA console output.
#'
#' @examples
#' old <- options(CoTiMA.verbose = 0)   # only warnings and errors
#' options(CoTiMA.verbose = 2)          # everything, including progress
#' options(CoTiMA.progress_interval = 30, CoTiMA.progress_style = "block")
#' options(old)
#' @name CoTiMA2-options
#' @aliases CoTiMA.verbose CoTiMA.progress_interval CoTiMA.progress_style
NULL

# The framed, centred block of level "section": a border of '#', the text
# centred between '#' runs, a border. Wraps by display width.
.ctmaFormatNote <- function(text, width = 81L) {
  width <- max(40L, as.integer(width)[1L])
  paragraphs <- strsplit(paste0(text, collapse = ""), "\n", fixed = TRUE)[[1L]]
  lines <- unlist(lapply(paragraphs, function(line) {
    wrapped <- strwrap(line, width = width - 4L)
    if (length(wrapped)) wrapped else ""
  }), use.names = FALSE)
  # Keep long unbroken paths within the frame too.
  lines <- unlist(lapply(lines, function(line) {
    chunks <- character()
    while (nchar(line, type = "width") > width - 4L) {
      end <- width - 4L
      while (nchar(substr(line, 1L, end), type = "width") > width - 4L)
        end <- end - 1L
      chunks <- c(chunks, substr(line, 1L, end))
      line <- substring(line, end + 1L)
    }
    c(chunks, line)
  }), use.names = FALSE)
  centered <- vapply(lines, function(line) {
    padding <- width - nchar(line, type = "width") - 2L
    left <- padding %/% 2L
    paste0(strrep("#", left), " ", line, " ", strrep("#", padding - left))
  }, character(1L), USE.NAMES = FALSE)
  border <- strrep("#", width)
  paste(c(border, centered, border), collapse = "\n")
}

.ctmaVerbosityLevel <- function(x, fallback = 1L) {
  if (is.logical(x) && length(x) == 1L && !is.na(x)) return(if (x) 2L else 0L)
  if (is.numeric(x) && length(x) == 1L && !is.na(x))
    return(as.integer(max(0, min(2, floor(x)))))
  fallback
}

.ctmaVerbosityOption <- function() {
  .ctmaVerbosityLevel(getOption("CoTiMA.verbose", 1L), 1L)
}

# Resolve the verbosity of one call. NULL takes the session option; a number
# is the level for this call; FALSE is 0. TRUE asks for progress (level 2) but
# respects a session silenced with options(CoTiMA.verbose = 0), because TRUE is
# the long-standing *default* of several functions and therefore cannot be
# read as an explicit request. Use a numeric verbose to override the option.
.ctmaVerbosity <- function(verbose = NULL) {
  option <- .ctmaVerbosityOption()
  if (is.null(verbose)) return(option)
  if (isTRUE(verbose)) return(if (option == 0L) 0L else 2L)
  .ctmaVerbosityLevel(verbose, option)
}

.ctmaSayLevels <- c(section = 1L, note = 1L, progress = 2L)

# Wrap text to `width`, with `first` before the first line and `indent` before
# every continuation line. Paragraph breaks ("\n") are kept.
.ctmaWrapLines <- function(text, width, first, indent) {
  paragraphs <- strsplit(paste0(text, collapse = ""), "\n", fixed = TRUE)[[1L]]
  if (!length(paragraphs)) paragraphs <- ""
  room <- max(20L, width - nchar(indent, type = "width"))
  lines <- unlist(lapply(paragraphs, function(p) {
    w <- strwrap(p, width = room)
    if (length(w)) w else ""
  }), use.names = FALSE)
  paste0(c(first, rep(indent, length(lines) - 1L)), lines, collapse = "\n")
}

.ctmaFormatSay <- function(text, level = c("section", "note", "progress"),
    width = 81L) {
  level <- match.arg(level)
  text <- paste0(text, collapse = "")
  switch(level,
    section = .ctmaFormatNote(text, width),
    note = .ctmaWrapLines(
      sub("^\\s*(Just a note|Note)\\s*:\\s*", "", text),
      width, "## Note: ", strrep(" ", 9L)),
    progress = .ctmaWrapLines(text, width, "-- ", strrep(" ", 3L))
  )
}

# Say something on the console.
#
# level "section": the framed, centred three-line block for headings and the
#   start of a major step.
# level "note":    one or more lines starting "## Note: ", for information the
#   user should read.
# level "progress": one line starting "-- ", for per-study or per-step status.
# Sections and notes appear at verbosity >= 1, progress at >= 2.
.ctmaSay <- function(text, level = c("section", "note", "progress"),
    verbose = NULL, width = 81L) {
  level <- match.arg(level)
  if (.ctmaVerbosity(verbose) < .ctmaSayLevels[[level]]) return(invisible(NULL))
  message(.ctmaFormatSay(text, level, width))
  invisible(NULL)
}

# Backwards-compatible entry point used by older code. Defaults to a note,
# because almost all of its callers print informational notes.
.ctma_print_message <- function(text, width = 81L, prefix = "",
    level = c("note", "section", "progress"), verbose = NULL) {
  level <- match.arg(level)
  .ctmaSay(paste0(prefix, paste0(text, collapse = "")), level = level,
    verbose = verbose, width = width)
}

# ---------------------------------------------------------------------------
# NUTS progress block for the ctsemjulia backend
#
# ctsem's Julia engine reports sampling progress as one line such as
#   "sampling   345/1000  |   0.7/s | 15m 57s at this rate | logp|u -16404.13 |
#    depth  3.3 | div 0 | chains 988 493 345 464"
# and hands it to R through message(), redrawn in place with a carriage return.
# A multi-line block cannot be redrawn in place in the RStudio console, so
# CoTiMA2 catches these messages (without changing ctsem) and prints a labelled
# block as new lines every CoTiMA.progress_interval seconds instead.
# ---------------------------------------------------------------------------

.ctmaProgressPhases <- c(warmup = "NUTS warm-up", sampling = "NUTS sampling",
  learning = "Sampler learning")

.ctmaProgressStyle <- function() {
  style <- getOption("CoTiMA.progress_style", "block")
  if (identical(style, "line")) "line" else "block"
}

.ctmaProgressInterval <- function() {
  x <- getOption("CoTiMA.progress_interval", 15)
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 0) 15 else x
}

# Parse one engine progress line into its fields, or NULL when `text` is not a
# warm-up/sampling/learning progress line.
.ctmaParseProgressLine <- function(text) {
  text <- trimws(gsub("\r", "", paste0(text, collapse = ""), fixed = TRUE))
  m <- regmatches(text, regexec(
    "^(warmup|sampling|learning)\\s+([0-9]+)\\s*/\\s*([0-9]+)\\s*\\|(.*)$",
    text))[[1L]]
  if (!length(m)) return(NULL)
  fields <- trimws(strsplit(m[5L], "|", fixed = TRUE)[[1L]])
  # "logp|u" contains the separator itself; glue it back together.
  glued <- character()
  for (f in fields) {
    if (length(glued) && grepl("^logp$", glued[length(glued)]) &&
        grepl("^u\\s", f)) {
      glued[length(glued)] <- paste0("logp|", f)
    } else glued <- c(glued, f)
  }
  fields <- glued[nzchar(glued)]
  out <- list(phase = m[2L], done = as.integer(m[3L]), total = as.integer(m[4L]),
    rate = NA_character_, remaining = NA_character_, extra = list())
  for (f in fields) {
    if (grepl("/s$", f)) {
      out$rate <- trimws(sub("/s$", "", f))
    } else if (grepl("at this rate$", f)) {
      out$remaining <- trimws(sub("at this rate$", "", f))
    } else {
      key <- sub("\\s.*$", "", f)
      out$extra[[key]] <- trimws(sub("^\\S+\\s*", "", f))
    }
  }
  out
}

# Parse a closing line such as "sampling done in 12m 03s | ...", or NULL.
.ctmaParseProgressDone <- function(text) {
  text <- trimws(gsub("\r", "", paste0(text, collapse = ""), fixed = TRUE))
  m <- regmatches(text, regexec(
    "^(warmup|sampling|learning) done in ([^|]+)(\\|.*)?$", text))[[1L]]
  if (!length(m)) return(NULL)
  list(phase = m[2L], elapsed = trimws(m[3L]),
    rest = trimws(sub("^\\|", "", m[4L])))
}

# Position of each chain on the run's schedule; NULL when the engine reports
# counts of ended/running chains instead (more than eight chains).
.ctmaProgressChains <- function(field) {
  if (is.null(field) || !nzchar(field) ||
      grepl("ended|running|waiting", field)) return(NULL)
  tokens <- strsplit(trimws(field), "\\s+")[[1L]]
  values <- vapply(tokens, function(t) {
    if (identical(t, "-")) return(0)
    sum(as.numeric(strsplit(t, "+", fixed = TRUE)[[1L]]))
  }, numeric(1L), USE.NAMES = FALSE)
  list(tokens = tokens, values = values)
}

.ctmaFormatProgressBlock <- function(p, time = Sys.time(), width = 81L) {
  phase <- .ctmaProgressPhases[[p$phase]]
  unit <- if (identical(p$phase, "sampling")) "draws" else "iterations"
  head <- paste0("-- ", phase, ", update ", format(time, "%H:%M:%S"), " ")
  head <- paste0(head, strrep("-", max(3L, width - nchar(head))))
  pct <- function(done) if (p$total > 0)
    sprintf(" (%d %%)", as.integer(floor(100 * min(done, p$total) / p$total)))
    else ""
  row <- function(label, value) sprintf("   %-31s%s", label, value)
  rows <- row("Progress (slowest chain)",
    sprintf("%d / %d %s%s", p$done, p$total, unit, pct(p$done)))
  chains <- .ctmaProgressChains(p$extra$chains)
  fastest <- if (!is.null(chains)) {
    top <- max(chains$values)
    if (top > p$total && identical(p$phase, "warmup")) {
      sprintf("warm-up finished, %d draws", as.integer(top - p$total))
    } else sprintf("%d / %d %s%s", as.integer(top), p$total, unit, pct(top))
  } else if (is.null(p$extra$chains)) {
    sprintf("%d / %d %s%s", p$done, p$total, unit, pct(p$done))
  } else "not reported for more than eight chains"
  rows <- c(rows, row("Progress (fastest chain)", fastest))
  if (!is.na(p$rate))
    rows <- c(rows, row("Speed", paste0(p$rate, " ", unit, "/s")))
  if (!is.na(p$remaining))
    rows <- c(rows, row("Estimated time to finish step",
      paste0(p$remaining, " (at the current speed)")))
  labels <- c(
    "logp" = "Log posterior (current)",
    "logp|u" = "Log posterior given effects",
    "eps" = "Step size",
    "depth" = "Mean tree depth",
    "div" = "Divergent transitions",
    "accept" = "Target acceptance rate")
  for (key in names(p$extra)) {
    if (identical(key, "chains")) next
    label <- if (key %in% names(labels)) labels[[key]] else key
    value <- p$extra[[key]]
    if (identical(key, "logp|u")) value <- trimws(sub("^u\\s*", "", value))
    rows <- c(rows, row(label, value))
  }
  rows <- c(rows, row("Draws per chain",
    if (!is.null(chains)) paste(chains$tokens, collapse = " | ")
    else if (!is.null(p$extra$chains)) p$extra$chains
    else "all chains at the same point"))
  paste(c(head, rows), collapse = "\n")
}

# A message handler for withCallingHandlers(): turns engine progress lines
# into progress blocks. Returns TRUE when it handled (and muffled) the message.
.ctmaProgressHandler <- function(clock = function() Sys.time()) {
  state <- new.env(parent = emptyenv())
  state$active <- FALSE
  state$last <- NULL
  state$phase <- NULL
  function(condition) {
    raw <- conditionMessage(condition)
    text <- trimws(gsub("\r", "", raw, fixed = TRUE))
    parsed <- .ctmaParseProgressLine(text)
    done <- if (is.null(parsed)) .ctmaParseProgressDone(text) else NULL
    if (is.null(parsed) && is.null(done)) {
      # The engine ends an in-place line with an empty message; with the block
      # display there is no open line to end.
      if (state$active && !nzchar(text)) {
        invokeRestart("muffleMessage")
      }
      return(FALSE)
    }
    if (.ctmaVerbosity(NULL) < 1L) invokeRestart("muffleMessage")
    if (identical(.ctmaProgressStyle(), "line")) return(FALSE)
    now <- clock()
    if (!is.null(parsed)) {
      due <- !state$active || !identical(state$phase, parsed$phase) ||
        as.numeric(difftime(now, state$last, units = "secs")) >=
          .ctmaProgressInterval()
      state$active <- TRUE
      if (due) {
        state$last <- now
        state$phase <- parsed$phase
        message(.ctmaFormatProgressBlock(parsed, now))
      }
    } else {
      message(.ctmaFormatSay(paste0(.ctmaProgressPhases[[done$phase]],
        " finished in ", done$elapsed,
        if (nzchar(done$rest)) paste0(" | ", done$rest) else ""), "progress"))
      state$active <- FALSE
      state$phase <- NULL
    }
    invokeRestart("muffleMessage")
  }
}
