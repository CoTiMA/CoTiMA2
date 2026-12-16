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
#'   \item{\code{CoTiMA.progress_interval}}{Seconds between two updates of
#'     the NUTS progress display, default \code{15}.}
#'   \item{\code{CoTiMA.progress_style}}{How the NUTS sampling progress of
#'     the \code{ctsemjulia} backend is shown. \code{"auto"} (default)
#'     adapts to the console: a terminal redraws the labelled block in place
#'     every \code{CoTiMA.progress_interval} seconds; the RStudio console,
#'     which can overwrite a single line but cannot move the cursor up, shows
#'     a compact status line overwritten in place, plus the full block at the
#'     start, at 25, 50 and 75 \% and at the end of the warm-up and of the
#'     sampling phase; knitr, log files and non-interactive sessions show only
#'     these milestone blocks. \code{"block"} prints a new block every
#'     interval, \code{"line"} keeps the engine's original one-line display,
#'     and \code{"none"} shows no sampling progress.}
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
#' options(CoTiMA.progress_interval = 30, CoTiMA.progress_style = "auto")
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

.ctmaProgressStyles <- c("auto", "block", "line", "none")

.ctmaProgressStyle <- function() {
  style <- getOption("CoTiMA.progress_style", "auto")
  if (is.character(style) && length(style) == 1L &&
      style %in% .ctmaProgressStyles) style else "auto"
}

# What the console can do with the progress display, in the terms of package
# cli (which CoTiMA2 does not depend on; the rules below follow
# cli::is_dynamic_tty() and cli::is_ansi_tty() in cli 3.6):
# - dynamic: a carriage return returns to the start of the line, so a single
#   status line can be overwritten. True in a terminal and in the RStudio
#   console.
# - ansi: cursor movement (cursor up, erase to end of screen) works, so a
#   multi-line block can be redrawn in place. True in a real terminal only. The
#   RStudio console renders ANSI colours (which is all cli::is_ansi_tty()
#   reports there) but ignores cursor movement, so it is excluded here.
# - knitr, a diverted message stream (sink), a non-interactive session and
#   log files can do neither.
# `env` and `tty` exist for the tests.
.ctmaConsoleCapabilities <- function(env = Sys.getenv(), tty = NULL,
    interactive = base::interactive(), knitting = isTRUE(getOption("knitr.in.progress")),
    sunk = sink.number(type = "message") != 2L) {
  get <- function(name) if (name %in% names(env)) env[[name]] else ""
  none <- list(dynamic = FALSE, ansi = FALSE, console = "plain")
  if (knitting || sunk || !interactive) return(none)
  if (identical(get("RSTUDIO"), "1") && !nzchar(get("RSTUDIO_TERM")))
    return(list(dynamic = TRUE, ansi = FALSE, console = "rstudio"))
  if (is.null(tty)) tty <- isatty(stderr())
  if (!isTRUE(tty)) return(none)
  ansi <- .Platform$OS.type == "unix" && !identical(.Platform$GUI, "AQUA") &&
    !nzchar(get("INSIDE_EMACS")) && !(get("TERM") %in% c("", "dumb"))
  list(dynamic = TRUE, ansi = ansi, console = if (ansi) "terminal" else "tty")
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

.ctmaFormatProgressBlock <- function(p, time = Sys.time(), width = 81L,
    finished = FALSE) {
  phase <- .ctmaProgressPhases[[p$phase]]
  unit <- if (identical(p$phase, "sampling")) "draws" else "iterations"
  head <- paste0("-- ", phase, if (finished) " finished " else ", update ",
    format(time, "%H:%M:%S"), " ")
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
    # Divergences while the step size is still being adapted are expected.
    if (identical(key, "div") && identical(p$phase, "warmup"))
      value <- paste(value, "(warm-up, usually harmless)")
    rows <- c(rows, row(label, value))
  }
  rows <- c(rows, row("Draws per chain",
    if (!is.null(chains)) paste(chains$tokens, collapse = " | ")
    else if (!is.null(p$extra$chains)) p$extra$chains
    else "all chains at the same point"))
  paste(c(head, rows), collapse = "\n")
}

# The compact status line for consoles that can overwrite one line (RStudio):
# at most 80 characters.
.ctmaFormatProgressLine <- function(p, width = 80L) {
  phase <- .ctmaProgressPhases[[p$phase]]
  unit <- if (identical(p$phase, "sampling")) "draws/s" else "it/s"
  chains <- .ctmaProgressChains(p$extra$chains)
  fastest <- if (!is.null(chains)) {
    top <- as.integer(max(chains$values))
    if (top > p$total && identical(p$phase, "warmup")) "fastest sampling" else
      paste("fastest", min(top, p$total))
  } else NULL
  div <- p$extra$div
  parts <- c(
    paste0(phase, " ", p$done, "/", p$total,
      if (!is.null(fastest)) paste0(" (", fastest, ")") else ""),
    if (!is.na(p$rate)) paste(p$rate, unit),
    if (!is.na(p$remaining)) paste("ETA", p$remaining),
    if (!is.null(div)) paste0(if (identical(p$phase, "warmup"))
      "div(warm-up) " else "div ", div))
  line <- paste(parts, collapse = " | ")
  if (nchar(line) > width) line <- paste0(substr(line, 1L, width - 3L), "...")
  line
}

# Which quarter of the phase the slowest chain has reached (0 to 3).
.ctmaProgressQuarter <- function(p) {
  if (!isTRUE(p$total > 0)) return(0L)
  min(3L, as.integer(floor(4 * p$done / p$total)))
}

# The block printed when a phase has ended: the last update, completed.
.ctmaFinishedProgress <- function(p) {
  p$done <- p$total
  p$remaining <- NA_character_
  chains <- .ctmaProgressChains(p$extra$chains)
  if (!is.null(chains)) p$extra$chains <- NULL
  p
}

# A message handler for withCallingHandlers(): turns engine progress lines
# into the CoTiMA progress display. It muffles every message it handles and
# returns FALSE for any other message. attr(, "interrupt") must be called
# before another message is printed, attr(, "finish") when the fit returns.
#
# Display by CoTiMA.progress_style (see ?`CoTiMA2-options`):
# - "auto": a terminal redraws the full block in place every interval; a
#   console that can overwrite only one line (RStudio) shows a compact status
#   line overwritten every interval, plus the full block at the start, at 25,
#   50 and 75 % and at the end of each phase; anything else (knitr, logs)
#   shows only those milestone blocks.
# - "block": a new block every interval (the 0.18.1 behaviour).
# - "line": the engine's own one-line display, untouched.
# - "none": no progress display.
.ctmaProgressHandler <- function(clock = function() Sys.time(),
    capabilities = NULL) {
  state <- new.env(parent = emptyenv())
  state$active <- FALSE
  state$last <- NULL
  state$phase <- NULL
  state$parsed <- NULL
  state$quarter <- -1L
  state$line_open <- FALSE
  state$block_lines <- 0L
  caps <- function() {
    if (is.null(state$caps)) state$caps <- if (is.null(capabilities))
      .ctmaConsoleCapabilities() else capabilities
    state$caps
  }
  interrupt <- function() {
    if (isTRUE(state$line_open)) message("")
    state$line_open <- FALSE
    state$block_lines <- 0L
    invisible(NULL)
  }
  block <- function(p, now, finished = FALSE) {
    interrupt()
    message(.ctmaFormatProgressBlock(p, now, finished = finished))
  }
  redraw <- function(p, now) {
    text <- .ctmaFormatProgressBlock(p, now)
    up <- if (state$block_lines > 0L)
      sprintf("\033[%dA\033[J", state$block_lines) else ""
    if (isTRUE(state$line_open)) message("")
    state$line_open <- FALSE
    message(up, text)
    state$block_lines <- length(strsplit(text, "\n", fixed = TRUE)[[1L]])
  }
  status <- function(p) {
    line <- .ctmaFormatProgressLine(p)
    message("\r", formatC(line, width = -80L), appendLF = FALSE)
    state$line_open <- TRUE
  }
  end_phase <- function(now) {
    if (!is.null(state$parsed) && style_now() == "auto")
      block(.ctmaFinishedProgress(state$parsed), now, finished = TRUE)
  }
  style_now <- function() .ctmaProgressStyle()
  handler <- function(condition) {
    raw <- conditionMessage(condition)
    text <- trimws(gsub("\r", "", raw, fixed = TRUE))
    parsed <- .ctmaParseProgressLine(text)
    done <- if (is.null(parsed)) .ctmaParseProgressDone(text) else NULL
    if (is.null(parsed) && is.null(done)) {
      # The engine ends an in-place line with an empty message; this display
      # manages its own lines.
      if (state$active && !nzchar(text)) invokeRestart("muffleMessage")
      return(FALSE)
    }
    style <- style_now()
    if (.ctmaVerbosity(NULL) < 1L || identical(style, "none"))
      invokeRestart("muffleMessage")
    if (identical(style, "line")) return(FALSE)
    now <- clock()
    if (!is.null(parsed)) {
      new_phase <- !state$active || !identical(state$phase, parsed$phase)
      if (new_phase && state$active) end_phase(now)
      if (new_phase) state$quarter <- -1L
      interval <- !is.null(state$last) &&
        as.numeric(difftime(now, state$last, units = "secs")) >=
          .ctmaProgressInterval()
      quarter <- .ctmaProgressQuarter(parsed)
      milestone <- new_phase || quarter > state$quarter
      state$active <- TRUE
      state$phase <- parsed$phase
      state$parsed <- parsed
      if (identical(style, "block")) {
        if (new_phase || interval) { state$last <- now; block(parsed, now) }
      } else if (isTRUE(caps()$ansi)) {
        if (new_phase || interval) { state$last <- now; redraw(parsed, now) }
      } else if (milestone) {
        state$last <- now
        state$quarter <- quarter
        block(parsed, now)
      } else if (isTRUE(caps()$dynamic) && interval) {
        state$last <- now
        status(parsed)
      }
      if (milestone) state$quarter <- max(state$quarter, quarter)
    } else {
      end_phase(now)
      interrupt()
      message(.ctmaFormatSay(paste0(.ctmaProgressPhases[[done$phase]],
        " finished in ", done$elapsed,
        if (nzchar(done$rest)) paste0(" | ", done$rest) else ""), "progress"))
      state$active <- FALSE
      state$phase <- NULL
      state$parsed <- NULL
      state$last <- NULL
    }
    invokeRestart("muffleMessage")
  }
  attr(handler, "interrupt") <- interrupt
  # When the fit returns (or fails) only an open line is ended: a phase that
  # never reported its end must not be shown as finished.
  attr(handler, "finish") <- interrupt
  handler
}

# Shorthands for call sites that used message(...): the arguments are pasted
# together as message() would do, then wrapped at 81 characters.
.ctmaNote <- function(..., verbose = NULL) {
  .ctmaSay(paste0(..., collapse = ""), level = "note", verbose = verbose)
}

.ctmaProgress <- function(..., verbose = NULL) {
  .ctmaSay(paste0(..., collapse = ""), level = "progress", verbose = verbose)
}

# ---------------------------------------------------------------------------
# Other engine messages
#
# ctsem announces a sampling run in one long sentence, e.g.
#   "Sampling the joint posterior over population parameters and random effects
#    with the SAEM kernel: 4 chains, 1000 warmup + up to 2000 draws each,
#    stopping once min ESS 200 and R-hat 1.01 are reached."
# (ctsem:::.ctBackendSampleRun). It is turned into a labelled block in the
# style of the NUTS progress block. Any other single-line engine message wider
# than the console frame is wrapped at 81 characters, so a change of ctsem's
# wording never leads to a lost or garbled message.
# ---------------------------------------------------------------------------

.ctmaSentenceCase <- function(x) paste0(toupper(substr(x, 1L, 1L)), substring(x, 2L))

# Split ctsem's target label ("the joint posterior over X") into a title and
# what is sampled.
.ctmaSamplingTarget <- function(target) {
  m <- regmatches(target, regexec("^the (.+?posterior) over (.+)$", target))[[1L]]
  if (!length(m)) return(list(title = .ctmaSentenceCase(sub("^the ", "", target)),
    sampled = NA_character_))
  list(title = paste(.ctmaSentenceCase(m[2L]), "sampling"), sampled = m[3L])
}

.ctmaParseSamplingStart <- function(text) {
  text <- trimws(paste0(text, collapse = ""))
  smc <- regmatches(text, regexec(paste0(
    "^Sampling (the .+?) by tempered SMC: ([0-9]+) particles (.+?), then (.+)\\.$"),
    text))[[1L]]
  if (length(smc)) {
    return(c(.ctmaSamplingTarget(smc[2L]), list(kernel = "tempered SMC",
      rows = list(
        "Particles" = paste(smc[3L], smc[4L]),
        "Draws" = smc[5L]))))
  }
  m <- regmatches(text, regexec(paste0(
    "^Sampling (the .+?)( with the SAEM kernel| through a learnt map)?: ",
    "([0-9]+) chains?, (.+?) draws each",
    "(, stopping once min ESS (\\S+) and R-hat (\\S+) are reached)?\\.$"),
    text))[[1L]]
  if (!length(m)) return(NULL)
  kernel <- switch(trimws(m[3L]),
    "with the SAEM kernel" = "SAEM kernel",
    "through a learnt map" = "learnt map",
    "NUTS")
  draws <- sub("^learning the map first, then ", "learn the map, then ", m[5L])
  rows <- list("Chains" = m[4L], "Draws per chain" = draws)
  if (nzchar(m[6L]))
    rows[["Stops when"]] <- paste0("min ESS >= ", m[7L], " and R-hat <= ", m[8L])
  c(.ctmaSamplingTarget(m[2L]), list(kernel = kernel, rows = rows))
}

.ctmaFormatSamplingStart <- function(p, width = 81L) {
  head <- paste0("-- ", p$title, " (", p$kernel, ") ")
  head <- paste0(head, strrep("-", max(3L, width - nchar(head))))
  rows <- p$rows
  if (!is.na(p$sampled)) rows <- c(list("Sampled" = p$sampled), rows)
  lines <- unlist(lapply(names(rows), function(label) {
    .ctmaWrapLines(rows[[label]], width, sprintf("   %-31s", label),
      strrep(" ", 34L))
  }), use.names = FALSE)
  paste(c(head, lines), collapse = "\n")
}

# Calling handler for engine messages other than the progress line. Returns
# FALSE when the message is left alone.
.ctmaEngineMessage <- function(condition, width = 81L) {
  raw <- conditionMessage(condition)
  # In-place lines (carriage return, or no final newline) are not touched.
  if (grepl("\r", raw, fixed = TRUE) || !grepl("\n$", raw)) return(FALSE)
  text <- sub("\n$", "", raw)
  if (grepl("\n", text, fixed = TRUE) ||
      nchar(text, type = "width") <= width) return(FALSE)
  if (.ctmaVerbosity(NULL) < 1L) invokeRestart("muffleMessage")
  start <- .ctmaParseSamplingStart(text)
  message(if (!is.null(start)) .ctmaFormatSamplingStart(start, width) else
    .ctmaWrapLines(text, width, "", "  "))
  invokeRestart("muffleMessage")
}
