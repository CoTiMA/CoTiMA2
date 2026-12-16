# Unified console output: .ctmaSay(), the CoTiMA.verbose option and the NUTS
# progress block. No engine is needed.

say_text <- function(expr) {
  out <- character()
  withCallingHandlers(expr, message = function(m) {
    out <<- c(out, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  paste(out, collapse = "")
}

test_that(".ctmaVerbosity resolves arguments and the option", {
  withr::local_options(CoTiMA.verbose = NULL)
  expect_identical(.ctmaVerbosity(), 1L)
  withr::local_options(CoTiMA.verbose = 0)
  expect_identical(.ctmaVerbosity(), 0L)
  expect_identical(.ctmaVerbosity(TRUE), 0L)   # TRUE respects a silenced session
  expect_identical(.ctmaVerbosity(2), 2L)      # a number overrides the option
  withr::local_options(CoTiMA.verbose = 1)
  expect_identical(.ctmaVerbosity(TRUE), 2L)
  expect_identical(.ctmaVerbosity(FALSE), 0L)
  expect_identical(.ctmaVerbosity(7), 2L)
  expect_identical(.ctmaVerbosity(-1), 0L)
  withr::local_options(CoTiMA.verbose = "junk")
  expect_identical(.ctmaVerbosity(), 1L)
})

test_that("the three levels have their own fixed format", {
  withr::local_options(CoTiMA.verbose = 2)
  section <- strsplit(say_text(.ctmaSay("Egger's test", "section")), "\n")[[1L]]
  expect_length(section, 3L)
  expect_true(all(nchar(section) == 81L))
  expect_identical(section[1L], strrep("#", 81L))
  expect_match(section[2L], "^#+ Egger's test #+$")

  note <- say_text(.ctmaSay(paste(rep("word", 40), collapse = " "), "note"))
  lines <- strsplit(sub("\n$", "", note), "\n")[[1L]]
  expect_match(lines[1L], "^## Note: word")
  expect_true(all(grepl("^ {9}word", lines[-1L])))
  expect_true(all(nchar(lines) <= 81L))
  # An old "Note:" prefix is not doubled.
  expect_match(say_text(.ctmaSay("Note: CT intercepts are set free.", "note")),
    "^## Note: CT intercepts are set free\\.\n$")

  expect_identical(say_text(.ctmaSay("Computing model fit summary.", "progress")),
    "-- Computing model fit summary.\n")
})

test_that("verbosity gates the levels", {
  withr::local_options(CoTiMA.verbose = 1)
  expect_message(.ctmaSay("x", "section"))
  expect_message(.ctmaSay("x", "note"))
  expect_no_message(.ctmaSay("x", "progress"))
  expect_message(.ctmaSay("x", "progress", verbose = TRUE))
  withr::local_options(CoTiMA.verbose = 0)
  expect_silent(.ctmaSay("x", "section"))
  expect_silent(.ctmaSay("x", "note"))
  expect_silent(.ctmaSay("x", "progress", verbose = TRUE))
  expect_silent(.ctma_print_message("x"))
  expect_message(.ctmaSay("x", "progress", verbose = 2))
})

test_that("console output goes to message(), never to stdout", {
  withr::local_options(CoTiMA.verbose = 2)
  expect_identical(utils::capture.output(suppressMessages({
    .ctmaSay("a", "section"); .ctmaSay("b", "note"); .ctmaSay("c", "progress")
    .ctma_print_message("d")
  })), character())
  expect_silent(suppressMessages(.ctmaSay("a", "section")))
})

test_that(".ctma_print_message keeps working and defaults to a note", {
  withr::local_options(CoTiMA.verbose = 1)
  expect_identical(say_text(.ctma_print_message("hello")), "## Note: hello\n")
  expect_match(say_text(.ctma_print_message("hello", level = "section")),
    "^#{81}\n#+ hello #+\n#{81}\n$")
  expect_identical(say_text(.ctma_print_message("hello", prefix = "Note: ")),
    "## Note: hello\n")
})

test_that("no hand-made banners are left in R/", {
  root <- testthat::test_path("..", "..", "R")
  skip_if_not(dir.exists(root), "package sources not available")
  code <- unlist(lapply(list.files(root, "\\.R$", full.names = TRUE),
    readLines, warn = FALSE))
  expect_false(any(grepl('print(paste0("#', code, fixed = TRUE)))
  # The only strrep("#", ...) calls left are the section formatter itself.
  banner <- grepl('strrep("#"', code, fixed = TRUE) & !grepl("^\\s*#", code)
  expect_true(sum(banner) <= 3L)
})

engine_line <- paste0("\r  sampling   345/1000  |   0.7/s | 15m 57s at this ",
  "rate | logp|u   -16404.13 | depth  3.3 | div 0 | chains 988 493 345 464")

test_that("the engine's sampling line is parsed into its fields", {
  p <- .ctmaParseProgressLine(engine_line)
  expect_identical(p$phase, "sampling")
  expect_identical(c(p$done, p$total), c(345L, 1000L))
  expect_identical(p$rate, "0.7")
  expect_identical(p$remaining, "15m 57s")
  expect_identical(p$extra[["logp|u"]], "-16404.13")
  expect_identical(p$extra$depth, "3.3")
  expect_identical(p$extra$div, "0")
  expect_identical(p$extra$chains, "988 493 345 464")
  expect_null(.ctmaParseProgressLine("optimise   39 iter |  45% est. | 12.3s"))
  expect_null(.ctmaParseProgressLine("Bayesian estimation via NUTS"))
  d <- .ctmaParseProgressDone("  sampling done in 23m 10s | 4 chains")
  expect_identical(d$elapsed, "23m 10s")
  expect_identical(d$rest, "4 chains")
})

test_that("the progress block shows slowest and fastest chain", {
  p <- .ctmaParseProgressLine(engine_line)
  block <- strsplit(.ctmaFormatProgressBlock(p,
    as.POSIXct("2026-12-16 10:42:00")), "\n")[[1L]]
  expect_match(block[1L], "^-- NUTS sampling, update 10:42:00 -+$")
  expect_true(all(nchar(block) <= 81L))
  expect_true(any(grepl("Progress \\(slowest chain\\) +345 / 1000 draws \\(34 %\\)", block)))
  expect_true(any(grepl("Progress \\(fastest chain\\) +988 / 1000 draws \\(98 %\\)", block)))
  expect_true(any(grepl("Estimated time to finish step +15m 57s", block)))
  expect_true(any(grepl("Draws per chain +988 \\| 493 \\| 345 \\| 464", block)))
  # Chains in step: the engine omits the field.
  q <- .ctmaParseProgressLine("sampling 10/100 | 2.0/s | 45.0s at this rate | logp -1.00 | depth 2.0 | div 0")
  block <- .ctmaFormatProgressBlock(q)
  expect_match(block, "fastest chain\\) +10 / 100 draws")
  expect_match(block, "all chains at the same point")
})

test_that("the handler prints one block per interval and muffles the rest", {
  withr::local_options(CoTiMA.verbose = 1, CoTiMA.progress_interval = 15,
    CoTiMA.progress_style = "block")
  now <- as.POSIXct("2026-12-16 10:00:00")
  h <- .ctmaProgressHandler(clock = function() now)
  emit <- function() withCallingHandlers(
    message(engine_line, appendLF = FALSE), message = function(m) h(m))
  first <- say_text(emit())
  expect_match(first, "NUTS sampling, update 10:00:00")
  now <- now + 5
  expect_identical(say_text(emit()), "")          # within the interval
  expect_identical(say_text(withCallingHandlers(message(""),
    message = function(m) h(m))), "")             # engine line break
  now <- now + 11
  expect_match(say_text(emit()), "update 10:00:16")
  done <- say_text(withCallingHandlers(message("  sampling done in 1m 02s"),
    message = function(m) h(m)))
  expect_identical(done, "-- NUTS sampling finished in 1m 02s\n")
  # Unrelated messages pass through untouched.
  expect_message(withCallingHandlers(message("something else"),
    message = function(m) h(m)), "something else")
})

test_that("progress style 'line' and verbosity 0 behave as documented", {
  withr::local_options(CoTiMA.verbose = 1, CoTiMA.progress_style = "line")
  h <- .ctmaProgressHandler()
  expect_message(withCallingHandlers(message(engine_line),
    message = function(m) h(m)), "chains 988 493 345 464", fixed = TRUE)
  withr::local_options(CoTiMA.verbose = 0, CoTiMA.progress_style = "block")
  h <- .ctmaProgressHandler()
  expect_silent(withCallingHandlers(message(engine_line),
    message = function(m) h(m)))
})

test_that("backend progress defaults follow the verbosity", {
  withr::local_options(CoTiMA.verbose = 0)
  expect_false(ctmaBackendDefaults("julia", "Bayes", "ctmaFit")$nuts_progress)
  expect_false(ctmaBackendDefaults("julia", "Bayes", "ctmaReFit")$nuts_progress)
  withr::local_options(CoTiMA.verbose = 1)
  expect_true(ctmaBackendDefaults("julia", "Bayes", "ctmaFit")$nuts_progress)
  expect_false(ctmaBackendDefaults("julia", "ML", "ctmaFit")$show_trace)
  withr::local_options(CoTiMA.verbose = 2)
  expect_true(ctmaBackendDefaults("julia", "ML", "ctmaFit")$show_trace)
  expect_null(formals(ctmaJuliaFit)$nuts_progress)
  expect_null(formals(ctmaJuliaFit)$show_trace)
})

test_that("the native wrapper turns engine progress into blocks", {
  withr::local_options(CoTiMA.verbose = 1, CoTiMA.progress_style = "block")
  out <- say_text(.ctmaWithNativeNotices({
    message(engine_line, appendLF = FALSE)
    message("Bayesian estimation via NUTS sampling.")
    "fit"
  }))
  expect_match(out, "-- NUTS sampling, update")
  expect_match(out, "## Note: Bayesian estimation via NUTS sampling.")
  expect_false(grepl("at this rate", out))
})

saem_line <- paste0("Sampling the joint posterior over population parameters ",
  "and random effects with the SAEM kernel: 4 chains, 1000 warmup + up to ",
  "2000 draws each, stopping once min ESS 200 and R-hat 1.01 are reached.")

test_that("ctsem's sampling announcement becomes a labelled block", {
  withr::local_options(CoTiMA.verbose = 1)
  p <- .ctmaParseSamplingStart(saem_line)
  expect_identical(p$title, "Joint posterior sampling")
  expect_identical(p$kernel, "SAEM kernel")
  expect_identical(p$sampled, "population parameters and random effects")
  expect_identical(p$rows$Chains, "4")
  expect_identical(p$rows[["Draws per chain"]], "1000 warmup + up to 2000")
  expect_identical(p$rows[["Stops when"]], "min ESS >= 200 and R-hat <= 1.01")
  out <- say_text(.ctmaWithNativeNotices(message(saem_line)))
  lines <- strsplit(sub("\n$", "", out), "\n")[[1L]]
  expect_match(lines[1L], "^-- Joint posterior sampling \\(SAEM kernel\\) -+$")
  expect_true(all(nchar(lines) <= 81L))
  expect_length(lines, 5L)
  # The SMC and the learnt-map variants are recognised too.
  expect_identical(.ctmaParseSamplingStart(paste0("Sampling the marginal ",
    "posterior over population parameters by tempered SMC: 1000 particles ",
    "carried from the normal to the posterior, then 500 draws from each."))$kernel,
    "tempered SMC")
  expect_identical(.ctmaParseSamplingStart(paste0("Sampling the joint posterior ",
    "over parameters and the latent states through a learnt map: 2 chains, ",
    "learning the map first, then up to 4000 draws each."))$kernel, "learnt map")
})

test_that("other long engine messages are wrapped, short ones untouched", {
  withr::local_options(CoTiMA.verbose = 1)
  long <- paste(rep("engine", 30), collapse = " ")
  out <- say_text(.ctmaWithNativeNotices(message(long)))
  lines <- strsplit(sub("\n$", "", out), "\n")[[1L]]
  expect_gt(length(lines), 1L)
  expect_true(all(nchar(lines) <= 81L))
  expect_true(all(grepl("^  engine", lines[-1L])))
  expect_identical(say_text(.ctmaWithNativeNotices(message("short"))), "short\n")
  # A format the parser does not know still comes through, wrapped.
  odd <- paste("Sampling something new:", paste(rep("x", 30), collapse = " "))
  expect_match(say_text(.ctmaWithNativeNotices(message(odd))),
    "^Sampling something new: x")
  withr::local_options(CoTiMA.verbose = 0)
  expect_silent(.ctmaWithNativeNotices(message(saem_line)))
})

test_that(".ctmaNote and .ctmaProgress paste like message() and wrap", {
  withr::local_options(CoTiMA.verbose = 1)
  out <- say_text(.ctmaNote("Note: Effective Julia resource configuration: ",
    4, " Julia pool thread(s), and a long tail of text that needs wrapping ",
    "because it is far wider than the console frame of 81 characters."))
  lines <- strsplit(sub("\n$", "", out), "\n")[[1L]]
  expect_match(lines[1L], "^## Note: Effective Julia resource configuration: 4")
  expect_true(all(nchar(lines) <= 81L))
  expect_no_message(.ctmaProgress("Fit attempt ", 1, "/", 3))
  withr::local_options(CoTiMA.verbose = 2)
  expect_identical(say_text(.ctmaProgress("Fit attempt ", 1, "/", 3)),
    "-- Fit attempt 1/3\n")
})

# --- In-place progress display (0.18.2) -------------------------------------

warm_line <- function(done, chains = "", div = 0, phase = "warmup") {
  sprintf(paste0("\r  %s %5d/%-5d |   0.4/s | 38m 37s at this rate | ",
    "logp|u -16380.55 | depth  3.4 | div %d%s"), phase, done, 1000L, div,
    if (nzchar(chains)) paste0(" | chains ", chains) else "")
}

feed <- function(h, line) withCallingHandlers(
  message(line, appendLF = FALSE), message = function(m) h(m))

test_that("console capabilities follow the cli rules", {
  caps <- function(...) .ctmaConsoleCapabilities(..., interactive = TRUE,
    knitting = FALSE, sunk = FALSE)
  rs <- caps(env = c(RSTUDIO = "1"))
  expect_true(rs$dynamic)
  expect_false(rs$ansi)                       # no cursor movement in RStudio
  expect_identical(rs$console, "rstudio")
  # The RStudio terminal tab is a real terminal.
  term <- caps(env = c(RSTUDIO = "1", RSTUDIO_TERM = "abc", TERM = "xterm"),
    tty = TRUE)
  expect_true(term$dynamic)
  expect_identical(term$ansi, .Platform$OS.type == "unix" &&
    !identical(.Platform$GUI, "AQUA"))
  expect_false(caps(env = c(TERM = "dumb"), tty = TRUE)$ansi)
  expect_false(caps(env = c(TERM = "xterm", INSIDE_EMACS = "29"), tty = TRUE)$ansi)
  expect_false(caps(env = c(TERM = "xterm"), tty = FALSE)$dynamic)
  for (args in list(list(knitting = TRUE), list(sunk = TRUE),
      list(interactive = FALSE))) {
    x <- do.call(.ctmaConsoleCapabilities, c(list(env = c(RSTUDIO = "1"),
      tty = TRUE), modifyList(list(interactive = TRUE, knitting = FALSE,
      sunk = FALSE), args)))
    expect_false(x$dynamic)
    expect_false(x$ansi)
  }
})

test_that("the status line fits into 80 characters", {
  p <- .ctmaParseProgressLine(warm_line(7, "18 7 16 10", div = 4))
  line <- .ctmaFormatProgressLine(p)
  expect_identical(line, paste0("NUTS warm-up 7/1000 (fastest 18) | 0.4 it/s | ",
    "ETA 38m 37s | div(warm-up) 4"))
  expect_lte(nchar(line), 80L)
  long <- .ctmaParseProgressLine(paste0("sampling 12345/99999 | 1234.5/s | ",
    "2h 05m at this rate | logp -1234567.89 | depth 10.0 | div 12345 | chains ",
    "99999 12345 54321 11111"))
  expect_lte(nchar(.ctmaFormatProgressLine(long)), 80L)
})

test_that("warm-up divergences are labelled as usually harmless", {
  warm <- .ctmaFormatProgressBlock(.ctmaParseProgressLine(warm_line(7, div = 4)))
  expect_match(warm, "Divergent transitions +4 \\(warm-up, usually harmless\\)")
  samp <- .ctmaFormatProgressBlock(.ctmaParseProgressLine(
    warm_line(7, div = 4, phase = "sampling")))
  expect_match(samp, "Divergent transitions +4\n")
  expect_false(grepl("harmless", samp))
})

test_that("RStudio-like consoles get a status line and milestone blocks", {
  withr::local_options(CoTiMA.verbose = 1, CoTiMA.progress_style = "auto",
    CoTiMA.progress_interval = 15)
  now <- as.POSIXct("2026-12-16 13:39:41")
  h <- .ctmaProgressHandler(clock = function() now,
    capabilities = list(dynamic = TRUE, ansi = FALSE))
  first <- say_text(feed(h, warm_line(1)))
  expect_match(first, "^-- NUTS warm-up, update 13:39:41")      # phase start
  now <- now + 15
  second <- say_text(feed(h, warm_line(7, "18 7 16 10", div = 4)))
  expect_match(second, "^\rNUTS warm-up 7/1000 \\(fastest 18\\)")
  expect_false(grepl("\n", second, fixed = TRUE))              # overwritten line
  now <- now + 5
  expect_identical(say_text(feed(h, warm_line(8, "19 8 16 10"))), "")
  now <- now + 1
  quarter <- say_text(feed(h, warm_line(250, "300 250 280 270")))  # 25 %
  expect_match(quarter, "^\n-- NUTS warm-up, update")         # line ended first
  now <- now + 15
  say_text(feed(h, warm_line(260, "300 260 280 270")))
  # Another message ends the open status line before it is printed.
  other <- say_text(withCallingHandlers({
    attr(h, "interrupt")(); message("other")
  }, message = function(m) NULL))
  expect_identical(other, "\nother\n")
  # The phase change prints the finished warm-up and the new phase.
  now <- now + 15
  change <- say_text(feed(h, warm_line(5, "9 5 7 6", phase = "sampling")))
  expect_match(change, "-- NUTS warm-up finished 13:40:");
  expect_match(change, "1000 / 1000 iterations \\(100 %\\)")
  expect_match(change, "-- NUTS sampling, update")
  done <- say_text(withCallingHandlers(message("  sampling done in 9m 10s"),
    message = function(m) h(m)))
  expect_match(done, "-- NUTS sampling finished 13:4")
  expect_match(done, "-- NUTS sampling finished in 9m 10s\n$")
})

test_that("milestones are the start, each quarter and the end", {
  p <- function(d) .ctmaParseProgressLine(warm_line(d))
  expect_identical(vapply(c(0, 249, 250, 499, 500, 750, 999, 1000),
    function(d) .ctmaProgressQuarter(p(d)), integer(1L)),
    c(0L, 0L, 1L, 1L, 2L, 3L, 3L, 3L))
  withr::local_options(CoTiMA.verbose = 1, CoTiMA.progress_style = "auto")
  now <- as.POSIXct("2026-12-16 10:00:00")
  h <- .ctmaProgressHandler(clock = function() now,
    capabilities = list(dynamic = FALSE, ansi = FALSE))
  blocks <- 0L
  for (d in seq(1, 999, by = 7)) {
    now <- now + 15
    out <- say_text(feed(h, warm_line(d)))
    blocks <- blocks + lengths(regmatches(out, gregexpr("-- NUTS", out)))
  }
  expect_identical(blocks, 4L)       # start, 25 %, 50 %, 75 %; no 15 s output
  # Ending the fit without a closing line shows no invented "finished" block.
  expect_identical(say_text(attr(h, "finish")()), "")
})

test_that("terminals redraw the block in place", {
  withr::local_options(CoTiMA.verbose = 1, CoTiMA.progress_style = "auto")
  now <- as.POSIXct("2026-12-16 10:00:00")
  h <- .ctmaProgressHandler(clock = function() now,
    capabilities = list(dynamic = TRUE, ansi = TRUE))
  first <- say_text(feed(h, warm_line(1)))
  n <- length(strsplit(sub("\n$", "", first), "\n")[[1L]])
  now <- now + 15
  second <- say_text(feed(h, warm_line(7, "18 7 16 10")))
  expect_identical(substr(second, 1L, nchar(sprintf("\033[%dA\033[J", n))),
    sprintf("\033[%dA\033[J", n))
  now <- now + 3
  expect_identical(say_text(feed(h, warm_line(8))), "")
})

test_that("progress style 'none' shows nothing, unknown styles mean auto", {
  withr::local_options(CoTiMA.verbose = 1, CoTiMA.progress_style = "none")
  h <- .ctmaProgressHandler(capabilities = list(dynamic = TRUE, ansi = TRUE))
  expect_silent(feed(h, warm_line(1)))
  withr::local_options(CoTiMA.progress_style = "fancy")
  expect_identical(.ctmaProgressStyle(), "auto")
})
