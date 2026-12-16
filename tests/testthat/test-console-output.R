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
