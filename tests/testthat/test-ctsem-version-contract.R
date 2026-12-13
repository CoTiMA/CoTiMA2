# CoTiMA2 0.17.x is written against ctsem 4.x: it uses the native Julia
# backend (`backend=`, `intoverpop`, `optimcontrol`, `sampleControl`) and reads
# ctsem internals that ctsem 3.x does not have. The dependency declaration and
# the runtime assumptions therefore have to agree; otherwise the package
# installs cleanly against ctsem 3.x and fails only when a fit or a moderator
# plot is attempted. These tests are engine-free and cost milliseconds.

description_file <- function() {
  # Under R CMD check the tests run against the installed package, where the
  # source tree layout ("tests/testthat/../..") does not exist. `system.file()`
  # resolves to the source directory under pkgload::load_all() and to the
  # installed package under R CMD check, so both routes are tried.
  candidates <- c(
    testthat::test_path("..", "..", "DESCRIPTION"),
    system.file("DESCRIPTION", package = "CoTiMA2")
  )
  candidates <- candidates[nzchar(candidates) & file.exists(candidates)]
  if (!length(candidates)) return(NULL)
  candidates[[1L]]
}

declared_ctsem_minimum <- function() {
  path <- description_file()
  if (is.null(path)) return(NULL)
  description <- read.dcf(path)
  depends <- description[1L, "Depends"]
  match <- regmatches(
    depends, regexpr("ctsem \\(>= [0-9.]+\\)", depends)
  )
  if (!length(match)) return(NULL)
  sub("^ctsem \\(>= ([0-9.]+)\\)$", "\\1", match)
}

test_that("DESCRIPTION requires the ctsem generation CoTiMA2 is written for", {
  minimum <- declared_ctsem_minimum()
  expect_false(is.null(minimum))
  expect_gte(
    as.numeric_version(minimum), as.numeric_version("4.0.0")
  )
})

test_that("the installed ctsem satisfies the declared minimum", {
  skip_if_not_installed("ctsem")
  minimum <- declared_ctsem_minimum()
  expect_gte(
    as.numeric_version(as.character(utils::packageVersion("ctsem"))),
    as.numeric_version(minimum)
  )
})

test_that("the ctsem internals CoTiMA2 reads still exist", {
  skip_if_not_installed("ctsem")
  namespace <- asNamespace("ctsem")
  # .ctBackendPopArrays draws population matrices per posterior draw and is the
  # route behind the moderator tables and the conditional plot curves;
  # .ctBackendConstrained and .ctBackendSummary are read beside it. All are
  # internal to ctsem, so a ctsem release may rename them without notice.
  internals <- c(
    ".ctBackendPopArrays", ".ctBackendConstrained", ".ctBackendSummary"
  )
  for (internal in internals) {
    expect_true(
      exists(internal, envir = namespace, inherits = FALSE),
      info = internal
    )
  }
  # getparnames is the only ctsem::: call left in the package.
  expect_true(
    exists("getparnames", envir = namespace, inherits = FALSE),
    info = "getparnames"
  )
})

test_that("ctFit still accepts the arguments CoTiMA2 passes", {
  skip_if_not_installed("ctsem")
  used <- c(
    "datalong", "model", "backend", "optimcontrol", "sampleControl",
    "intoverpop", "stationary", "priors", "verbose", "cores"
  )
  expect_true(all(used %in% names(formals(ctsem::ctFit))))
})

test_that("the ctsem functions CoTiMA2 calls are still exported", {
  skip_if_not_installed("ctsem")
  exported <- c(
    "ctCollapse", "ctFit", "ctExtract", "ctDeintervalise", "ctWideToLong",
    "ctModel", "ctStanFit", "ctLongToWide", "ctIntervalise", "ctAddSamples",
    "ctSummaryMatrices", "ctStanDiscretePars"
  )
  namespace <- getNamespaceExports("ctsem")
  missing <- setdiff(exported, namespace)
  expect_identical(missing, character(0))
})
