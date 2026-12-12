## .ctmaJuliaExtractFit() resolves every shape of studyFitList through
## ctmaStudyFitLayout.R. A study number beyond the stored fits used to fall
## through to the structural fallback and silently return the first fit; it must
## fail instead. The per-study detection must not rely on a bare length
## comparison, because a nested CoTiMA object can have as many fields as there
## are studies.

.range_fit <- function(id = 1L) {
  structure(list(standata = list(id = id),
    stanfit = list(rawest = as.numeric(id))), class = "ctJuliaFit")
}

test_that("an out-of-range study is rejected instead of silently resolved", {
  # a pooled fit holds exactly one engine fit
  pooled <- structure(list(studyFitList = .range_fit(1L)),
    class = "CoTiMAPooledJuliaFit")
  expect_identical(.ctmaJuliaExtractFit(pooled, study = 1L)$stanfit$rawest, 1)
  expect_error(.ctmaJuliaExtractFit(pooled, study = 2L),
    "'study' = 2 exceeds the 1 study slot")

  # a per-study list holds one fit per primary study
  per_study <- structure(list(
    studyFitList = list(.range_fit(1L), .range_fit(2L)),
    studyList = list(list(originalStudyNo = 1), list(originalStudyNo = 2))),
    class = "CoTiMAFit")
  expect_identical(.ctmaJuliaExtractFit(per_study, study = 2L)$stanfit$rawest, 2)
  expect_error(.ctmaJuliaExtractFit(per_study, study = 3L),
    "'study' = 3 exceeds the 2 study slot")
})

test_that("a non-positive study number is still rejected", {
  pooled <- structure(list(studyFitList = .range_fit(1L)),
    class = "CoTiMAPooledJuliaFit")
  expect_error(.ctmaJuliaExtractFit(pooled, study = 0L), "positive integer")
  expect_error(.ctmaJuliaExtractFit(pooled, study = NA), "positive integer")
})

test_that("per-study detection does not rely on a length comparison", {
  per_study <- structure(list(
    studyFitList = list(.range_fit(1L), .range_fit(2L)),
    studyList = list(list(originalStudyNo = 1), list(originalStudyNo = 2))),
    class = "CoTiMAFit")
  expect_true(.ctmaStudyFitIsPerStudy(per_study))

  # A nested container with exactly as many fields as there are studies would
  # have passed the old length test.
  nested <- structure(list(
    studyFitList = list(
      studyFitList = list(.range_fit(1L)),
      studyList = list(list(originalStudyNo = 1))),
    studyList = list(list(originalStudyNo = 1), list(originalStudyNo = 2))),
    class = "CoTiMAFit")
  expect_length(nested$studyFitList, 2L)
  expect_length(nested$studyList, 2L)
  expect_false(.ctmaStudyFitIsPerStudy(nested))

  # A failed study may leave an empty slot; that is still a per-study list.
  partial <- structure(list(
    studyFitList = list(.range_fit(1L), NULL),
    studyList = list(list(originalStudyNo = 1), list(originalStudyNo = 2))),
    class = "CoTiMAFit")
  expect_true(.ctmaStudyFitIsPerStudy(partial))
})

## Night review of 2026-12-12 (finding 2): .ctmaStudyFitCandidates() dropped the
## empty slots of a per-study list, so every later study moved down by one.
## With studyFitList = list(fit1, NULL, fit3, fit4), study = 3 returned study 4,
## study = 4 failed as out of range, and an in-range empty slot fell back to
## study 1 without notice. Study k must always resolve to slot k.

.gappy <- function(empty = NULL) {
  fits <- list(.range_fit(1L), empty, .range_fit(3L), .range_fit(4L))
  structure(list(studyFitList = fits,
    studyList = lapply(1:4, function(i) list(originalStudyNo = i))),
    class = "CoTiMAFit")
}

test_that("a study behind an empty slot resolves to its own fit", {
  x <- .gappy()
  for (k in c(1L, 3L, 4L)) {
    expect_identical(.ctmaJuliaExtractFit(x, study = k)$stanfit$rawest,
      as.numeric(k))
    expect_identical(.ctmaResolveStudyFit(x, k)$stanfit$rawest, as.numeric(k))
  }
  # the bare extracted list keeps its positions as well
  bare <- x$studyFitList
  expect_identical(.ctmaJuliaExtractFit(bare, study = 3L)$stanfit$rawest, 3)
  expect_identical(.ctmaResolveStudyFit(bare, 4L)$stanfit$rawest, 4)
})

test_that("an empty slot is an error, not a silent substitute", {
  x <- .gappy()
  expect_error(.ctmaJuliaExtractFit(x, study = 2L),
    "'study' = 2 has no stored engine fit.*study 1, 3, 4")
  expect_null(.ctmaResolveStudyFit(x, 2L))
  expect_error(.ctmaJuliaExtractFit(x, study = 5L),
    "'study' = 5 exceeds the 4 study slot\\(s\\) of studyFitList \\(3 with")
  expect_null(.ctmaResolveStudyFit(x, 5L))
})

test_that("a reference_only placeholder counts as an empty slot", {
  x <- .gappy(empty = list(reference_only = TRUE, originalStudyNo = 2))
  expect_identical(.ctmaJuliaExtractFit(x, study = 3L)$stanfit$rawest, 3)
  expect_error(.ctmaJuliaExtractFit(x, study = 2L), "has no stored engine fit")
})

test_that("the exported ctmaJuliaFit() passes the study through unchanged", {
  x <- .gappy()
  expect_identical(.ctmaJuliaPrepareInput(x, study = 3L)$fit$stanfit$rawest, 3)
  expect_error(.ctmaJuliaPrepareInput(x, study = 2L), "has no stored engine fit")
})

test_that("callers without a study still get a structural template", {
  # Internal callers that only need the model structure omit 'study'.
  x <- .gappy()
  x$studyFitList[1L] <- list(NULL)
  expect_identical(.ctmaJuliaExtractFit(x)$stanfit$rawest, 3)
  # the list of candidates is unchanged: only stored fits, in order
  expect_identical(vapply(.ctmaStudyFitCandidates(.gappy()),
    function(f) f$stanfit$rawest, numeric(1)), c(1, 3, 4))
})
