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
    "'study' = 2 exceeds the 1 stored engine fit")

  # a per-study list holds one fit per primary study
  per_study <- structure(list(
    studyFitList = list(.range_fit(1L), .range_fit(2L)),
    studyList = list(list(originalStudyNo = 1), list(originalStudyNo = 2))),
    class = "CoTiMAFit")
  expect_identical(.ctmaJuliaExtractFit(per_study, study = 2L)$stanfit$rawest, 2)
  expect_error(.ctmaJuliaExtractFit(per_study, study = 3L),
    "'study' = 3 exceeds the 2 stored engine fit")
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
