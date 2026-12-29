## Category contrasts, cluster and moderator effects next to study effects.
## `catsToCompare` used to shift the compared values by max|x| + min|x|, which
## merged categories where 0 or negative values occurred. No estimation engine
## is needed: fit = FALSE.

contrast_fit <- function(first, ..., second = rev(first)) {
  local_mocked_bindings(
    .ctmaRequireCtsemJuliaLaplace = function() list(available = TRUE),
    .package = "CoTiMA2")
  e <- new.env()
  utils::data("CoTiMAInitFit_6", package = "CoTiMA2", envir = e)
  init <- e$CoTiMAInitFit_6
  for (i in seq_along(init$studyList)) {
    init$studyList[[i]]$moderators <- c(first[i], second[i])
  }
  utils::capture.output(out <- suppressWarnings(ctmaFit(
    ctmaInitFit = init, fit = FALSE, backend = "ctsemjulia",
    activeDirectory = paste0(tempdir(), "/"), ...)))
  out
}
quiet_fit <- function(...) suppressMessages(contrast_fit(...))

effects_on <- function(out, matrix = "DRIFT") {
  pars <- out$ctModel$pars
  pars <- pars[pars$matrix == matrix & !is.na(pars$param), ]
  effects <- as.matrix(pars[grep("^TI[0-9]+_effect$", names(pars))]) == "TRUE"
  dimnames(effects) <- list(pars$param, sub("_effect", "", colnames(effects)))
  effects
}

# The predictor part that remains for each category: equal rows mean equal
# effects. Categories share a row only if they are compared.
category_rows <- function(out, moderator = 1L) {
  entry <- out$moderatorCoding[[moderator]]
  dummies <- outer(entry$categories, entry$categories[-1L], `==`) * 1
  active <- colSums(effects_on(out)[, entry$predictors, drop = FALSE]) > 0
  rows <- apply(dummies[, active, drop = FALSE], 1L, paste, collapse = "")
  stats::setNames(rows, entry$categories)
}

test_that("a contrast restricts exactly the requested categories", {
  shape <- c(1, 1, 2, 3, 3, 2)
  cases <- list(
    list(values = c(0, 1, 2), compare = c(1, 2)),
    list(values = c(0, 1, 2), compare = c(2, 1)),
    list(values = c(0, 1, 2), compare = c(0, 1)),
    list(values = c(0, 1, 2), compare = c(0, 2)),
    list(values = c(1, 2, 3), compare = c(2, 3)),
    list(values = c(-1, 0, 1), compare = c(1, 0)),
    list(values = c(-1, 0, 1), compare = c(-1, 1)),
    list(values = c(-3, -1, 2), compare = c(-1, 2)),
    list(values = c(0, 1, 2), compare = c(0, 1, 2)))
  for (case in cases) {
    info <- paste(c(case$values, "|", case$compare), collapse = " ")
    out <- quiet_fit(case$values[shape], mod.number = 1, mod.type = "cat",
      catsToCompare = case$compare)
    rows <- category_rows(out)
    expect_setequal(names(rows), case$values)
    compared <- names(rows) %in% case$compare
    expect_length(unique(rows[compared]), 1L)
    expect_equal(length(unique(rows)), 1L + sum(!compared), info = info)
    expect_equal(as.numeric(out$moderatorCoding[[1]]$reference), case$values[shape],
      info = info)
    expect_null(out$moderatorCoding[[1]]$categoryMap)
    expect_equal(.ctmaPlotNativeCategoryValues(out, 1L), sort(case$values))
  }
})

test_that("shifted category values give the same data and model", {
  shape <- c(1, 1, 2, 3, 3, 2)
  zero <- quiet_fit(c(0, 1, 2)[shape], mod.number = 1, mod.type = "cat",
    catsToCompare = c(1, 2))
  one <- quiet_fit(c(1, 2, 3)[shape], mod.number = 1, mod.type = "cat",
    catsToCompare = c(2, 3))
  expect_equal(zero$data, one$data)
  expect_equal(zero$ctModel$pars, one$ctModel$pars)
  expect_equal(sum(effects_on(zero)[, c("TI6", "TI7")]), 4L)
})

test_that("contrasts of two categorical moderators stay separate", {
  first <- c(0, 0, 1, 2, 2, 1)
  second <- c(0, 1, 2, 0, 1, 2)
  for (selected in 1:2) {
    out <- quiet_fit(first, second = second, mod.number = 1:2, mod.type = "cat",
      modsToCompare = selected, catsToCompare = c(1, 2))
    expect_equal(lengths(lapply(out$moderatorCoding, `[[`, "predictors")), c(2L, 2L))
    expect_equal(length(unique(category_rows(out, selected))), 2L)
    expect_equal(length(unique(category_rows(out, 3L - selected))), 3L)
    expect_equal(as.numeric(out$moderatorCoding[[2]]$reference), second)
  }
})

test_that("invalid contrasts stop", {
  values <- c(1, 1, 2, 3, 3, 2)
  ask <- function(...) quiet_fit(values, mod.number = 1, mod.type = "cat", ...)
  expect_error(ask(catsToCompare = 2), "at least two")
  expect_error(ask(catsToCompare = c(1, 1)), "at least two")
  expect_error(ask(catsToCompare = c(1, 7)), "not available in the data: 7")
  expect_error(ask(catsToCompare = c(1, 2), transfMod = "(x - 2)^2"),
    "keeps the categories distinct")
  expect_error(ask(catsToCompare = c(1, 2), driftsToCompare = "V1toV3"),
    "None of the drift effects")
  # Reversing the order of the categories does not change what is compared.
  out <- ask(catsToCompare = c(1, 2), transfMod = "-x")
  rows <- category_rows(out)
  expect_equal(rows[["-1"]], rows[["-2"]])
  expect_false(rows[["-1"]] == rows[["-3"]])
})

test_that("a category of a single study is reported, not refused", {
  withr::local_options(CoTiMA.verbose = 1)
  expect_message(out <- contrast_fit(c(1, 1, 2, 3, 2, 2), mod.number = 1,
    mod.type = "cat", mod.names = "Measure"), "Measure: 3")
  expect_true(all(effects_on(out)[, c("TI6", "TI7")]))
})

test_that("moderators and clusters leave study-varying drift effects alone", {
  values <- c(1, 1, 2, 3, 3, 2)
  design_is_identified <- function(out) {
    data <- as.data.frame(out$data)
    data <- unique(data[grep("^TI[0-9]+$", names(data))])
    for (matrix in c("DRIFT", "DIFFUSION", "T0VAR")) {
      effects <- effects_on(out, matrix)
      for (i in seq_len(nrow(effects))) {
        used <- as.matrix(data[colnames(effects)[effects[i, ]]])
        expect_equal(qr(cbind(1, used))$rank, 1L + ncol(used))
      }
    }
  }
  withr::local_options(CoTiMA.verbose = 1)
  expect_message(out <- contrast_fit(values, mod.number = 1, mod.type = "cat",
    invariantDrift = "V1toV2"), "left out")
  effects <- effects_on(out)
  expect_equal(rowSums(effects[, c("TI6", "TI7")])[["V1toV2"]], 2)
  expect_equal(sum(effects[, c("TI6", "TI7")]), 2)
  design_is_identified(out)

  expect_error(quiet_fit(values, mod.number = 1, mod.type = "cat",
    invariantDrift = "V1toV2", moderatedDrift = c("V1toV2", "V2toV1")), "V2toV1")
  expect_error(quiet_fit(values, mod.number = 1, mod.type = "cat",
    invariantDrift = "none"), "not identified")

  cluster <- c(1, 1, 2, 2, 3, 3)
  design_is_identified(quiet_fit(values, cluster = cluster))
  out <- quiet_fit(values, cluster = cluster, invariantDrift = "V1toV2")
  expect_equal(sum(effects_on(out)[, c("TI6", "TI7")]), 2)
  design_is_identified(out)
})
