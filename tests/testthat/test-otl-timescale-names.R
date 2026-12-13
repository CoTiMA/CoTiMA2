## Open items from HANDOVER-20261212, section 5, item 5:
##   (a) a native OTL test with scaleTime != 1,
##   (b) OTL matrices without dimnames,
##   (c) continuous moderators are standardised case-weighted (documentation).
## The numerical core lives in R/ctmaNativeOTL.R and is shared by both
## backends, so these tests need no engine.

test_that("the optimal time lag follows a time scale other than one", {
  # With DRIFT = [[-1, 1], [0, -1]] the cross effect is t * exp(-t), which
  # peaks at t = 1. A time scale of 2 means the engine estimates the drift per
  # scaled time unit, so the drift on the original scale is doubled:
  # expm(t * 2 * DRIFT)[1, 2] = 2 t exp(-2 t) peaks at t = 0.5.
  drift <- matrix(c(-1, 1, 0, -1), 2, 2, byrow = TRUE)
  fit <- list(ctsemjulia_diagnostics =
                list(population_matrices = list(DRIFT = drift)))
  setup <- list(studyList = list(list(delta_t = 2), list(delta_t = 4)),
                argumentList = list(scaleTime = 2, digits = 4))

  otl <- .ctmaNativeOptimalTimeLag(fit, setup)

  expect_equal(otl$opt.lag.orig.time[1, 2], 0.5)
  # The fitted-time duplicate is the original lag times the time scale, i.e.
  # the same physical lag expressed in fitted units.
  expect_equal(otl$opt.lag.scaled.time[1, 2], 1)
  expect_equal(otl$opt.lag.scaled.time, otl$opt.lag.orig.time * 2)
  # The peak value is invariant under the time scale.
  expect_equal(otl$max.effects[1, 2], round(2 * 0.5 * exp(-2 * 0.5), 4))
})

test_that("the optimal time lag matrices carry the latent variable names", {
  drift <- matrix(c(-1, 1, 0, -1), 2, 2, byrow = TRUE)
  names <- c("V1", "V2")

  point <- .ctmaOptimalTimeLag(drift, seq(0, 3, 0.1), 2L, 4, latentNames = names)

  expect_identical(dimnames(point$optimalCrossLag), list(names, names))
  expect_identical(dimnames(point$maxCrossEffect), list(names, names))
  # Without explicit names the CoTiMA convention V1, V2, ... applies.
  unnamed <- .ctmaOptimalTimeLag(drift, seq(0, 3, 0.1), 2L)
  expect_identical(dimnames(unnamed$optimalCrossLag), list(names, names))
  # Inconsistent names are rejected instead of being silently dropped.
  expect_error(.ctmaOptimalTimeLag(drift, seq(0, 3, 0.1), 2L, 4,
                                   latentNames = "V1"),
               "latentNames")
  expect_error(.ctmaOptimalTimeLag(drift, seq(0, 3, 0.1), 2L, 4,
                                   latentNames = c("V1", "V1")),
               "latentNames")
})

test_that("native optimal time lags take the names from the setup model", {
  drift <- matrix(c(-1, 1, 0, -1), 2, 2, byrow = TRUE)
  fit <- list(ctsemjulia_diagnostics =
                list(population_matrices = list(DRIFT = drift)))
  setup <- list(studyList = list(list(delta_t = 2)),
                # The stored model appends the random-intercept latents.
                ctModel = list(latentNames = c("V1", "V2", "V1_cint", "V2_cint")),
                argumentList = list(scaleTime = 1, digits = 4))

  otl <- .ctmaNativeOptimalTimeLag(fit, setup)

  expect_identical(dimnames(otl$opt.lag.orig.time), list(c("V1", "V2"),
                                                         c("V1", "V2")))
  expect_identical(dimnames(otl$max.effects), list(c("V1", "V2"),
                                                   c("V1", "V2")))
})

test_that("native optimal time lags fall back to the drift dimnames and then to V names", {
  drift <- matrix(c(-1, 1, 0, -1), 2, 2, byrow = TRUE)
  dimnames(drift) <- list(c("X", "Y"), c("X", "Y"))
  fit <- list(ctsemjulia_diagnostics =
                list(population_matrices = list(DRIFT = drift)))
  setup <- list(studyList = list(list(delta_t = 2)),
                argumentList = list(scaleTime = 1, digits = 4))

  otl <- .ctmaNativeOptimalTimeLag(fit, setup)
  expect_identical(dimnames(otl$opt.lag.orig.time), list(c("X", "Y"),
                                                         c("X", "Y")))

  unnamedDrift <- matrix(c(-1, 1, 0, -1), 2, 2, byrow = TRUE)
  fit$ctsemjulia_diagnostics$population_matrices$DRIFT <- unnamedDrift
  otl <- .ctmaNativeOptimalTimeLag(fit, setup)
  expect_identical(dimnames(otl$opt.lag.orig.time), list(c("V1", "V2"),
                                                         c("V1", "V2")))
})

test_that("the pooled wrapper keeps the effect names in the summary", {
  drift <- matrix(c(-1, 1, 0, -1), 2, 2, byrow = TRUE)
  native <- structure(
    list(summary = list(loglik = -10, minus2ll = 20, n.parameters = 4L),
         ctsemjulia_diagnostics = list(population_matrices = list(DRIFT = drift))),
    class = "ctJuliaFit"
  )
  setup <- list(
    ctModel = list(n.latent = 2L, latentNames = c("V1", "V2")),
    argumentList = list(scaleTime = 1, activeDirectory = tempdir(), digits = 4),
    statisticsList = list(allDeltas = list(1, 2))
  )

  fit <- .ctmaWrapPooledJuliaFit(native, setup)

  expect_identical(dimnames(fit$summary$opt.lag.orig.time),
                   list(c("V1", "V2"), c("V1", "V2")))
  expect_identical(dimnames(fit$summary$opt.lag.scaled.time),
                   list(c("V1", "V2"), c("V1", "V2")))
  expect_identical(dimnames(fit$summary$max.effects),
                   list(c("V1", "V2"), c("V1", "V2")))
})

test_that("?ctmaFit documents the case-weighted moderator standardisation", {
  # The scaleMod item has to state that the standardisation runs over the
  # person rows of the wide data, so studies with more persons weigh more.
  # Read the source tree first: an installed CoTiMA2 in the library may be an
  # older build whose Rd text would mask a missing documentation change.
  path <- testthat::test_path("..", "..", "man", "ctmaFit.Rd")
  text <- if (file.exists(path)) {
    paste(readLines(path, warn = FALSE), collapse = " ")
  } else {
    rd <- tryCatch(tools::Rd_db("CoTiMA2"), error = function(e) NULL)
    skip_if_not(!is.null(rd) && !is.null(rd[["ctmaFit.Rd"]]),
                "ctmaFit.Rd not reachable")
    paste(capture.output(tools::Rd2txt(rd[["ctmaFit.Rd"]])), collapse = " ")
  }
  text <- gsub("[[:space:]]+", " ", text)

  # The argument description starts with \item{scaleMod}; the usage block and
  # the transfMod item also mention the name.
  hit <- regexpr("\\\\item\\{scaleMod\\}", text)
  item <- if (hit > 0) {
    substr(text, hit, min(nchar(text), hit + 700L))
  } else {
    text
  }
  expect_match(item, "person", ignore.case = TRUE)
  expect_match(item, "weight", ignore.case = TRUE)
})
test_that("ctmaOTL labels the optimal time lag matrices", {
  drift <- matrix(c(-1, 1, 0, -1), 2, 2, byrow = TRUE)
  dimnames(drift) <- list(c("A", "B"), c("A", "B"))

  res <- suppressMessages(ctmaOTL(driftMat = drift, timeRange = seq(0, 3, 0.1)))

  expect_identical(dimnames(res$optimalCrossLag), list(c("A", "B"), c("A", "B")))
  expect_identical(dimnames(res$maxCrossEffect), list(c("A", "B"), c("A", "B")))

  unnamed <- matrix(c(-1, 1, 0, -1), 2, 2, byrow = TRUE)
  res2 <- suppressMessages(ctmaOTL(driftMat = unnamed, timeRange = seq(0, 3, 0.1)))
  expect_identical(dimnames(res2$optimalCrossLag), list(c("V1", "V2"),
                                                        c("V1", "V2")))
})

test_that("ctmaOTL labels the draw-based intervals", {
  drift <- matrix(c(-1, 1, 0, -1), 2, 2, byrow = TRUE)
  draws <- array(0, c(20L, 2L, 2L))
  for (i in seq_len(20L)) draws[i, , ] <- drift * (1 + (i - 10) / 100)

  res <- suppressMessages(ctmaOTL(driftMat = draws, timeRange = seq(0, 3, 0.1),
                                  CI = TRUE))

  expect_identical(dimnames(res$optimalCrossLagCI)[[3L]],
                   c("lower", "median", "upper"))
  expect_identical(dimnames(res$optimalCrossLagCI)[[1L]], c("V1", "V2"))
  expect_identical(dimnames(res$maxCrossEffectCI)[[2L]], c("V1", "V2"))
})

