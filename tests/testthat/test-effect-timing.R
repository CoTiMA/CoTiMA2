## Optimal time lag (OTL), half-time of emergence (HTE) and half-time of decay
## (HTD). The numerical core is R/ctmaEffectTiming.R. Drift matrices are written
## row by row: rows are the affected, columns the causing constructs.

.drift <- function(...) {
  x <- c(...)
  matrix(x, sqrt(length(x)), byrow = TRUE)
}
.quiet_otl <- function(...) {
  utils::capture.output(res <- suppressMessages(ctmaOTL(...)))
  res
}

test_that("t * exp(-t) reproduces the analytical characteristics", {
  # f = 1/2 max on both sides of t = 1: t * exp(1 - t) = 1/2.
  half <- function(lower, upper) uniroot(function(t) t * exp(1 - t) - .5,
    c(lower, upper), tol = 1e-13)$root
  res <- .ctmaEffectTiming(.drift(-1, 0, 1, -1), from = 1, to = 2)
  expect_equal(res$otl, 1, tolerance = 1e-9)
  expect_equal(res$max, exp(-1), tolerance = 1e-9)
  expect_equal(res$hte, half(0, 1), tolerance = 1e-9)
  expect_equal(res$htd, half(1, 9) - 1, tolerance = 1e-9)
  # Sign: a negative effect has the same timing and a negative maximum.
  neg <- .ctmaEffectTiming(.drift(-1, 0, -1, -1), from = 1, to = 2)
  expect_equal(neg$max, -exp(-1), tolerance = 1e-9)
  expect_equal(neg[c("otl", "hte", "htd")], res[c("otl", "hte", "htd")])
})

test_that("two distinct rates reproduce the closed-form optimum", {
  # f = b (exp(-p t) - exp(-q t)) / (q - p), OTL = log(q / p) / (q - p)
  p <- .2; q <- .9; b <- .3
  res <- .ctmaEffectTiming(.drift(-p, 0, b, -q), 1, 2)
  otl <- log(q / p) / (q - p)
  f <- function(t) b * (exp(-p * t) - exp(-q * t)) / (q - p)
  expect_equal(res$otl, otl, tolerance = 1e-9)
  expect_equal(res$max, f(otl), tolerance = 1e-9)
  expect_equal(f(res$hte), f(otl) / 2, tolerance = 1e-9)
  expect_equal(f(res$otl + res$htd), f(otl) / 2, tolerance = 1e-9)
})

test_that("both directions of a two-construct system share their timing", {
  table <- .ctmaTimingTable(.drift(-.6, -.2, .35, -.45))
  expect_equal(table$effect, c("V1 -> V2", "V2 -> V1"))
  for (key in c("otl", "hte", "htd")) expect_equal(table[[key]][1], table[[key]][2])
  expect_equal(sign(table$max), c(1, -1))
})

test_that("an effect through a third construct is found, an absent one is zero", {
  chain <- .drift(-.2, 0, 0,  .3, -.4, 0,  0, .3, -.3)
  through <- .ctmaEffectTiming(chain, 1, 3)
  expect_equal(through$status, "ok")
  expect_equal(through$otl, 10 * log(2), tolerance = 1e-8)
  expect_equal(through$max, .28125, tolerance = 1e-8)
  back <- .ctmaEffectTiming(chain, 3, 1)
  expect_equal(back$status, "zero")
  expect_equal(back$max, 0)
  expect_true(is.na(back$otl) && is.na(back$hte) && is.na(back$htd))
  # The established lag matrix used to be NA for the indirect effect.
  point <- .ctmaOptimalTimeLag(chain, seq(0, 6, .1), 3L)
  expect_equal(point$optimalCrossLag[3, 1], 10 * log(2), tolerance = 1e-5)
  expect_equal(point$maxCrossEffect[3, 1], round(.28125, 4))
})

test_that("damped oscillations use the first and global maximum", {
  # f = exp(-d t) sin(w t): maximum at atan(w / d) / w.
  d <- .05; w <- 1
  res <- .ctmaEffectTiming(.drift(-d, w, -w, -d), from = 2, to = 1)
  f <- function(t) exp(-d * t) * sin(w * t)
  expect_equal(res$otl, atan(w / d) / w, tolerance = 1e-9)
  expect_equal(f(res$hte), f(res$otl) / 2, tolerance = 1e-9)
  expect_equal(f(res$otl + res$htd), f(res$otl) / 2, tolerance = 1e-9)
  # |f| exceeds one half again later; HTD is the first time.
  expect_lt(res$otl + res$htd, pi / w)
  # Weak damping leaves a second lobe that is almost as large.
  weak <- .ctmaEffectTiming(.drift(-.001, 1, -1, -.001), 2, 1)
  expect_lt(weak$otl, 2)
  expect_true(weak$competing)
  # Practically undamped systems are reported as such, not searched forever.
  expect_equal(.ctmaEffectTiming(.drift(-1e-6, 1, -1, -1e-6), 2, 1)$status, "failed")
  expect_false(res$competing)
})

test_that("a sign change is handled through the absolute size", {
  # Early negative direct effect, later and larger positive effect via V2.
  drift <- .drift(-.1, 0, 0,  .5, -.1, 0,  -.3, .3, -.5)
  t <- seq(0, 120, by = .002)
  e <- eigen(drift)
  # The eigenvalue -.1 is double, so use the matrix exponential of one step.
  step <- OpenMx::expm(drift * .002)
  state <- c(1, 0, 0); f <- numeric(length(t))
  for (k in seq_along(t)[-1]) { state <- step %*% state; f[k] <- state[3] }
  res <- .ctmaEffectTiming(drift, 1, 3)
  at <- which.max(abs(f)); half <- abs(f[at]) / 2
  expect_true(any(f < -.01) && f[at] > 0)
  expect_equal(res$otl, t[at], tolerance = 1e-3)
  expect_equal(res$hte, t[which(abs(f) >= half)[1]], tolerance = 1e-2)
  expect_equal(res$htd, t[at - 1 + which(abs(f[at:length(f)]) <= half)[1]] - t[at],
    tolerance = 1e-2)
})

test_that("time scales that differ by orders of magnitude are resolved", {
  fast <- 1000; slow <- 1e-4
  res <- .ctmaEffectTiming(.drift(-slow, 0, 1, -fast), 1, 2)
  otl <- log(fast / slow) / (fast - slow)
  expect_equal(res$otl, otl, tolerance = 1e-7)
  expect_equal(res$htd, log(2) / slow, tolerance = 1e-4)
})

test_that("random systems agree with a dense grid", {
  set.seed(20261229)
  for (k in 1:40) {
    n <- sample(2:5, 1)
    A <- matrix(rnorm(n^2, 0, .5), n)
    A <- A - diag(max(Re(eigen(A)$values)) + runif(1, .1, 1), n)
    e <- eigen(A)
    t <- seq(0, 40 / min(-Re(e$values)), length.out = 40001)
    f <- Re(exp(outer(t, e$values)) %*% (e$vectors[2, ] * solve(e$vectors)[, 1]))
    at <- which.max(abs(f)); half <- abs(f[at]) / 2
    res <- .ctmaEffectTiming(A, 1, 2)
    expect_equal(res$status, "ok")
    expect_lt(abs(res$otl - t[at]), 3 * t[2])
    expect_lt(abs(res$hte - t[which(abs(f) >= half)[1]]), 3 * t[2])
    expect_lt(abs(res$htd - (t[at - 1 + which(abs(f[at:40001]) <= half)[1]] - t[at])),
      4 * t[2])
  }
})

test_that("unstable, marginal and invalid systems give a reason, not a number", {
  unstable <- .ctmaEffectTiming(.drift(.1, .2, .1, -.5), 1, 2)
  expect_equal(unstable$status, "unstable")
  expect_true(is.na(unstable$otl) && is.na(unstable$max))
  # A random walk as the source: the effect rises towards a limit.
  expect_equal(.ctmaEffectTiming(.drift(0, 0, .3, -.5), 1, 2)$status, "unstable")
  expect_equal(.ctmaEffectTiming(.drift(-1, NA, 1, -1), 1, 2)$status, "invalid")
  expect_match(.ctmaTimingTable(.drift(.1, .2, .1, -.5))$note, "not stable", all = TRUE)
  # The established matrix must not return the last grid point.
  point <- .ctmaOptimalTimeLag(.drift(.1, .2, .1, -.5), seq(0, 12, .1), 2L)
  expect_true(all(is.na(point$optimalCrossLag)))
})

test_that("constant random-intercept states change nothing and are not reported", {
  A <- .drift(-.6, -.2, .35, -.45)
  big <- rbind(cbind(A, diag(2)), matrix(0, 2, 4))
  names <- c("V1", "V2", "V1_cint", "V2_cint")
  expect_equal(.ctmaEffectTiming(big, 1, 2), .ctmaEffectTiming(A, 1, 2))
  expect_equal(.ctmaTimingConstructs(names, 4L), 2L)
  expect_equal(.ctmaTimingConstructs(c("V1", "V2"), 2L), 2L)
  fit <- list(ctsemjulia_diagnostics = list(population_matrices = list(DRIFT = big)))
  setup <- list(studyList = list(list(delta_t = 2)), ctModel = list(latentNames = names),
    argumentList = list(scaleTime = 1, digits = 4))
  otl <- .ctmaNativeOptimalTimeLag(fit, setup)
  expect_equal(dimnames(otl$opt.lag.orig.time), list(names[1:2], names[1:2]))
})

test_that("a higher-order state counts as part of the path", {
  # V1 -> V2 where V2 follows a damped second-order process with auxiliary V3.
  A <- .drift(-.3, 0, 0,  0, 0, 1,  .4, -.5, -.9)
  table <- .ctmaTimingTable(A, n.latent = 2L)
  expect_equal(nrow(table), 2L)
  expect_equal(table$status, c("ok", "zero"))
  f <- function(t) OpenMx::expm(A * t)[2, 1]
  best <- optimize(function(t) abs(f(t)), c(0, 20), maximum = TRUE, tol = 1e-9)
  expect_equal(table$otl[1], best$maximum, tolerance = 1e-5)
})

test_that("draws are evaluated jointly and unusable draws are counted", {
  set.seed(1)
  A <- .drift(-.6, -.2, .35, -.45)
  draws <- array(NA_real_, c(60, 2, 2))
  for (k in 1:60) draws[k, , ] <- A + rnorm(4, 0, .02)
  table <- .ctmaTimingTable(A, draws, confidence = .9)
  own <- vapply(1:60, function(k) .ctmaEffectTiming(draws[k, , ], 1, 2)$htd, 1)
  expect_equal(c(table$htd_lower[1], table$htd_median[1], table$htd_upper[1]),
    unname(quantile(own, c(.05, .5, .95))))
  expect_equal(table$computable, c(1, 1))
  expect_equal(table$note, c("", ""))

  draws[1:15, 1, 1] <- 1  # unstable draws
  table <- .ctmaTimingTable(A, draws)
  expect_equal(table$computable, c(.75, .75))
  expect_match(table$note, "75% of the draws", all = TRUE)

  zero <- draws[16:60, , ]
  zero[, 2, 1] <- rnorm(45, 0, .02)
  table <- .ctmaTimingTable(.drift(-.6, -.2, .001, -.45), zero)
  expect_match(table$note[1], "sign of the maximum effect uncertain")
})

test_that("lags beyond the longest observed interval are named", {
  table <- .ctmaTimingTable(.drift(-1, 0, 1, -1), longest = 2)
  expect_match(table$note[1], "OTL + HTD beyond the longest", fixed = TRUE)
  expect_false(grepl("OTL and", table$note[1]))
  expect_equal(.ctmaTimingTable(.drift(-1, 0, 1, -1), longest = 5)$note[1], "")
})

test_that("ctmaOTL works without a grid and warns at a grid boundary", {
  A <- .drift(-.05, 0, .1, -.05)  # OTL = 20
  res <- .quiet_otl(driftMat = A)
  expect_equal(res$optimalCrossLag[2, 1], 20)
  expect_s3_class(res$effect.timing, "ctmaEffectTiming")
  expect_warning(res <- .quiet_otl(driftMat = A, timeRange = seq(0, 6, .5)),
    "upper boundary.*20")
  # An explicit grid keeps its established meaning.
  expect_equal(res$optimalCrossLag[2, 1], 6)
  expect_equal(res$effect.timing$otl[1], 20, tolerance = 1e-8)
  expect_error(.quiet_otl(driftMat = A, mod.values = 1), "moderated fit")
})

test_that("ctmaOTL intervals agree between matrices and table", {
  set.seed(2)
  draws <- array(NA_real_, c(40, 2, 2))
  for (k in 1:40) draws[k, , ] <- .drift(-.6, -.2, .35, -.45) + rnorm(4, 0, .02)
  res <- .quiet_otl(driftMat = draws, CI = TRUE, digits = 8)
  timing <- res$effect.timing
  expect_equal(unname(res$optimalCrossLagCI[2, 1, ]),
    c(timing$otl_lower[1], timing$otl_median[1], timing$otl_upper[1]), tolerance = 1e-6)
  # The established interval describes the absolute, the table the signed maximum.
  expect_equal(unname(res$maxCrossEffectCI[1, 2, "lower"]), -timing$max_upper[2],
    tolerance = 1e-6)
})

.native_timing_fit <- function(scaleTime = 1, draws = TRUE) {
  A <- .drift(-1, 0, -1, -1)
  native <- list(summary = list(loglik = -10, minus2ll = 20, n.parameters = 4L),
    ctsemjulia_diagnostics = list(population_matrices = list(DRIFT = A)))
  if (draws) native$transformedpars <- list(flat = vapply(1:30, function(k)
    as.numeric(A * (1 + k / 300)), numeric(4)), layout = data.frame(
      matrix = "DRIFT", nrow = 2, ncol = 2, offset = 0))
  class(native) <- "ctJuliaFit"
  # The minimal engine object has no summary of its own; the wrapper says so.
  suppressWarnings(.ctmaWrapPooledJuliaFit(native, list(
    ctModel = list(n.latent = 2L, latentNames = c("V1", "V2")),
    argumentList = list(scaleTime = scaleTime, activeDirectory = tempdir(), digits = 4),
    statisticsList = list(allDeltas = list(1, 2)))))
}

test_that("the summary table is signed, in original time and keeps old fields", {
  fit <- .native_timing_fit(scaleTime = 2)
  answer <- .ctmaAddEffectTiming(fit$summary, fit)
  table <- answer$effect.timing
  expect_equal(table$otl[1], .5, tolerance = 1e-8)
  expect_equal(table$max[1], -exp(-1), tolerance = 1e-8)
  expect_true(all(c("otl_lower", "htd_upper", "computable") %in% names(table)))
  expect_equal(setdiff(names(answer), names(fit$summary)), "effect.timing")
  expect_equal(match("effect.timing", names(answer)),
    match("max.effects", names(answer)) + 1L)
  expect_equal(fit$summary$max.effects[2, 1], round(exp(-1), 4))
  # Without draws there are no intervals, and the table says so.
  plain <- .native_timing_fit(draws = FALSE)
  table <- .ctmaTimingSummary(plain)
  expect_false("otl_lower" %in% names(table))
  expect_output(print(table), "no intervals are available")
  expect_output(print(table), "identical in both directions")
  # Results without an OTL stay untouched.
  expect_identical(.ctmaAddEffectTiming(list(a = 1), list(summary = list(a = 1))),
    list(a = 1))
})

test_that("summary() of a Stan-type fit prints the table", {
  fit <- structure(list(n.latent = 2L, n.studies = 1L,
    modelResults = list(DRIFT = c(-1, 0, 1, -1)),
    argumentList = list(scaleTime = 1, digits = 4),
    summary = list(estimates = matrix(1), opt.lag.orig.time = matrix(c(NA, 1, NA, NA), 2),
      max.effects = matrix(c(NA, .3679, NA, NA), 2))), class = "CoTiMAFit")
  out <- capture.output(res <- suppressMessages(summary(fit)))
  expect_true(any(grepl("HTE", out)))
  expect_equal(res$effect.timing$hte[1], .2319610, tolerance = 1e-6)
})

test_that("a column selection of the table prints as a data frame", {
  table <- .ctmaTimingClass(.ctmaTimingTable(.drift(-1, 0, 1, -1)))
  expect_output(print(table), "0.23")
  expect_output(print(table[, c("effect", "otl")]), "otl")
})

test_that("timing at moderator values uses the plotting evaluator", {
  local_mocked_bindings(
    .ctmaPlotIsNativePooled = function(...) TRUE,
    .ctmaPlotNativePooled = function(...) list(modelResults = list(
      MODconditional = function(values, draws = FALSE) lapply(values, function(v) {
        A <- .drift(-1, 0, 1, -1) * (1 + v)
        if (!draws) return(A)
        aperm(vapply(1:20, function(k) A * (1 + k / 200), A), c(3, 1, 2))
      }))))
  fit <- .native_timing_fit()
  fit$modelResults <- list(DRIFT = c(-1, 0, 1, -1), DRIFToriginal_time_scale = c(-1, 0, 1, -1))
  res <- .quiet_otl(fit, undoTimeScaling = TRUE, mod.values = c(0, 1), CI = TRUE)
  timing <- res$effect.timing
  expect_equal(timing$moderator, c(0, 0, 1, 1))
  expect_equal(timing$otl[c(1, 3)], c(1, .5), tolerance = 1e-8)
  expect_true(all(is.finite(timing$otl_upper[c(1, 3)])))
  expect_output(print(timing), "Moderator value")
})

test_that("plotTiming marks the lags and is off by default", {
  expect_false(eval(formals(ctmaPlot)$plotTiming))
  drift <- .drift(-1, 0, -1, -1)
  seen <- list()
  local_mocked_bindings(.package = "graphics",
    abline = function(...) seen[[length(seen) + 1L]] <<- list(...))
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit({ grDevices::dev.off(); unlink(file) })
  graphics::plot(c(0, 2), c(-1, 1))
  # The plotting matrix is transposed; position 3 is row 2, column 1.
  expect_message(res <- .ctmaPlotTimingMarks(t(drift), 3L, 2L, label = "V1toV2"),
    "OTL\\+HTD = 2.678")
  expect_equal(res$max, -exp(-1), tolerance = 1e-8)
  expect_equal(seen[[1L]]$h, -exp(-1) / 2, tolerance = 1e-8)
  expect_equal(unname(seen[[2L]]$v), c(.2319610, 1), tolerance = 1e-6)
  expect_message(.ctmaPlotTimingMarks(t(drift), 2L, 2L, label = "V2toV1"),
    "no effect")
})

# A complete Stan fit reduced to the parts that define its conditional DRIFT:
# four drift parameters, one study dummy (TI1, no effect on DRIFT) and the
# predictors of one moderator. The diagonal uses ctsem's softplus transform.
.stan_timing_fit <- function(coding, effects, draws = 30L, scaleTime = 1) {
  main <- c(.1, .3, .4, .2)
  predictors <- paste0("TI", seq_len(1L + ncol(effects)))
  pars <- data.frame(matrix = "DRIFT", row = c(1, 1, 2, 2), col = c(1, 2, 1, 2),
    param = c("V1toV1", "V2toV1", "V1toV2", "V2toV2"), value = NA, indvarying = FALSE)
  for (name in predictors) pars[[paste0(name, "_effect")]] <- name != "TI1"
  code <- unname(getFromNamespace(if (exists(".ctMatricesList",
    asNamespace("ctsem"), inherits = FALSE)) ".ctMatricesList" else
      "ctStanMatricesList", "ctsem")()$all["DRIFT"])
  diagonal <- c(TRUE, FALSE, FALSE, TRUE)
  raw <- c(main, t(effects))
  set.seed(1)
  engine <- structure(list(
    ctstanmodelbase = list(n.latent = 2L, TIpredNames = predictors, pars = pars),
    standata = list(nparams = 4L, nindvarying = 0L, nindvaryingoffdiagonals = 0L,
      intoverpop = 1L, nsubjects = 1L, ntipredeffects = length(effects), priors = 0L,
      TIPREDEFFECTsetup = cbind(0L, matrix(seq_along(effects), 4L, byrow = TRUE))),
    setup = list(extratforms = NULL,
      popsetup = data.frame(row = pars$row, col = pars$col, param = 1:4,
        transform = as.integer(diagonal), matrix = code, copyrow = 0L),
      popvalues = data.frame(value = 99999, multiplier = ifelse(diagonal, -2, 1),
        meanscale = ifelse(diagonal, -2, 1), offset = 0, inneroffset = 0)),
    stanfit = list(rawest = raw, rawposterior =
      matrix(raw, draws, length(raw), byrow = TRUE) + stats::rnorm(draws * length(raw), 0, .01))
  ), class = "ctStanFit")
  engine$stanfit$transformedpars <- list(pop_DRIFT = .ctmaModeratorStanDrift(engine,
    engine$stanfit$rawposterior, stats::setNames(numeric(length(predictors)), predictors)))
  structure(list(studyFitList = engine, n.latent = 2L, moderatorCoding = coding,
    argumentList = list(scaleTime = scaleTime, optimize = TRUE, priors = FALSE,
      mod.number = 1, mod.type = if (is.null(coding[[1L]]$categories)) "cont" else "cat"),
    modelResults = list(DRIFT = c(-1, .3, .4, -1),
      DRIFToriginal_time_scale = c(-1, .3, .4, -1) * scaleTime)), class = "CoTiMAFit")
}
.stan_timing_drift <- function(raw) .drift(-2 * log1p(exp(-2 * raw[1])), raw[2],
  raw[3], -2 * log1p(exp(-2 * raw[4])))

test_that("Stan fits give the timing at values of a continuous moderator", {
  effects <- matrix(c(.2, .1, -.1, .3), 4L)
  coding <- list(list(name = "Age", predictors = "TI2", center = 40, scale = 8))
  fit <- .stan_timing_fit(coding, effects, scaleTime = .5)
  timing <- .quiet_otl(fit, undoTimeScaling = TRUE, mod.values = c(-1, 0, 1),
    CI = TRUE)$effect.timing
  expect_equal(timing$moderator, rep(c(-1, 0, 1), each = 2))
  for (value in c(-1, 0, 1)) {
    expected <- .ctmaTimingTable(
      .stan_timing_drift(c(.1, .3, .4, .2) + value * effects) * .5)
    got <- timing[timing$moderator == value, ]
    for (key in c("max", "otl", "hte", "htd"))
      expect_equal(got[[key]], expected[[key]], tolerance = 1e-8)
  }
  expect_true(all(timing$otl_lower < timing$otl & timing$otl < timing$otl_upper))
  # Fitted time units are not rescaled.
  fitted <- .quiet_otl(fit, undoTimeScaling = FALSE, mod.values = 1)$effect.timing
  expect_equal(fitted$otl, timing$otl[5:6] / 2, tolerance = 1e-8)

  # Older fits without stored coding, and fits that cannot be assigned.
  old <- fit
  old$moderatorCoding <- NULL
  expect_equal(.quiet_otl(old, undoTimeScaling = TRUE, mod.values = 1)$effect.timing$otl,
    timing$otl[5:6], tolerance = 1e-8)
  old$argumentList$mod.type <- "cat"
  expect_error(.quiet_otl(old, undoTimeScaling = TRUE, mod.values = 1), "no moderator coding")
  expect_error(.quiet_otl(fit, undoTimeScaling = TRUE, mod.values = 1, mod.number = 2),
    "mod.number")
  fixed <- fit
  fixed$studyFitList$ctstanmodelbase$pars$TI2_effect <- FALSE
  expect_error(.quiet_otl(fixed, undoTimeScaling = TRUE, mod.values = 1), "no effect on DRIFT")
  summaryOnly <- fit
  summaryOnly$studyFitList <- NULL
  expect_error(.quiet_otl(summaryOnly, undoTimeScaling = TRUE, mod.values = 1), "complete")
})

test_that("Stan fits use the centred coding of a categorical moderator", {
  effects <- cbind(c(.2, .1, -.1, .3), c(-.1, .2, .1, .1))
  center <- c(.5, .2)
  coding <- list(list(name = "Type", predictors = c("TI2", "TI3"), center = center,
    scale = 1, categories = c(1, 2, 5)))
  fit <- .stan_timing_fit(coding, effects)
  timing <- .quiet_otl(fit, undoTimeScaling = TRUE, mod.values = c(1, 2, 5))$effect.timing
  dummies <- list(c(0, 0), c(1, 0), c(0, 1))
  for (k in 1:3) {
    expected <- .ctmaTimingTable(.stan_timing_drift(
      c(.1, .3, .4, .2) + as.vector(effects %*% (dummies[[k]] - center))))
    expect_equal(timing$otl[2 * k - 1:0], expected$otl, tolerance = 1e-8)
    expect_equal(timing$max[2 * k - 1:0], expected$max, tolerance = 1e-8)
  }
  expect_error(.quiet_otl(fit, undoTimeScaling = TRUE, mod.values = 3), "categories")
})
