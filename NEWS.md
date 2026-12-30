# CoTiMA2 0.23.0

## Timing of effects

- `summary()` of a pooled fit prints the new table `effect.timing`: maximum
  effect with its sign, optimal time lag (OTL), half-time of emergence (HTE: lag
  at which half of the maximum is first reached) and half-time of decay (HTD:
  time after the OTL until half of it is left), with 95% intervals if the fit
  stores drift draws. With two constructs OTL, HTE and HTD are always identical
  in both directions. All values describe model-implied total effects.
- `ctmaOTL()` returns the same table, optionally at moderator values
  (`mod.values`, `mod.number`; `ctsemjulia` and Stan fits). `CI = TRUE` also works
  for `ctsemjulia` fits. `timeRange` is optional for drift matrices.
- `ctmaPlot(plotTiming = TRUE)` marks OTL, HTE and OTL + HTD in the figures of
  the cross-effects. The default is `FALSE`.
- The OTL is searched over all lags instead of a grid up to three times the
  longest interval. Results of new fits can change: values are no longer rounded
  to the grid (e.g. 5.55 instead of 6); an OTL beyond the grid is found instead
  of its last point being reported; an effect that exists only through other
  constructs has an OTL; an unstable system has none (`NA`). Fits saved earlier
  keep their stored `opt.lag.orig.time`; their `effect.timing` is computed anew.
  An explicit `timeRange` in `ctmaOTL()` works as before, but a warning is given
  if an optimum lies on its upper boundary.
- `ctmaOTL()` labels its matrices with the construct names of the fit, as
  `summary()` does.

## Plots of categorical moderators

- `ctmaPlot()` drew wrong curves for Stan fits with a categorical moderator if
  `scaleMod = TRUE` (the default). `ctmaFit()` then centres the category
  dummies, but the plot treated them as uncentred, so the curves of all
  categories, including the reference category, were shifted. Redraw such
  figures; the fits need not be repeated. Tables, estimates, continuous
  moderators, `ctsemjulia` fits and `scaleMod = FALSE` are not affected.

## Documentation

- The User Guide in `inst/doc` corresponds to the current version again.
- The User Guide explains that study-level moderators cannot be combined with
  drift effects that vary freely between studies, and that `ctmaRedHet()` can
  therefore only be used with saved fits. `ctmaFit()` has stopped for such
  models since 0.22.1. New table rows describe `checkpoint`,
  `stationaryVariance` and `excludeStudies`.

# CoTiMA2 0.22.1

## Category contrasts

- `catsToCompare` could restrict other categories than requested, without an
  error, if a category value was zero or negative. With the categories 0, 1 and
  2, comparing 1 and 2 merged 0 and 2 and removed all moderator effects, so the
  model test had the wrong value and degrees of freedom. Category values are no
  longer changed; the lowest compared category is the reference. Contrasts of
  categories that are all greater than zero give the same model as before.
  Repeat contrasts in which 0 was the lowest category and not compared while the
  highest category was, and check all contrasts with negative values. A correct
  contrast has (number of compared categories - 1) x (number of compared drift
  effects) fewer parameters than the model without `catsToCompare`.
- `transfMod` cannot merge categories of a contrast any more; such calls stop.
- `catsToCompare` needs at least two different categories. One category or the
  same category twice was accepted before.
- A note names categories found in one primary study only. Their effects can be
  estimated, but not be separated from other characteristics of that study.

## Moderators and clusters next to study effects

- `cluster` affects DRIFT only. Since 0.20.1 the cluster dummies also affected
  DIFFUSION and T0VAR, where the study dummies already explain all differences.
  The likelihood was right, but the model had redundant parameters. Repeat model
  comparisons, AIC and BIC of cluster models fitted with 0.20.1 to 0.22.0, or
  with an earlier version and ctsem before 4.0.0.
- With partial invariance (e.g. `invariantDrift = "V1toV2"`), study-level
  moderators and clusters affect the invariant drift effects only, and a note
  says so. Their effects on drift effects that vary between studies are not
  identified. Naming such an effect in `moderatedDrift` stops.

## Checkpoints

- Removing an automatic checkpoint deletes only the files that CoTiMA2 and ctsem
  wrote. Files such as `<checkpoint>.backup` were deleted as well.
- A file named in the argument `checkpoint` is not continued without its
  description (`.info`), because it cannot be checked. To use such a file
  deliberately, set it in `backendArgs$optimcontrol$checkpoint`.
- Settings in `optimcontrol` that change the likelihood, such as
  `laplace_onestep`, are part of the check.

# CoTiMA2 0.22.0

## Save and continue long fits

- `ctmaFit()` and `ctmaInit()` have the new argument `checkpoint`: a long fit
  with `backend = "ctsemjulia"` and `optimize = TRUE` saves its state while it
  runs, and the same call continues from it after an interruption. `NULL`
  (default) saves automatically in `activeDirectory` and removes the file once
  the fit is complete, `"new"` starts afresh and renames an earlier checkpoint,
  a file path uses and keeps exactly that file, and `FALSE` saves nothing.
  Messages name the file, report when a fit continues from it, and say where a
  requested checkpoint has no effect (Stan, legacy Julia, sampling, distributed
  computation).
- A file is checked against data and model before it is used, and `ctmaInit()`
  uses one file per primary study. A file set in
  `backendArgs$optimcontrol$checkpoint` is taken over by the argument and no
  longer shared by all primary studies.
- Refits in `ctmaOptimizeFit()` and `ctmaOptimizeInit()` never save or use
  checkpoints, because they compare start values.

# CoTiMA2 0.21.0

## Continuous and categorical moderators in one model

- `ctmaFit()` combines continuous and categorical study-level moderators in one
  model. `mod.type` takes one type per moderator in the order of `mod.number`,
  e.g. `mod.number = c(1, 2), mod.type = c("cat", "cont")`. A single value
  applies to all moderators, as before.
- Category contrasts (`catsToCompare`) with several moderators change only the
  moderators selected by `modsToCompare`. Before, they also altered the values
  and effects of the other moderators. The default is the first categorical
  moderator.
- The moderator effects of a Stan summary are labelled correctly for several
  categorical moderators.
- `ctmaPlot()` draws native fits with several moderators and categorical
  moderators with more than two categories. `mod.number` selects the moderator;
  the others stay at zero on the fitted scale.
- `ctmaPlot()` uses the fitted categories for native fits with a categorical
  moderator again. It passed the internal value -999 to the engine and stopped.

## Several study-level moderators

- `ctmaFit()` accepts two or more study-level moderators again. It stopped with
  "the condition has length > 1" because the check for constant moderators
  compared a whole variance matrix with zero. Each moderator is now checked on
  its own.
- `ctmaFit()` assigned the values of two or more study-level moderators to the
  wrong studies and moderators when they were taken from `ctmaInitFit`: the
  values were filled by column instead of by row. Models with a single
  moderator and calls with `primaryStudyList` were not affected. The fault dates
  back to 2021. Since R 4.2.0 the error above stopped such models; results
  obtained with older versions of R should be computed again.
- With two or more moderators, a last study without a valid value in any of
  them is dropped, as it already was with a single moderator.

# CoTiMA2 0.20.1

## Study effects under ctsem 4.0.0

- `ctmaFit()` requests `tipredDefault = TRUE` when it builds the model. ctsem
  4.0.0 changed this default to `FALSE`, which removed effects without an
  error. With `studyVarying = NULL`, the study dummies no longer affected
  DIFFUSION and T0VAR. Refit such models if they were estimated with ctsem
  4.0.0. Models with the default `studyVarying` were not affected.
- Correction: this entry also advised refitting models with `cluster`. That was
  wrong; see version 0.22.1.

# CoTiMA2 0.20.0

## Selection models in `ctmaBiG()`

- `ctmaBiG(selection = TRUE)` adds selection models with a priori weights
  (Vevea & Woods, 2005), the sensitivity analysis for publication bias
  reported by Guthier, Dormann, and Voelkle (2020, Table 6). Common and random
  effects of each drift coefficient are estimated without selection and under
  moderate and severe one-tailed and two-tailed selection. With `dt`, the
  discrete time effects are covered as well. The default `selection = FALSE`
  leaves the results unchanged.
- `selectionDirection`, e.g. `c(V1toV2 = 1)`, specifies the expected direction
  favoured by one-tailed selection. The sign of the common effect is used for
  coefficients that are not specified. The output reports the directions used.
  Directions of auto effects refer to continuous time.
- `selectionCuts` and `selectionWeights` replace the default p value intervals
  and weights.
- A warning names the coefficients for which a p value interval contains three
  or fewer studies. The number of studies per interval is part of the output.
- The random effects use a maximum likelihood estimate of tau2, whereas the
  established random effects use the DerSimonian-Laird estimate. Both can
  therefore differ without selection.

## Egger's tests, PET-PEESE and funnel plots

- `ctmaBiG()` reports which estimator the PET-PEESE rule selected for each
  effect, with the p value of the PET estimate that decides on it.
- `ctmaBiG(lagAdjustment = TRUE)` additionally reports Egger's tests and
  PET-PEESE corrections of the continuous time effects with the logarithm of
  the mean time lag of each study as a covariate. Short lags can make both a
  drift coefficient and its standard error large, which looks like publication
  bias.
- `ctmaPlot(funnelMaxSE = )` limits the standard error axis of funnel plots to
  a value or, with `"auto"`, omits studies with an extreme standard error. The
  omitted studies are named. The default shows all studies as before.
- Fixed: `ctmaBiG()` stopped with an error for OpenMx-fitted Init fits after
  the analysis had been completed.
- Fixed: `plot()` stopped with "The DRIFT/SE dimensions do not match the stored
  study count" for results of `ctmaBiG(excludeStudies = )`. Funnel and forest
  plots now show the analysed studies only.

# CoTiMA2 0.19.2

## Compatibility with current ctsem

- The native Julia backend accepts current ctsem 4.0.0 after the removal of
  the public `ctLaplaceCheck()` function. The availability guard checks the
  fitting, uncertainty and setup interfaces actually used, rather than an
  obsolete diagnostic entry point or its private replacement. Missing or
  incompatible required interfaces still produce an informative error.
- Saved native ML and Bayes fits remain readable. A separate synthetic ML
  model with study-level drift random effects, manifest random intercepts,
  measurement error and determined diffusion completes. Boundary and
  identification warnings remain visible; compatibility does not certify
  uncertainty estimates.

# CoTiMA2 0.19.1

## Number of cores

- `ctmaInit(coresToUse = "auto")` now chooses the number of cores per study.
  Before, it was chosen once from the sample sizes in the prep file, so a
  study whose raw data file had no sample size there fell back to
  4 chains x 4 threads = 16 cores even on a 128-core node. All raw and
  pseudo-raw data are read before the first study is fitted, so each study
  now gets the heuristic choice for the number of subjects in its own data,
  and is fitted with it. The console lists the choice per study, e.g.
  `Study 1 (study no. 1): 127810 subjects -> 4 chain(s) x 3994 thread(s),
  capped at 128 available core(s).` `$coreSelection$studies` holds one row per
  study (study, originalStudyNo, subjects, cores, rule); `$coreSelection$chosen`
  is the largest per-study choice. The other fields are unchanged.
- ctsem fixes Julia's thread count when its session starts and later fits
  only cap the threads they use. Each native study fit therefore starts the
  session (if needed) wide enough for the largest per-study choice; an
  already running session is kept as before.
- This applies to `coresToUse = "auto"` with sequential study fits
  (`doPar = 1`) only. Numeric `coresToUse` is unchanged; the default stays 2.

# CoTiMA2 0.19.0

`coresToUse` accepts `"auto"` (the default stays 2).

## Number of cores

- `coresToUse = "auto"` chooses the number of cores. The available cores come
  from `parallelly::availableCores()`, which honours Slurm, cgroups and CPU
  affinity, and are capped by `SLURM_CPUS_PER_TASK` when it is set, so a job
  on a shared cluster node (e.g. MOGON) never uses more than it was granted.
- Bayesian `ctmaFit()` with `backend = "ctsemjulia"` (`optimize = FALSE`)
  times short NUTS trials of the real model with the requested chains (10
  warm-up + 10 draws, after one untimed compilation run) for the candidates
  chains, 2 x chains, 4 x chains, ... and all available cores, from the
  largest down, and fits with the smallest count within 10 % of the fastest
  trial. The search stops once a candidate falls outside that tolerance.
- Maximum likelihood fits and all other workflows (`ctmaInit()`,
  `ctmaEqual()`, `ctmaAllInvFit()`, `ctmaPower()`, `ctmaOptimizeFit()`,
  `ctmaOptimizeInit()`, `ctmaGenData()`, `ctmaSV()`, `ctmaReFit()`,
  `ctmaStudyCodingBenchmark()`) use a heuristic without trials, because a
  trial would cost about as much as the fit itself: one Julia thread per 32
  subjects and chain (at least one per chain), or one R worker per chain or
  parallel task with Stan.
- The console reports that the number is chosen automatically, the tested
  candidates with their times, and the number used. `ctmaFit()`, `ctmaInit()`
  and `ctmaEqual()` store the choice in `$coreSelection` (class
  `ctmaCoreSelection`: requested value, chosen and available cores, their
  source, method, rule, trial table and trial settings).
- `options(CoTiMA2.autoCores = list(...))` tunes the search (`candidates`,
  `warmup`, `draws`, `seed`, `tolerance`, `unitsPerThread`,
  `threadsPerChain`, `trialEnabled`) and accepts a `trial` function, which the
  tests use instead of Julia.
- `ctmaFit(model = ...)` with the native backend now accepts `"auto"` as well.

# CoTiMA2 0.18.2

The NUTS progress display is overwritten in place where the console allows it,
and wide console messages are shown as labelled blocks or wrapped at 81
characters.

## Console output

- The NUTS progress display is overwritten instead of appended. With the new
  default `CoTiMA.progress_style = "auto"` a terminal redraws the labelled
  block in place every `CoTiMA.progress_interval` seconds; the RStudio
  console, which cannot move the cursor up, shows one status line of at most
  80 characters overwritten in place, plus the full block at the start, at 25,
  50 and 75 % and at the end of the warm-up and of the sampling phase; knitr,
  log files and non-interactive sessions show only those milestone blocks.
  `"block"` keeps the 0.18.1 behaviour, `"none"` hides the sampling progress.
- Divergent transitions during the warm-up are marked as usually harmless.
- ctsem's long sampling announcement ("Sampling the joint posterior over ...
  with the SAEM kernel: 4 chains, ...") is shown as a labelled block; other
  engine messages wider than 81 characters are wrapped.
- 28 long single-line messages of CoTiMA2 are wrapped at 81 characters.

# CoTiMA2 0.18.1

Console output is unified: every informational line goes through
`message()`, its amount is set with `options(CoTiMA.verbose = 0/1/2)`, and the
NUTS sampling progress of the `ctsemjulia` backend is shown as a labelled block.

## Console output

- All informational console output now goes through one internal helper,
  `.ctmaSay()`, always via `message()`: `suppressMessages()` silences it and
  nothing is printed to stdout any more. The `print()` banners and the
  hand-centred `#` frames in `ctmaInit()`, `ctmaFit()`, `ctmaAllInvFit()`,
  `ctmaBiG()`, the moderator plot helper and the RE fitting functions were
  replaced. Three levels: framed sections (headings, start of a major step),
  `## Note:` lines and `-- ` progress lines.
- New option `CoTiMA.verbose` (default `1`): `0` shows only warnings and
  errors, `1` sections and notes, `2` also progress lines and the full backend
  output. See `?"CoTiMA2-options"`.
- The NUTS sampling progress of the `ctsemjulia` backend is shown as a labelled
  block every 15 seconds (slowest and fastest chain, speed, estimated time to
  finish the step, log posterior, tree depth, divergences, draws per chain)
  instead of a wide one-line display that RStudio cannot redraw in place. New
  options `CoTiMA.progress_interval` (default `15`) and
  `CoTiMA.progress_style` (`"block"` or `"line"` for the original display).
- `ctmaJuliaFit()`: `nuts_progress` and `show_trace` now default to `NULL` and
  follow `CoTiMA.verbose` (sampling progress from level 1, optimiser trace from
  level 2); `ctmaBackendDefaults()` reports the values for the current option.
- Typos fixed in messages: "attmepts", "Could take long !!!".

# CoTiMA2 0.18.0

`ctmaEqual()` and `ctmaCompFit()` restrict the -2LL difference test to maximum
likelihood and report posterior differences for Bayesian fits, `ctmaEmpCov()`
computes composites analytically, native pooled fits carry the established
summary fields and `modelResults`, and the User Guide addresses readers only.

## Equality tests for Bayesian fits

- `ctmaEqual()` and `ctmaCompFit()` no longer report a likelihood-ratio
  (-2LL difference) p-value for Bayesian fits. The chi-square reference
  distribution of the test holds under maximum likelihood only; a posterior
  sample provides no likelihood-ratio statistic. Previously a Stan Bayes fit
  was refitted and tested, and a fit of the bundled Julia backend
  (`backend = "julia"`), which stores no Stan arguments, was misread as an ML
  fit. `ctmaCompFit()` withholds the p-value and warns when either model is
  Bayesian. Maximum a posteriori fits (`optimize = TRUE, priors = TRUE`) keep
  their p-value with a warning that it is only approximate. `ctmaEqual()`
  results now record `optimize` and `priors` in `$argumentList`.
- For a Bayesian invariance model (`optimize = FALSE`), `ctmaEqual()` no
  longer refits. It computes, from the posterior draws of the supplied fit,
  all g(g-1)/2 pairwise differences of the g invariant DRIFT effects and
  reports for each pair the posterior mean, sd and median, the probability
  that the first effect is larger, the credible intervals of the new argument
  `credibleLevels` (default `c(0.95, 0.99)`) with whether 0 lies inside them,
  a simultaneous (sup-t) credible band when there are several pairs, and,
  with the new argument `rope`, the share of draws inside a region of
  practical equivalence and an equal/different/undecided classification. The
  result has class `CoTiMAEqualPosterior` (table in `$posteriorDifferences`,
  printed by `summary()`).
- User Guide: the section on equality constraints explains why the -2LL
  difference test requires maximum likelihood estimation and describes the
  posterior differences for Bayesian fits. Cross-references to that section
  now use a label instead of a hard-coded section number, and two object
  names in the `summary()` calls of the example were corrected
  (`CoTiMAFullInvEq23Fit_6`).

## Analytic composites in `ctmaEmpCov()`

- `ctmaEmpCov()` computes composites analytically by default. The new argument
  `compCov = TRUE` builds the composite covariance matrix as `C = W' S W`, with
  weight `1/k` for each of the `k` variables of a composite (the unweighted
  mean, as before), and standardises it with `cov2cor()` only when the input is
  a correlation matrix (unit diagonal). A covariance input therefore returns the
  covariance matrix of the composite means. No data are synthesised, so the
  result is exact and also available for an input that is not positive
  definite, which is common for correlation matrices based on pairwise
  deletion; a warning then reports the smallest eigenvalue, and a second warning
  is given if the composite matrix is not positive definite either.
  `compCov = FALSE` restores the original procedure unchanged (synthesis with
  `MASS::mvrnorm(empirical = TRUE)`, averaging, correlating), which always
  returns correlations and fails for a non positive definite input.
  `targetVariables`, `recodeVariables`, `missingVariables` and `pairwiseN` are
  handled identically in both routes. Because `empirical = TRUE` reproduces the
  input exactly, both routes return the same matrix for a positive definite
  correlation input (verified on the documentation example, on study 128 of the
  User Guide and in the tests); the analytic route differs only where the old
  one failed (non positive definite input) or where the input is a covariance
  matrix. Reported for a 33 x 33 correlation matrix with six negative
  eigenvalues, whose 6 x 6 composite matrix is positive definite.
- New engine-free test file `tests/testthat/test-ctma-empcov-compcov.R`
  (26 assertions): agreement of both routes, the closed-form composite
  correlation, `missingVariables`/`pairwiseN`, numeric positions, covariance
  input, and the non positive definite case.

## Summary parity for native pooled fits

The stored `$summary` of a native (`backend = "ctsemjulia"`) `ctmaFit()` result
now holds the same fields as the original CoTiMA and the Stan backend, among
them `estimates_original_time_scale`.

- `ctmaFit()` sets `fit <- FALSE` whenever a backend performs the fitting, so
  the block that builds the established summary never ran for native fits.
  Their `$summary` held only `loglik`, `minus2ll`, `n.parameters`, the optimal
  time lag fields, `max.effects`, `estimates` and, for `scaleTime != 1`,
  `originalTime`. Missing were `model`, `scaledTime`, `randomIntercepts`,
  `clus.effects`, `mod.effects`, `message`, `estimates_original_time_scale`,
  `mod_effects_original_time_scale`, `clus_effects_original_time_scale` and
  `WEC_estimates_original_time_scale`.
- The new internal `.ctmaNativeLegacySummary()` (`R/ctmaNativeLegacySummary.R`)
  rebuilds them from the native engine summary when the fit is wrapped, in the
  established order and without overwriting stored values.
  `estimates_original_time_scale` holds the DRIFT and DIFFUSIONcov rows
  multiplied by `scaleTime`, exactly as the original package did, and exists
  also for `scaleTime = 1`. `mod.effects` takes the moderator rows of the
  engine's `tipreds` table and labels them as Stan fits do
  (`"<name>_on_V1toV2"`, or `"2  (category value) of <name>_on_V1toV2"`), with
  `Tvalues` following the point-estimate policy; the original-time version
  scales every location and spread column by `scaleTime` and keeps `Tvalues`.
  Cluster and WEC fields stay empty because the native engine fits neither.
- `summary()` of a native pooled fit now also reports `model`, `scaledTime`,
  `randomIntercepts`, `mod.effects` and `mod_effects_original_time_scale`.
- Printing a summary hid every `*_original_time_scale` field, for Stan and native
  fits alike, while the original CoTiMA printed them. They are now printed
  whenever `scaleTime != 1`; with `scaleTime = 1` they repeat the fitted values
  and stay hidden, as `opt.lag.scaled.time` already does.
- Already stored native fits keep their old `$summary`; refit them to obtain the
  new fields.
- Native pooled fits now also carry the top-level elements of Stan fits that
  they lacked: `modelResults` (`DRIFT`, `DIFFUSION`, `T0VAR`, `CINT`,
  `DRIFToriginal_time_scale`, `DIFFUSIONoriginal_time_scale`, `MOD`, plus empty
  `CLUS` and WEC entries), `parameterNames`, `model.type = "ct"`,
  `n.moderators` and `invariantDrift`. The vectors are row-wise point
  estimates (following `pointEstimate`) from the stored estimate table. Built
  by the new internal `.ctmaNativeLegacyResults()`. As a consequence
  `ctmaOTL(ctmaFitFit = <native fit>)` works now; before, it failed on the
  missing `modelResults$DRIFToriginal_time_scale`.
- `ctmaPlot()` keeps drawing native fits through the native adapter, including
  the conditional moderator curves: the adapter rebuilds `modelResults` on its
  plotting copy, and the stored `modelResults` carry the attribute
  `ctma_native_pooled`, which `.ctmaPlotIsNativePooled()` honours, so a native
  fit that lost its class still takes the native route while other objects
  with their own `modelResults$DRIFT` (e.g. `ctmaPower()` results) keep theirs.
  `.ctmaPowerMatrices()` still reads native fits through `summary()`.
- New engine-free test file `tests/testthat/test-native-legacy-summary.R`
  (41 assertions).

## User Guide and `ctmaInit()` summaries

- The User Guide now addresses readers only: dated validation reports,
  version-by-version change notes and internal remarks were removed or
  rewritten as neutral explanations, and CoTiMA2 is presented as the regular
  CoTiMA package (installation from CRAN, development version from
  `CoTiMA/CoTiMA2` on GitHub). The section on the non-exported Lohmann
  adapter and the pointer to a study-level document that is not shipped
  were removed.
- `ctmaInit()` with `randomIntercepts = "CINT"` or `"MANIFEST"` reported
  misaligned drift tables in `summary()` (`estimates`,
  `drift_estimates_original_time_scale`, confidence intervals): random
  intercepts are modelled as additional processes, so the DRIFT matrix was
  larger than `n.latent` x `n.latent`, and the surplus entries were spread
  over the following studies. Only the block of the observed processes is
  used now. The study-reference column of `estimates_discrete` no longer
  carries the heading " discrete time".

# CoTiMA2 0.17.11

`ctmaPlot()` honours its plot parameters in every plot type, not only in the
discrete-time drift plots. No change for calls that do not set them.

- The plot parameters `col`, `lty`, `lwd`, `type` and `pch` now also reach the
  funnel, forest and power plots. They arrive as `fit$col` etc. through
  `.ctmaPlotStyleArgs()` and keep the historical appearance while unset: funnel
  plots colour their study points (`col`, `pch`, `type`) and draw the confidence
  polygon with `lty`/`lwd`, forest plots colour the study rectangles and
  intervals (`col`, `lty`, `lwd`; the canvas stays `type = "n"` because a forest
  plot draws rectangles and intervals, not points), and power plots use
  `col`/`lty`/`lwd`/`type` whenever the power-specific `fit$pow.*` settings are
  absent, which still win. Two dead settings were wired up on the way:
  `pow.type` and `pow.lty` were computed but never passed to `plot()`; their
  defaults (`"l"` and `1`) reproduce the previous output exactly.
- New engine-free test file `tests/testthat/test-plot-funnel-forest-power-style.R`
  (14 assertions) compares rendered PNG pages, because an ignored plot parameter
  produces a byte-identical image: `col`, `pch` and `lty`/`lwd` for funnel plots,
  `col` and `lwd` for forest plots, the `col`/`lwd` fallback for power plots, the
  precedence of `pow.col`, recycling over fitted objects, and unchanged output
  for `NULL` settings. Before the change 7 of the 14 assertions fail.

# CoTiMA2 0.17.10

`ctmaPlot()` draws pooled native fits that lost their class attribute, and the
legacy DRIFT recovery understands the native estimate table.

- `ctmaPlot()` now recognises a pooled native `ctsemjulia` fit by shape, not
  only by class. A fit that had lost its `CoTiMAPooledJuliaFit` class attribute
  (rebuilt by a caller, stored and reloaded, or returned by a wrapper) fell into
  the legacy DRIFT recovery, which selected its rows by rownames. The native
  estimate table numbers its rows `1..n` and names the matrix in a `matrix`
  column, so the recovery found no DRIFT rows and aborted with "Legacy summary
  does not uniquely identify every DRIFT matrix cell." Reported by Christian for
  `ctmaFit(..., indVarying = "MANIFEST", backend = "ctsemjulia")` and for
  `ctmaOptimizeFit()$bestFit`. The new internal `.ctmaPlotIsNativePooled()`
  accepts a fit when the class matches, when the retained `studyFitList` is a
  single `ctJuliaFit`, or when `argumentList$backend` is `"ctsemjulia"`; a
  per-study `ctmaInit()` list is never treated as pooled.
- The native detection deliberately does not fire on an object that already
  carries usable `modelResults$DRIFT`: `ctmaPower()` results record
  `backend = "ctsemjulia"` (inherited from the fitted object) but plot power
  curves, not drift trajectories, and must keep their own branch.
- The legacy DRIFT recovery reads the `matrix` column when the estimate table
  has one (native table) and falls back to the `DRIFT ...` rownames (Stan table).
  Cell labels keep the established `V<col>toV<row>` convention, so the row-wise
  `V1toV1, V2toV1, V1toV2, V2toV2` order of every stored DRIFT vector is
  unchanged.
- Both "does not contain recoverable DRIFT estimates" errors now name
  `class(x)` and the branch that was taken, so a misfiled fit is diagnosable from
  the message alone.
- New engine-free test file `tests/testthat/test-plot-native-detection.R`
  (15 assertions) pins the branch decision (class lost, backend only,
  per-study list, usable `modelResults`), the `matrix`-column recovery with an
  asymmetric drift that catches a column-wise mapping, the reported MANIFEST
  shape, and the enriched error message.
- Validated with a real engine fit on ryzen1 (CoTiMA2 0.17.9, ctsem 4.0.0,
  `CoTiMAstudyList_3`, `n.latent = 2`, `indVarying = "MANIFEST"`, 4 cores;
  `ctmaInit()` 8 s, `ctmaFit()` 7.1 s): the fit as returned draws 4 pages, and
  the same fit with the `CoTiMAPooledJuliaFit` class removed also draws 4 pages.
  The pre-fix code (3c9d0a0) reproduces the reported error on the same fit:
  "Legacy summary does not uniquely identify every DRIFT matrix cell."

# CoTiMA2 0.17.9

Opt-in joint raw-data synthesis for `ctmaPRaw()`, plus two raw-data defects that
affected the legacy route as well.

- New `method = "joint"` for `ctmaPRaw()`, with the additional arguments
  `categorical`, `constraints` and `synthesisControl` appended to the existing
  signature, so every positional call keeps working. Joint calibration starts
  from the primary raw data and preserves all rows, the complete multiset of
  missingness patterns, the pairwise N of every variable pair, the marginals of
  every variable, and the declared within-wave tuples of `preserveJoint`. The
  objective is a weighted pairwise-correlation distance; nominal and binary
  variables enter through their own moves. Use of Rcpp and a C++ compiler is
  optional and lazy: the engine is compiled on first need, cached for the
  session, and a failure to compile stops the synthesis with an explicit error
  instead of returning uncalibrated raw values.
- Joint synthesis is not a disclosure-control method and makes no privacy
  guarantee; it reproduces the observed joint distribution closely by design.
  The limitations, the diagnostics and the optional dependencies are documented
  in `docs/development/ctmaPRaw-joint-synthesis.md`.
- `calibration` now distinguishes the requested budget from the executed work:
  `proposals` and `accepted` count executed swaps, so a run with nothing to
  calibrate (one wave, one variable) reported `proposals = 0` while
  `calibration$control$proposals` said otherwise. `calibration$requested` and
  `calibration$calibrated` make that state explicit.
- Fixed: raw preparation dropped persons without time-varying observations.
  Empty missingness patterns are retained now, while the legacy `minGroupN`
  rules still apply to nonempty patterns. A call whose nonempty patterns all
  fail still raises `ctma_synthesis_error`; empty patterns alone do not count as
  a successful synthesis. All-NA columns that text readers infer as logical are
  accepted.
- Fixed: wide exports shifted later waves into earlier columns. Time columns now
  describe the fixed scheduled grid. Long exports explicitly reject persons
  without any observed occasion instead of silently dropping them.
- Fixed: `tests/testthat/test-ctsem-version-contract.R` failed under
  `R CMD check` because the `DESCRIPTION` lookup used the source-tree path only,
  which does not exist for an installed package. It now falls back to
  `system.file("DESCRIPTION", package = "CoTiMA2")`.
- New tests: `test-ctma-praw-joint.R`, `test-ctma-praw-joint-review.R` (pins the
  reviewed invariants: exact pairwise N and marginal multisets, one valid
  `preserveJoint` check per wave, rejection of groups mixing time-varying and
  TI variables, the `maxFeatures`/`maxTargets` errors) and
  `test-ctma-praw-joint-fallback.R` (no compiler loaded when there is nothing to
  calibrate, hard stop on a failing engine, engine cached per session). The C++
  `legacy_variance` switch is documented as unused by the R wrapper.

## Documentation

- The User Guide has a new subsection "Improving a native ctsemjulia fit:
  gambling = TRUE versus gambling = FALSE" in the section on systematic
  optimization. It explains what the legacy randomized search varies, why
  `backend = "ctsemjulia"` is rejected there (and that a native fit supplied
  without `backend` is refitted with Stan, with `scaleTime` drawn from
  `randomScaleTime`, i.e. 1 by default), and how to run a thorough systematic
  search for a native fit with `gambling = FALSE`: jittered starts from the
  baseline estimate, `quickCheck = FALSE` or promoted pilots, raised
  `quickControl$fullMaxSeconds` and `timeBudget`, `referenceCandidates`, and how
  to compare the result with the baseline. It also explains identification
  warnings for study effects such as `rawtipredeffect_diff_eta2_eta1_TI40` and
  why restarts cannot remove them. Documentation only; no code changed.

# CoTiMA2 0.17.8

Optimal time lag matrices are labelled, and the documentation of the moderator
standardisation is exact. No numerical change.

- Optimal time lag (OTL) matrices now carry the latent variable names
  (`V1`, `V2`, ...) in their `dimnames` instead of being unlabelled. The names
  are taken from the stored DRIFT matrix when it has any, otherwise from the
  fitted `ctModel$latentNames`, so `opt.lag.orig.time`, `opt.lag.scaled.time`
  and `max.effects` in the summary say which effect each cell describes. The
  shared core `.ctmaOptimalTimeLag()` gained the argument `latentNames` and
  rejects inconsistent names instead of dropping them silently. Both backends
  use the same core, so Stan and native fits are labelled alike.
- `ctmaOTL()` labels its matrices the same way: `optimalCrossLag`,
  `maxCrossEffect` and, with `CI = TRUE`, `optimalCrossLagCI` and
  `maxCrossEffectCI` carry the latent names taken from the supplied drift
  matrix or draw array (`V1`, `V2`, ... otherwise), so the returned tables can
  be read without knowing the variable order.
- `?ctmaFit` now states that continuous moderators are standardised over the
  person rows of the wide data, i.e. case-weighted (person-weighted) rather
  than study-weighted: a study with more persons contributes proportionally
  more to the centre and the spread that `moderatorCoding` records.
- New engine-free test file `tests/testthat/test-otl-timescale-names.R`
  (18 assertions) covers a native OTL with `scaleTime != 1` (previously
  untested; the computation was already correct), the `dimnames` of the OTL
  matrices, the name fallbacks, the wrapper path into `summary()`, and the
  documented case-weighted standardisation.

# CoTiMA2 0.17.7

The ctsem version contract. No behaviour change for a supported ctsem.

- `DESCRIPTION` declared `ctsem (>= 3.11.1)`, although 0.17.x is written against
  ctsem 4.x: the native Julia backend (`backend=`, `intoverpop`,
  `optimcontrol`, `sampleControl`) and the internals `.ctBackendPopArrays`,
  `.ctBackendConstrained` and `.ctBackendSummary` do not exist in ctsem 3.x.
  With ctsem 3.11.1 the package therefore installed cleanly and failed only
  when a fit or a moderator plot was attempted. The requirement is now
  `ctsem (>= 4.0.0)`.
- New `tests/testthat/test-ctsem-version-contract.R` (9 assertions, no engine)
  pins the contract: the `DESCRIPTION` minimum is at least 4.0.0, the installed
  ctsem satisfies it, the three internals plus `getparnames` still exist,
  `ctFit()` still accepts every argument CoTiMA2 passes (`datalong`, `model`,
  `backend`, `optimcontrol`, `sampleControl`, `intoverpop`, `stationary`,
  `priors`, `verbose`, `cores`), and the twelve ctsem functions CoTiMA2 calls
  are still exported. Before the `DESCRIPTION` fix the file reported 8 passes
  and 1 failure.
- Context for the next upgrade: ctsem `master` carried unreleased commits up to
  2026-12-13 while still declaring `Version: 4.0.0, Date: 2026-10-14`, i.e. ctsem
  develops without version bumps. Those commits rename `manifestMixture$share`
  to `proportion`, remove WIENER's `delayed`/`maxdelay` columns, and replace
  `manifestMixture` by `TDrandom`. CoTiMA2 is validated against the released
  4.0.0; do not install ctsem from `master` and then attribute failures to
  CoTiMA2. The tests above are what turns such a mismatch into a clear message
  instead of a cryptic one at fit time.


Documentation and tests for the native sampler and optimizer controls. No
behaviour change.

- `backendArgs$sampleControl` already accepted 26 ctsem controls while
  `ctmaBackendDefaults("ctsemjulia", "Bayes")` listed only the 12 common ones.
  That made `maxdepth`, `target_accept`, `maxdelta`, `init_scale`,
  `adapt_metric`, `adapt_effects`, `settleTol` and `iter` look unsupported,
  although `.ctmaResolveFitBackend()` accepts them and passes them to
  `ctsem::ctFit()`. `?ctmaFit` and `?ctmaBackendDefaults` now say that both
  lists are extensible interfaces and that a rejected control is reported
  together with the complete accepted set.
- `backendArgs$optimcontrol` is equally extensible: `estonly`, `maxiter`,
  `tol`, `g_tol`, `initsd` and `carefulfit` are accepted although only
  `uncertainty = "hessian"` is listed as a CoTiMA2 default. The documented
  fast-diagnostics recipe `optimcontrol = list(estonly = TRUE)` therefore
  works, and an iteration limit is set with
  `optimcontrol = list(maxiter = 20000L)`.
- New test in `tests/testthat/test-backend-args.R` (16 assertions, no engine)
  pins the NUTS controls, the Stan-style aliases `max_treedepth` and
  `adapt_delta`, `sampleControl$iter`, the empty result when no sampler control
  is supplied, the `estonly` and `maxiter` recipes, the rejection of an unknown
  control with the accepted list, and the rejection of `sampleControl` for an
  optimized fit. A native NUTS tree depth is therefore requested with
  `backendArgs = list(sampleControl = list(sampler = "nuts", maxdepth = 12L))`
  and needs no code change.


Moderator coding for contrast and transformation fits (open point 5a of the
2026-12-12 handover).

- `ctmaFit()` stored `moderatorCoding` only in the plain moderator branches:
  for a continuous moderator only when `transfMod` was `NULL`, and for a
  categorical moderator only when both `catsToCompare` and `transfMod` were
  `NULL`. With either argument the fit carried no coding, so
  `.ctmaPlotNativeCategoryValues()` and `.ctmaPlotNativeTranslator()` had
  nothing to read, `ctmaPlot()` fell back to the `mod.values = -2:2` default
  (extrapolation for a 0/1 dummy), and
  `ctmaTables(moderatorProfiles = ...)` stopped with "This fit has no stored
  moderator coding". The coding is now always built from the values the model
  actually sees, i.e. after the `catsToCompare` recoding and after `transfMod`.
- The coding gained `categoryMap`: the input-to-fitted pairs, recorded whenever
  the two differ. `catsToCompare` makes the compared categories the most
  extreme values (`c -> c - (max(abs) + min(abs))`), which can also reorder
  them, so the original values cannot be recovered from the fitted ones. With a
  map, `.ctmaPlotNativeCategoryValues()` returns the original category values
  for the default `mod.values`, and `.ctmaPlotNativeTranslator()` accepts both
  the original and the fitted values. An unchanged moderator keeps its
  established coding without a map.
- For a continuous `transfMod` the coding is recorded on the fitted scale
  (`center = 0`, `scale = 1`), because `scaleMod` is switched off in that case
  and the transformed values enter the model unchanged. `mod.values` are
  therefore expressed on that scale; the map still accepts the input values.
- New `tests/testthat/test-moderator-coding-contrasts.R` (5 tests, 29
  assertions, no engine): the contrast coding and its centring, the translator
  for original and fitted values, the plotting default values, the transformed
  continuous coding, and an unchanged plain categorical fit. It fails on 0.17.4
  (16 failures, 2 errors) and passes now.
- `?ctmaFit` documents the coding for `catsToCompare` and `transfMod`.


Common R plotting parameters for `ctmaPlot()`, requested by Christian on
2026-12-12.

- `ctmaPlot()` (and `plot()` on a CoTiMA fit) accepts `col`, `lty`, `lwd`,
  `type` and `pch`. A single value applies to every fitted object; with
  `ctmaFitList()` one value per object, e.g. `col = c("black", "red")`. A single
  moderated fit also accepts one value per `mod.values` entry. Other lengths,
  invalid types, non-positive widths and `NA` are refused before plotting.
  Before, such arguments fell into `...` and were silently ignored; the only
  route was the list elements (`fit$col <- "red"`), which the arguments now
  override.
- `style = "CoTiMA"`: the values apply to the trajectories of each fit (every
  primary study of an init fit, every moderator value); `pch` is the point
  symbol of the trajectory for `type = "b"`, `"o"` or `"p"`, the study markers
  keep `dot.pch`.
- `style = "ctsem"`: without `col` the layout is unchanged (colour = effect,
  line type = fit). With `col`, colour identifies the fit and the effects are
  told apart by line type; with `col` and `lty` per fit, by point symbols. Point
  symbols are set at 13 positions of the fine grid. The simple slopes of a
  moderated fit take one value for all or one per moderator value.
- New internal `.ctmaPlotStyleArgs()` and `.ctmaPlotPick()`
  (`R/ctmaPlotStyleArgs.R`); new `tests/testthat/test-plot-style-args.R`
  (10 tests). `?ctmaPlot` documents the arguments; `...` is documented as not
  used for the plots.

# CoTiMA2 0.17.3

Moderator plots in both styles, requested by Christian on 2026-12-12.

- Native moderated curves (`style = "CoTiMA"`) now use the same point estimate
  as `summary()`, `ctmaTables(moderatorProfiles = ...)` and the unmoderated
  curves. `.ctmaPlotNativeConditional()` used to average `pop_DRIFT` over
  `estimate$rawposterior`, i.e. the posterior mean, although ML/MAP fits report
  the mode (night review, point 3; on a real fit DRIFT[1,1] was -1.0848 in the
  plot against -1.0718 in the tables). It now follows the fit's `pointEstimate`:
  for ML/MAP fits with a retained optimum the DRIFT at `estimate$raw`, otherwise
  or with `pointEstimate = "mean"` the mean over the draws;
  `pointEstimate = "mode"` without an optimum is an error. Moderator value 0
  therefore reproduces the unmoderated curve exactly. The console message names
  the estimator. Stan moderated curves are unchanged.
- `style = "ctsem"` draws moderated fits instead of refusing them: the simple
  slopes of ctsem book Section 9.3, one figure per effect (file
  `<prefix> Simple Slopes <effect>.png`), interval grid from 0, one line per
  `mod.values` entry told apart by line type and a grey-to-black ramp, legend
  "Moderator = value" ("reference" for the Stan sentinel -999). `plotEffects`
  selects the figures. A moderated fit is plotted on its own; combining it with
  other fits in `ctmaFitList()` is refused by name. No uncertainty band yet.
- New `tests/testthat/test-plot-moderator.R` (7 tests, engine mocked): mode vs.
  mean, Bayesian fallback, refused mode, CoTiMA-style curve values, ctsem-style
  simple-slope values per effect and moderator value, `plotEffects`, and the
  refusal in `ctmaFitList()`. It fails on 0.17.2 and passes now.
- `?ctmaPlot` and the User Guide describe the moderated ctsem style and the
  point estimate of moderated curves.

# CoTiMA2 0.17.2

Two defects found in the night review of 2026-12-11/12, after 0.17.1.

- `ctmaPlot(ctmaFitList(initFit, fullFit))` swapped the two cross-lagged
  effects of a native (`ctsemjulia`) full fit against those of the init fit, in
  both styles. Every stored CoTiMA fit (`ctmaInit()`, Stan `ctmaFit()`, the
  bundled examples) lists DRIFT row by row (`V1toV1, V2toV1, V1toV2, V2toV2`),
  but the native plot adapter `.ctmaPlotNativePooled()` stored the vector and
  its labels column by column (`V1toV1, V1toV2, V2toV1, V2toV2`). Each fit on its
  own was consistent, so single-fit plots were correct, but `ctmaPlot()`
  overlays fits by effect position: the curve and file labelled `V2toV1` showed
  the full fit's `V1toV2` (real fits, interval 1: 0.1411 drawn instead of
  0.2881). The adapter now stores DRIFT row by row. Combined plots made with
  0.17.1 or earlier should be redrawn.
  - The same column-wise order was used when a legacy summary table was turned
    into DRIFT point estimates, and when labels were taken from
    `ctModel$pars`; both are row-wise now.
  - The moderator branch of `ctmaPlot()` drew its curves from real DRIFT
    matrices (column-wise positions) and transposed the labels for the titles,
    on the assumption that they were row-wise. For native moderated fits, whose
    labels were column-wise, title and file therefore named the wrong cross
    effect; and `plotEffects`, which selects by position in the row-wise label
    list, picked the other cross effect for every moderated fit, Stan included.
    The moderated matrices are now stored as row-wise vectors like all other
    fits, and the label transposition is gone. Stan moderated titles are
    unchanged.
  - Overlaid fits whose DRIFT labels are the same set in a different order are
    now rejected (`.ctmaPlotCheckDriftOrder()`) instead of being drawn under the
    label of fit 1.
  - The label fallback of `style = "ctsem"` (used only when a fit carries no
    DRIFT labels) named the row-wise cell `[row, col]` as `V<row> -> V<col>`;
    it is the effect of `V<col>` on `V<row>`.
  - New `tests/testthat/test-plot-effect-order.R` compares every drawn curve
    with `expm(A * t)[row, col]` for the effect in its title or legend (init +
    native full fit in both orders, both styles, bundled Stan full fit against a
    native fit with the same drift, moderated native curves and `plotEffects`
    in the moderator branch). It fails on 0.17.1 and passes now.
- `ctmaJuliaFit(object, study = k)` returned the wrong study when
  `studyFitList` had empty slots (a failed study, or a `reference_only`
  placeholder). `.ctmaStudyFitCandidates()` dropped those slots, so every later
  study moved down by one: with `list(fit1, NULL, fit3, fit4)`, `study = 3`
  returned study 4 and `study = 4` failed as out of range; an in-range empty
  slot fell back to study 1 without notice. The new
  `.ctmaStudyFitSlots()` keeps one slot per study, `.ctmaResolveStudyFit()` and
  `.ctmaJuliaExtractFit()` address the slot of the requested study, and an empty
  slot is an error that lists the studies with a stored fit. Internal callers
  that only need a structural template (and therefore pass no `study`) may
  still use the first stored fit. The out-of-range message now reads
  "exceeds the n study slot(s) of studyFitList". Pinned by five new tests in
  `tests/testthat/test-extract-fit-study-range.R`.
- User Guide: `style = "ctsem"` and `plotEffects` are described next to the
  default `style = "CoTiMA"` (Section "A CoTiMA Example" and the argument table
  of `plot/ctmaPlot`), and "Plotting corrections and interpretation" explains
  the effect order of combined plots.

# CoTiMA2 0.17.1

Plotting fixes reported by Christian on 2026-12-11, after 0.17.0.

- `style = "CoTiMA"` drew no trajectory for a native full fit (`ctmaFit()`),
  only the marker at the study interval. `ctmaPlot()` read its styling options
  (`col`, `lty`, `lwd`, `type`, `xMin`, ..., `plotStudyNo`) with `$`, which
  matches names partially: on a native pooled fit `fit$col` returned the
  `collapsedScales` element (an empty data frame), so the pooled curve was drawn
  without a visible colour. All 42 lookups now use exact `[[ ]]`. Init fits were
  not affected because they carry no element whose name starts with `col`.
- `ctmaPlot()` failed with "subscript out of bounds" for a fit without
  `statisticsList` (e.g. the bundled `CoTiMAFullFit_6`, or
  `ctmaFitList(initFit, fullFit)` with such a full fit) in both styles. The
  0.17.0 fallback assigned `NULL` with `x[[i]] <-`, which does not create list
  element `i`, so the following read failed before the fallback could run.
- `style = "ctsem"` collapsed the primary studies of an init fit into one
  averaged curve. Every study is now drawn as a thin translucent line in the
  colour of its effect, a pooled fit as a thick line on top, and fits are still
  told apart by line type, so several init fits and init plus full fits can be
  compared in one figure. The fit legend names each fit as "k studies" or
  "pooled".
- New `tests/testthat/test-plot-fit-combinations.R` pins all three defects; it
  fails on 0.17.0 and passes now. `test-plot-ctsem-style.R` was adapted to the
  per-study curve matrix.

# CoTiMA2 0.17.0

Plotting fixes reported by Christian on 2026-12-11, plus a new effect selector.

- `ctmaFit()` now stores `statisticsList` for backend fits as well. It used to
  be set only in the classical branch (`fit == TRUE`), which every backend skips,
  so no `ctmaFit()` result carried it. `ctmaPlot()` reads the discrete-time
  intervals from there, so pooled fits could not be plotted; the bundled
  `CoTiMAFullFit_6` and `CoTiMAFullFit_6_new` failed with "subscript out of
  bounds". This is why the defect looked like a full-fit-only problem: `ctmaInit()`
  results kept the field.
- `ctmaPlot()` falls back to the per-study `delta_t` values when
  `statisticsList$allDeltas` is absent, and to the per-study sample sizes when
  `allSampleSizes` is absent. Already stored fits, which cannot be refitted,
  are plottable again.
- `yLimitsForEffects` replaces the data range of the cross-lagged effects
  instead of widening it, so curves outside the window were cut away without
  any hint. It now warns with the observed range and how to widen the window.
  This was the cause of the missing lines Christian saw: only the part of the
  trajectory that entered the window remained visible.
- `style = "ctsem"` draws several fitted objects into ONE shared figure, as the
  ctsem book does, instead of one figure per fit. A fit is identified by its
  line type; effects keep their colour. The reverse-cross-effect dashed line is
  used only when a single fit is drawn.
- New `plotEffects` argument for `ctmaPlot()`: selects effects by their DRIFT
  labels (`c("V1toV2", "V2toV1")`), which is more precise than the two logical
  switches. `NULL` (default) keeps the established behaviour, so
  `plotAutoEffects`/`plotCrossEffects` still work unchanged; `TRUE`/`FALSE` are
  shorthands for all and none. The selection applies to both plot styles.
  Unknown labels are rejected with the list of available effects.
- `plotEffects` needs the DRIFT labels. When a fit carries no `parameterNames`
  they are now derived from the model parameter table instead of failing.
- Pinned by `tests/testthat/test-plot-effects.R` (new) and an additional test in
  `tests/testthat/test-plot-ctsem-style.R`.


# CoTiMA2 0.16.0

- `ctmaPlot()` gained `style`, a layout selector. `style = "CoTiMA"` (default)
  keeps the established output unchanged: one figure per effect, with the fitted
  study interval marked by a point on the trajectory. `style = "ctsem"` follows
  Section 4.7 of the ctsem book ("Plotting cross-lagged effects across
  discrete-time intervals"): all requested effects in ONE figure, the
  discrete-time effect on the y-axis, the time interval on the x-axis, a fine
  interval grid starting at 0 (where cross effects are 0 by construction and
  auto-regressive effects are 1), distinct colours, the reverse cross effect
  dashed, and a legend naming the effects.
- Implemented for `plot.type = "drift"` only; any other plot type is rejected by
  name instead of silently drawing the CoTiMA layout. Moderated fits are also
  rejected, because the simple slopes of ctsem book Section 9.3 are a separate
  step and averaging across moderator values would carry no meaning. No
  uncertainty band is drawn yet; the book obtains it from the stored draws.
- A per-study fit (`ctmaInit`) carries one drift profile per study. The ctsem
  style plots their average, which is the analogue of the book's `popmean`, and
  labels the figure accordingly.
- New `R/ctmaPlotCtsemStyle.R`; pinned by
  `tests/testthat/test-plot-ctsem-style.R` (17 assertions, no engine).


# CoTiMA2 0.15.17

- `fit$summary$estimates` is now filled for native (`ctsemjulia`) pooled fits.
  Stan fits always carried the parameter table there, native fits stored only
  `loglik`, `minus2ll` and `n.parameters`, so code reading `$summary$estimates`
  returned `NULL` after a backend switch. `.ctmaNativeEstimateTable()` builds
  the table from the engine summary through the same point-estimate route that
  `summary.CoTiMAPooledJuliaFit()` uses, and `.ctmaWrapPooledJuliaFit()` stores
  it under the Stan field name. `summary()` keeps its established engine shape
  (`parmatrices`). Pinned by `tests/testthat/test-pooled-summary-estimates.R`;
  an engine that cannot be summarised degrades to no table instead of failing.
- Documented in `?pooledJuliaFit`.


# CoTiMA2 0.15.16

- `.ctmaJuliaExtractFit()` now rejects a `study` number beyond the stored engine
  fits instead of silently returning the first one. The structural fallback below
  the range check was reachable with any out-of-range study and answered with
  study 1. Pinned by `tests/testthat/test-extract-fit-study-range.R`.
- `.ctmaStudyFitIsPerStudy()` no longer decides by comparing the length of
  `studyFitList` with the length of `studyList`. A nested CoTiMA object such as
  the one `ctmaPower()` stores passed that test whenever its field count happened
  to equal the number of studies. Every element must now be a stored engine fit
  (an empty slot from a failed study is tolerated) and no element may itself
  carry a `studyFitList`.
- The optimal time lag is computed in exactly one place. `ctmaFit()` used to
  carry its own copy of the Dormann & Griffin search; it now calls the shared
  `.ctmaOptimalTimeLag()` from `R/ctmaNativeOTL.R`, so the Stan and the native
  backend cannot drift apart. A new test checks that the native path uses the
  same grid, that the shared core matches an independent brute-force optimum on
  a 0.001 grid, and that `ctmaFit()` still reaches the helper.
- The hand-kept `.ctma_package_version` constant is gone. It was read nowhere in
  `R/` (`.ctmaVersionNote()` uses `getNamespaceVersion()`) and had already lagged
  behind `DESCRIPTION` twice, so the version can no longer disagree with itself.
  `test-backend-args.R` now pins the note against `utils::packageVersion()`.
- `tests/testthat/test-resource-cache-safety.R` covers the native default
  backend: `coresToUse` is clamped to the detected cores for `ctsemjulia` as
  well, and `ctmaFitConfig()` starts no benchmark pilot for it.

# CoTiMA2 0.15.15

- `ctmaPlot()` no longer extrapolates the default moderator values of a native
  categorical fit. Native fits carry no `summary$mod.effects`, so the category
  detection fell back to `mod.values = -2:2` and drew five curves per effect -
  for a 0/1 dummy that is extrapolation far outside the fitted categories. The
  default now uses the categories recorded in the fit's `moderatorCoding`, and
  the Stan sentinel `-999` (comparison group, drawn as "R") is no longer handed
  to the native evaluator, which would have evaluated the model at predictor
  value -999. Explicit `mod.values` still work but must name fitted categories;
  anything else is rejected with a message that lists them. Internally,
  `.ctmaPlotNativeCategoryValues()` reads the categories and
  `.ctmaPlotNativeTranslator()` maps an original category onto the centred dummy
  coding that `ctmaFit()` used, so the plot labels keep the category values
  while the engine receives the coded TI predictor. Continuous moderators are
  unchanged (`mod.values` stay in fitted units), and a moderator with more than
  two categories still needs explicit conditional curves because it requires a
  profile grid rather than a single curve. Pinned by
  `tests/testthat/test-native-pooled-plot.R`, which needs no engine.

# CoTiMA2 0.15.14

- The printed `summary()` of a CoTiMA fit reports the optimal time lag (OTL)
  sensu Dormann & Griffin (2015) again under its established field name
  `opt.lag.orig.time`. The time-scale wrapper introduced with the ctsem 4.0.0
  migration hid exactly that field from the printed view, so the OTL vanished
  from the output although every fit still stored it; only
  `opt.lag.scaled.time` and `max.effects` were printed. The fitted-time
  duplicate is now suppressed only while both time scales coincide, because
  then it would repeat the identical matrix. Stan and native `ctsemjulia`
  summaries are affected alike, and the returned summary always kept every
  field - only the printed view was incomplete. Pinned by the new print-path
  tests in `tests/testthat/test-pooled-otl-summary.R`.

- 0.15.13 had already restored the OTL *computation* for native fits, which
  never ran because `ctmaFit()` sets `fit <- FALSE` when a backend performs the
  fitting. Both steps are needed: 0.15.13 stores the values, 0.15.14 prints
  them.

# CoTiMA2 0.15.13

- `summary()` reports the optimal time lag (OTL) and the largest effects again
  for native `ctsemjulia` pooled fits. `ctmaFit()` sets `fit <- FALSE` whenever
  a backend performs the fitting, so its summary block - and with it the OTL
  sensu Dormann & Griffin (2015) and `max.effects` - never ran for native fits;
  the pooled container carried only the native engine summary. The new internal
  `.ctmaNativeOptimalTimeLag()` computes both from the native
  `ctsemjulia_diagnostics$population_matrices$DRIFT` and the observed intervals,
  using the same algorithm and grid as the Stan block, so both backends report
  the same quantities. The Stan summaries were never affected. Pinned by
  `tests/testthat/test-pooled-otl-summary.R`, which needs no engine.

- `R CMD check` release hygiene, no user-facing behaviour changed:
  - `R/ctmaTablesModerator.R` used a Unicode minus sign in the moderator table
    labels ("Mean - 1 SD"); it is now ASCII, so the package has no non-ASCII
    characters in code outside comments.
  - The bundled `CoTiMABiG_D_BO`, `CoTiMAInitFit_D_BO` and `CoTiMAPower_D_BO`
    objects stored accented citation strings ("Senécal", "Füllemann",
    "Örtqvist"). They are transliterated to ASCII, which removes the "data for
    non-ASCII characters" warning. `data/pubList_8.rda` keeps its accented
    author name because `ctmaGetPub()` searches for it literally.
  - The three `CoTiMA2:::` self-references in `R/ctmaStudyCompute.R` (needed
    because the workers run with `baseenv()` as their enclosure) now use
    `utils::getFromNamespace()`, and bare `setNames()` calls in
    `.ctmaComputeConnect()`, `.ctmaExistingREMasks()` and `.ctmaLCSExplicit()`
    are qualified as `stats::setNames()`.
  - `utils::globalVariables(c("param", "value"))` documents the ctsem parameter
    columns that `.ctmaModeratorStanDrift()` evaluates through `subset()`.

- Two stale tests were corrected. `test-ctma-re-summary-estimands.R` checked a
  `message()` with `expect_output()` (which only captures stdout), and
  `test-resource-cache-safety.R` exercised the Julia pilot path without
  selecting `backend = "julia"`, although `ctsemjulia` is the default and
  `ctmaFitConfig()` returns early for it. `.ctmaEqualNativeModel()` now names
  the actual reason ("require the same native likelihood") instead of only
  saying that binary/ordinal refits are unsupported.

# CoTiMA2 0.15.12

- Release hygiene found by `R CMD check`: the internal
  `.ctma_package_version` constant still said `"0.15.11"` while `DESCRIPTION`
  already said `0.15.12`, so the runtime version notice and the package version
  disagreed. Both now say `0.15.12`. The backend tests were also aligned with the
  native ctsem Julia backend being the default: the `formals()` order of
  `ctmaInit()`, `ctmaFit()`, `ctmaPower()` and `ctmaEqual()` is
  `c("ctsemjulia", "stan", "julia")`, and the deprecated `CoTiMAStanctArgs`
  controls are only reachable with an explicitly selected `backend = "stan"`
  (with the native default they are rejected). No user-facing behaviour changed.

- `ctmaPlot()` no longer wastes a blank page in funnel and power plots. Both
  blocks opened a page with `graphics::plot.new()` and then let the following
  `plot()` open a second one, so every funnel plot lost one page (pages 1, 3, 5
  and 7 of 8 were blank for a 2x2 drift matrix) and the power block lost one
  page at the start. The drift plots had the same defect and were fixed
  separately. Pinned by `tests/testthat/test-plot-blank-pages.R`, which draws
  both plot types on a numbered PNG device and compares every page with a
  reference blank page.

- `ctmaFit()` no longer aborts with `Argument der Länge 0` when a pooled fit is
  moderated by a single study-level moderator and one study has no value for
  that moderator. CoTiMA drops such studies from the moderator analysis as
  intended, but removing the cases turned the one-column moderator matrix into
  a vector, so the later `colnames()` call saw no dimensions and the documented
  message about a missing moderator value was never reached. Found by the
  end-to-end validation of the moderated native drift plot.

- `ctmaPlot()` draws moderated and study-varying **native** (`ctsemjulia`)
  drift plots instead of rejecting them. A predictor-varying DRIFT with a single
  fitted moderator now yields one conditional curve per `mod.values` entry, so
  the discrete-interval expected trajectories are back for moderator analyses
  as well. The curves are evaluated by the engine: the new internal
  `R/ctmaPlotNativeConditional.R` reads the active moderator from
  `model_spec$model$TIpredNames` and the `*_effect` columns of the DRIFT
  parameter rows and calls `ctsem::.ctBackendPopArrays()` for each predictor
  profile over the retained `estimate$rawposterior` draws, i.e. the same route
  the moderator tables already use. `ctmaPlot()` consumes the evaluator through
  `modelResults$MODconditional`; the Stan branch is unchanged. Study contrasts
  stay at their reference profile, the curves are point curves averaged over the
  posterior draws (no uncertainty band), and a fit with two or more active
  moderators or with random DRIFT but no single moderator is still rejected with
  a named reason instead of being replaced by a reference curve. The docs of
  `ctmaPlot()` state this behaviour.

# CoTiMA2 0.15.11

- `ctmaEqual()` gains `startValuesFromFit` (default `FALSE`). With `TRUE` the raw
  estimates of the supplied fit are transferred to the constrained layout by
  parameter name instead of asking the engine for random starts, so the equality
  refit begins at the unconstrained optimum and no longer depends on which local
  optimum a random start happens to reach. On the diagnostic data set the same
  call returned either -2LL 7166.476 or 7229.387 depending on the start; with
  `startValuesFromFit = TRUE` both attempts of every seed reach 7166.476. Tying
  parameters merges labels, so a merged coordinate starts at the mean of the
  estimates it was built from. Coordinates without a counterpart are an error;
  there is no positional fallback. The first attempt still runs from an engine
  start because the constrained layout is only known from a fitted model, so
  `refitAttempts` is raised to 2 when necessary. `$refit_attempts` records which
  attempts used the supplied fit.

# CoTiMA2 0.15.10

- The raw parameter layout of a pooled fit is now described in one place,
  `R/ctmaRawLayout.R`. `ctmaParMap()`, the systematic search behind
  `ctmaOptimizeFit()` and the native study estimates previously interpreted the
  same coordinates in three separate implementations, with different backend
  coverage. The shared helper covers both `stan` and native `ctsemjulia` fits and
  adds the stan population covariance coordinates (SDs, correlations) that the
  native branch already had. Each caller keeps its own policy: `ctmaParMap()`
  still rejects fits with study random effects, and the systematic search still
  rejects hierarchical blocks and reduced-rank covariance. Nothing changes for
  callers: keys, ordering and messages are unchanged, and the reported start
  targets are identical before and after.

# CoTiMA2 0.15.9

- `ctmaRedHet()` now resolves the joint raw draws of the pooled fit for both
  backends. Native `backend="ctsemjulia"` fits keep them in
  `estimate$rawposterior`, so discrete-time effects no longer fail with
  `'data' must be of a vector type, was 'NULL'`. A missing draw matrix is
  reported as such, naming both slots that were searched, instead of failing
  inside `as.matrix(NULL)`. Native fits with study random effects are rejected
  with a named reason.
- The native discrete-time path evaluates the population DRIFT through ctsem's
  own population evaluator. Native raw transform strings index the whole
  parameter vector (`param[2]`, `param[3]`, ...), so they cannot be applied one
  cell at a time; the evaluator applies them correctly, exactly as the
  moderator tables already do. Model-predicted study effects are formed with the
  study dummy columns set to zero, so only moderator effects remain and both
  backends agree on what `predicted` means.
- `ctmaParMap()` now maps native `backend="ctsemjulia"` fits instead of
  rejecting them with a message that named the object it had just received.
  The layout is read from `model_spec$parameter_table`, the evaluation matrices
  (`JAx`, `Jy`) are skipped, and the posterior columns are the base parameters
  followed by the time-independent predictor coefficients. The returned data
  frames match the stan mapping, so `ctmaRedHet()` and downstream code need no
  backend switch. Native fits with study random effects are rejected, and the
  posterior width is validated against the parameter table.
- Documentation: `ctmaParMap()`, `ctmaReMoments()` and `ctmaRedHet()` now state
  their backend coverage, and `ctmaReMoments()` is documented as returning a
  reduced native `parameterMap`.
- Tests: `tests/testthat/test-ctma-redhet-native.R` covers the draw resolver and
  the native guards; `tests/testthat/test-ctma-par-map.R` covers the native
  mapping. Neither needs a model fit.

# CoTiMA2 0.15.8

- `ctmaEqual()` no longer reports a coin-flip equality test. Nesting gives
  `-2LL(constrained) >= -2LL(free)`, so a constrained refit may legitimately fit
  worse than the supplied fit and independent starts can differ only by stopping
  in different local optima. `ctmaEqual()` therefore runs `refitAttempts`
  independent starts (default 5), reports the lowest -2LL, and warns when the
  starts disagree or when the refit beats the supplied fit (the impossible
  direction, which indicates a non-nested setup or a suboptimal input fit). A
  start that reaches the supplied fit's -2LL ends the search. On the three-study
  diagnostic case the two basins differ by about 62.9 -2LL units (7166.5 and
  7229.4 against a supplied 7164.6), which moved the reported p-value between
  about .17 and 1e-15 across identical calls; the lowest value is now reported.
- `ctmaEqual()` gains the arguments `refitAttempts` and `refitSeed`. Every
  attempt runs under its own recorded seed, and the attempts (seed, -2LL,
  difference, relation, selected) are returned in `$refit_attempts` together
  with `$refit_diagnostics`, so an accepted result can be recomputed. The
  caller's random stream is restored.
- Tests: `tests/testthat/test-ctma-equal-refit-guard.R` covers the nesting
  relation, the spread over starts, the -2LL readers, the argument validation
  and the recorded seed, without model fits.

# CoTiMA2 0.15.7

- Native ctsem Julia (`backend="ctsemjulia"`) is now the default for
  `ctmaInit()`, `ctmaFit()`, `ctmaFitConfig()` and `ctmaBackendDefaults()`.
  It is no longer described as experimental. Select `backend="stan"`
  explicitly for the previous engine of `ctmaInit()` and `ctmaFit()`.
  `ctmaFitConfig()` previously defaulted to CoTiMA2's own `backend="julia"`;
  select it explicitly to keep the earlier pilot. ML uncertainty remains the
  explicit CoTiMA2 Hessian setting.
- `ctmaAllInvFit()`, `ctmaPower()` (through its internal invariant fit) and
  `ctmaEqual()` now support the native backend and also default to
  `backend="ctsemjulia"`. On the bundled three-study example the native and
  Stan all-invariant fits agree to about 4e-5 in all matrices with identical
  -2LL. Select `backend="stan"` for the previous engine.
- Explicit `ctmaLCS()` intercept conversion also accepts native ctsem Julia
  fits through `ctExtract()`, with single-level and affine-transform checks.
  Point-only results have no uncertainty intervals. Legacy output is unchanged.

- Documentation: `?ctmaCompute` now states the hand-off check for distributed
  ML candidates (`tasks = "likelihood"`) as implemented: rejection on
  non-convergence, on a log-likelihood loss above `1e-7`, or on a largest
  absolute gradient above `max(0.01, 0.1 * g0)`; otherwise the native ctsem
  starting strategy is retained.
- Tests: regression tests for this check
  (`tests/testthat/test-native-start-candidate.R`), without model fits.

# CoTiMA2 0.15.6

- Add tests for public study random-effects workflows
  (`tests/testthat/test-public-study-re.R`) and the example script
  `inst/examples/study-random-drift.R`, covering `ctmaFit(model=...)` with
  `backendArgs$study_covariance = "independent"`.
- Archive historical validation material under `tools/validation/` (not part of
  the package build): summary-diagnostics report 0.14.34, ctsem 4 covariance and
  likelihood fixtures, binary identification and independent binary likelihood
  checks (2026-10-27), and guide reference replay results (2026-11-06).
- Tests: expect `study_covariance` among the `ctsemjulia` backend defaults.
- The internal package version used in the startup and call notices now
  matches `DESCRIPTION` again (it still reported 0.15.3 in 0.15.4 and 0.15.5).

# CoTiMA2 0.15.5

- Export `ctmaPRaw()` for direct use. New arguments `activeDirectory`,
  `primaryRawData`, `includeTIPreds`, `delta_t`, `missingIn`, `missingOut`,
  `export`, `exportFormat` (CoTiMA wide or ctsem long), `includeTimePoints` and
  `includeTimeIntervals`: synthesize pseudo raw data directly from an original
  raw data file (moments computed locally, missingness-pattern synthesis) and
  export them. `ctmaInit()` passes its `activeDirectory`; its synthesis
  behavior is unchanged.
- A time interval of 0.001 in `delta_t` or in `dT<k>` columns marks a missing
  time point (exported as missing in wide format, omitted in long format).
- With `primaryRawData`, `keepRangeOfVariables`, `keepIntegerVariables` and
  `keepIntegerTime` (all default TRUE) keep synthesized values within the
  observed range, keep integer-valued variables integer (pattern means exact)
  and use the most frequent integer interval; deviations are reported in
  `$rangeAudit`, `$integerRounding` and `$integerTime`.
- Exact continuous/binary listwise synthesis and aggregate missingness-pattern
  synthesis via `binaries` and `patternSummaries`; omitted groups are audited
  and mixed pairwise sample sizes never exceed supplied targets. Gaussian calls
  retain their existing behavior; only explicit seeds restore the caller's RNG
  state. Moment matching does not guarantee equivalent binary-model estimates.

# CoTiMA2 0.15.4

- Add optional ctmaFit referenceStudy selection by N, T, NT or original ID;
  retain NULL as the reproducible default and select after exclusions.
- Add experimental info selection using eligible cached native ML drift
  uncertainty, with transparent candidate scores and ineligibility reasons.
- Preserve aligned study metadata, supplied moderators and cluster labels;
  reject raw starts when reference selection changes the study order.
- Fix native ctsemjulia draw extraction for ctmaBiG and historical empty
  individual-moderator placeholders during study exclusion.

# CoTiMA2 0.15.3

- Adapt legacy Stan calls to ctsem 4 sampling arguments: omit unused sampler
  controls during optimization; forward sampling settings through sampleControl
  while retaining Stan warmup semantics and explicit-setting precedence.
- Rename the deprecated ctstanmodel argument to model for ctsem 4.
- Retain ctsem 3 argument forwarding unchanged.

# CoTiMA2 0.15.2

- Report retained divergence shares, maximum-tree-depth events and source-defined
  bulk/tail ESS separately from engine-reported sampling convergence. Missing
  diagnostic fields remain unknown; only recorded ESS targets are used.
- Add independent sampling-quality warnings to ctmaTables notes.
- Clarify explicit NUTS selection in fitting help and the User Guide; retain
  automatic sampler selection for calls that intentionally leave it unspecified.

# CoTiMA2 0.15.1

- Recover optimized ML/MAP values directly from the saved parameter vector when
  recent ctsem summaries omit their former mode column. Medians are not used as
  substitutes; draw summaries and unavailable uncertainty entries remain intact.
- Include optimized random-effect SDs and related native summary tables, and
  preserve the requested summary time interval when evaluating point matrices.
- Fix lookup of ctsem's internal matrix-unlisting helper on the Stan path.
- Validate the reporting adapter against pinned ctsem 2bf3ed79 reporting source
  without refitting or changing the installed ctsem runtime.

# CoTiMA2 0.15.0

- ML/MAP reporting defaults to optimized point estimates (mode) where available.
  Means, SDs and quantiles remain summaries of uncertainty draws.
- The mode column precedes Mean and SD. pointEstimate='mean' selects the earlier
  coefficients and Mean/SD ratios. The automatic policy does not construct
  mode/SD Wald tests.
- Older CoTiMA objects receive a reporting-policy notice when summarized,
  tabulated or converted. Missing optimized values are explicitly labelled.
- Summary and ctmaTables notes explain the estimator and uncertainty source.
- Native general notices use CoTiMA framing while live progress stays compact.

# CoTiMA2 0.14.70.9001

- Original pooled-model conversion reuses saved long data even when the wide cache is unavailable.

# CoTiMA2 0.14.70

- Added ctmaFitToModel with original, init, fit and prep conversion targets.
- Added ctmaInit(model=) and reusable-model support in ctmaFit(model=).
- Original long-data times are reconstructed and the requested time factor is applied once.
- Explicit arguments override inherited settings, including NULL and FALSE.
- Clarified WEC-centred baseline drift matrix terminology.

# CoTiMA2 0.14.69.9001

- Fix ctmaRePrep compatibility with ctsem 4 additive T0 covariance and its Julia-default setup routing. Preserve legacy Stan templates.

# CoTiMA2 0.14.69

- Enable native Julia Bayesian/MAP estimation for determined diffusions. Priors are defined on the stationary raw coordinates, not transported from unrestricted diffusion priors.
- Map study-level DRIFT random effects to the shared auxiliary coordinates while retaining saturated stationary covariance contrasts. Reject independent random effects on derived diffusion/initial covariance and person-level process coordinates.
- Preserve ML behavior and the fixed stationary-variance option. Record the prior-coordinate interpretation in fit metadata.

# CoTiMA2 0.14.64

* Support named location specifications and selective random intercepts in ctmaInit and ctmaFit. Warn about binary indicators with all connected location terms fixed at zero.

# CoTiMA2 0.14.62

* Distribute primary-study fits across local and SSH workers with `ctmaInit(backend = "ctsemjulia", compute = ctmaCompute(tasks = "studies"))`.

# CoTiMA2 0.14.60 (2026-11-13)

* Adds experimental `compute` plans to `ctmaFit()`, `ctmaInit()` and `ctmaJuliaFit()` for bundled Julia maximum likelihood: distribute one shared likelihood/gradient calculation or independent optimization starts.
* Adds `ctmaHost()` and `ctmaCompute()` with per-host worker/thread budgets, multiple SSH hosts, and an external coordinator with zero workers on the submitting laptop.
* Adds SSH connectivity checks, isolated Git source snapshots, checkpoint recovery, and persistent background jobs with `ctmaJobStatus()`, `ctmaCollect()` and `ctmaResume()`. Passwords are not stored; unattended multi-host jobs require coordinator-side authentication.
* Documents examples, setup, limitations and measured Mac/Ryzen scaling in the versioned User Guide. Distributed NUTS chains are outside scope; ctmaInit study scheduling remains sequential. Integrated subject/study random effects and priors are not supported by this distributed ML path.

# CoTiMA2 0.14.59

* Includes compact initialization notes and explicit fitted/original summary time units.
* Adds internal Lohmann FE/URE/ERE/CRE replication and a separately labelled univariate extension, with two preparation/sampling example scripts and standalone documentation.

## Development after 0.14.58: explicit summary time scales

- Conventional and pooled Julia summaries now expose fitted/original-time aliases and label the time convention. Native pooled DRIFT and DIFFUSIONcov estimates, SD/SEs and intervals are converted using the stored scaleTime; stored legacy original-scale tables are retained. Raw parameters, likelihood, z-values, ESS and R-hat are not multiplied. Native discrete-time coefficients remain at the requested fitted-time interval; the corresponding original interval is recorded. No refitting is required.

## Development after 0.14.58: compact initialization diagnostics

- Initialization identification notes now print a study-indexed table and one explanation per flag. Full original messages and parameter names are retained; use `print(fit$summary$identification_notes, details=TRUE)` or `as.character(...)`. During a single ctmaInit call, only the first two-wave warning prints its full explanation; subsequent warnings retain the study label and reference that explanation. No fits, masks or exclusions are changed.

## CoTiMA2 0.14.58 (2026-11-05)

### Study-order reproduction

- `ctmaFit(primaryStudyList=...)` now selects and orders initialization records by original study ID, keeping fits, caches, moderators and metadata aligned. Invalid or ambiguous IDs are rejected before fitting. This corrects the shuffled-optimizer raw-start handoff; raw starts still require the same model and parameter layout.

### Removed legacy controls

- Removed `experimental` and `activateRPB` from all CoTiMA2 function interfaces, internal calls and help. Behavior follows their former `FALSE` defaults; remove these obsolete arguments from existing scripts. Saved older fits can still be read. Pushbullet notifications and their package dependency were removed.

- Targeted installation tests and updated versioned Rnw guides/PDFs accompany this release. The RI reproduction does not validate projected Hessian uncertainty.

## CoTiMA2 0.14.57

- Fixed partial drift invariance: explicit invariantDrift requests enable study variation in the remaining drift effects when studyVarying is omitted; contradictory explicit settings are rejected.
- ctmaEqual rejects incompatible transformations and uses fresh starting values for its changed parameter layout.
- Corrected Inv23 and equality refits completed successfully; updated Rnw guides and PDFs.

## Development fixes after 0.14.55

- Restore native pooled common-drift plots from transformed matrices, retain time scaling, and reject conditional drift plots explicitly.
- Clarify User Guide prerequisites/backend scope and repair wrapped comments, obsolete arguments, a missing comma and LCS save code.

# CoTiMA2 0.14.55 (2026-11-04)

- Fix the 10000-byte R-name limit in determined-diffusion matrix setup with realistic parameter labels. Direct covariance expressions replace redundant Cholesky expansion without changing parameter coordinates or covariance constraints.
- Add exact matrix-setup regression tests for default labels and up to 45 study contexts, plus Lyapunov-identity and native fixed-point/gradient checks.

# CoTiMA2 0.14.54 (2026-11-04)

- Study-design partitions, identification-aware uncertainty reporting and native study-specific determined diffusion are included in this release. See the detailed entries below.

## CoTiMA2 0.14.53

- Fixes explicit indVaryingT0=FALSE being ignored in ctmaInit() and ctmaFit(). Only individual T0MEANS random effects are disabled; manifest/CINT random effects and within-person T0VAR are retained. NULL/TRUE preserve the prior automatic behavior.
- Adds setup-only regression tests for both public constructors and updates help/Rnw/PDF documentation. This fixes the documented stationary manifest-RI determined-diffusion specification without relaxing its unsupported-model guards.

## CoTiMA2 0.14.52

- Adds opt-in randomDeterminedDiffusions=TRUE to the gambling pooled ML search. Stationarity, model, scales and study order remain fixed; both parametrizations are prepared before fitting. Variant choices, R seeds, failures and convergence diagnostics are recorded; raw starting vectors are discarded.
- Updates argument help and versioned Rnw/PDF guides. Determined diffusion retains the original drift transforms and native z random-intercept safeguards. Unsupported covariance constructions are rejected.

## Development after 0.14.51

- Adds explicit stationary=FALSE and determinedDiffusions=FALSE arguments to ctmaInit() and ctmaFit(); existing default models are unchanged.
- The opt-in determined option estimates the stationary within-person covariance for supported one/two-process Gaussian ML models. It derives valid diffusion and preserves the original drift transforms and native random-intercept correlation safeguards. Unsupported constraints, priors, binary data and study-effect mappings are rejected explicitly.
- Provides an exact explicit-initial-covariance compatibility path for zero-CINT determined models on published ctsem 3.11.1, whose stationary switch is disabled. The native ctsemjulia route forwards stationary directly.
- Documents the restrictions in help and new English Rnw/PDF guides. Generated model text preserves auxiliary parameter declarations and covariance construction.

- Report unassessed weak-direction counts as NA and expose curvature_assessed. Legacy summary zeroes without recorded curvature provenance are treated as unknown; retained objects are not modified.

## CoTiMA2 0.14.51

- Add planOnly=TRUE for reviewing candidate nominations and case plans without fitting, likelihood evaluation or checkpoint writes.

- Add automatic reference and exclusion-candidate nominations with stored reasons; no refitting is performed during candidate analysis and exclusions remain explicit.

- Keep `ctmaOptimizeFit(gambling = TRUE)` as the unchanged legacy search; add an opt-in `gambling = FALSE` pooled ML workflow for fixed-model reference checks and explicitly nominated study exclusions.
- Add bounded pilots, per-case diagnostics, owned worker cleanup and fingerprint-checked checkpoints. Subset likelihoods never compete with the full-data fit; short pilots are not final inference.
- Document supported Stan/native ctsemjulia models and systematic examples in the User Guide, Julia Usage and Fit-Diagnostics Rnw files.

## CoTiMA2 0.14.50

- Preserve the native pooled Julia fit in `studyFitList` and delegate standard fit methods.
- Retain empirical wide data and study metadata in each primary-study fit.
- Repair `ctmaFitToPrep()` metadata/data recovery and explicit cached-data reuse.
- Add `emprawLong = FALSE`; opt in to additional long data in `emprawLongList` without replacing wide data or changing time units.

# CoTiMA2 0.14.49

- Match CPU control names exactly so the native optimcontrol$coreset logical flag is not mistaken for an optimcontrol$cores count. This fixes a pre-fit failure discovered in the isolated installation test.

# CoTiMA2 0.14.48

- Resource resolution honors available CPU restrictions and the requested core budget, including bundled Julia worker/BLAS products. Invalid or excessive explicit allocations fail before starting Julia.
- Owned subprocesses inherit single-thread BLAS/OpenMP limits, with the caller's environment restored on exit. This does not reconfigure an R BLAS library already loaded in the caller.
- Bundled Julia setup and fitting use a content-keyed writable user project instead of the installed package tree. Dry runs do not copy the project; dependency setup requires explicit consent.

# CoTiMA2 0.14.47

- Native ctsemjulia supports explicit quadrature refinement for optimized random-effects fits.
- Fit diagnostics distinguish checked and Laplace log likelihoods and expose source-reported optimizer resolution metadata.
- Quadrature retains integrated random-effects diagnostic safeguards; sampling and models without random effects reject this optimization-only request early.

# CoTiMA2 0.14.46

* Automatic Stan study-RE initialization follows the fitting seed (including a
  fit_args$seed override), separates chain streams and restores caller RNG state.
* ctmaOptimizeInit validates required inputs before retry execution and uses
  owned Unix fork workers without replacing the caller's foreach backend.
* ctmaGenData composes cluster cleanup with option restoration on exit.
* Existing output files now cause a clear noninteractive error unless
  silentOverwrite=TRUE; interactive rename choices recheck existing targets.

# CoTiMA2 0.14.45

* Reports cached Laplace approximation-accuracy status separately from optimizer
  convergence in ctmaFitDiagnostics(), native summary footers and table notes.
* Preserves unresolved or missing accuracy verdicts: an operational status of
  "checked" is not interpreted as an accuracy pass. No check or fit is rerun.
* Reports stored integration gap, maximum standardized shift and correction
  application when available, without altering parameter estimates or intervals.

# CoTiMA2 0.14.44

* Corrects mixed per-manifest mean specifications such as `c("mmV1", 0)`;
  explicit vectors no longer fail a scalar `if` condition or lose fixed entries.
* Adds regression coverage for vectors, numeric fixed values, scalar zero and auto.
* Documents the distinction between a binary measurement offset and a dynamic
  CINT, including why an initial mean fixed at zero does not encode a nonzero
  binary baseline prevalence. This is model guidance, not automatic refitting.

# CoTiMA2 0.14.43

* Reports stored bundled NUTS Rhat, bulk ESS and divergences in ctmaFitDiagnostics without refitting.

* Rejects unsupported bundled Julia MAP requests instead of silently fitting ML.
  Use `ctsemjulia` or `stan` with `optimize=TRUE, priors=TRUE` for MAP.
* Bayesian bundled Julia uncertainty uses retained posterior draws without
  requiring a likelihood Hessian at the initialization point.
* Filters removed inert Stan optimizer defaults only when the installed ctsem
  rejects them; explicit unsupported non-default requests produce an error.
* Routes pooled Stan fitting through the compatibility wrapper.
* Supports ctsem 4's renamed matrix registry in transformed study summaries.

# CoTiMA2 0.14.42

* Implements ctsem 4 z covariance conversion in the bundled Julia engine; previous off-diagonal code-2 fits need refitting. Unknown future codes fail before engine startup.
* Accepts native sampleControl$iter without changing its semantics.
* Separates posterior convergence from placement status, handles native pooled storage, and reports stored transformed diagnostics and SMC's non-applicable Rhat correctly.
* Corrects table convergence notes and reuses retained native matrix summaries.
* Clarifies the explicit Hessian default and native runtime selection.

# CoTiMA2 0.14.41

* Table notes now distinguish posterior convergence from optimizer placement, flag stored transformed Rhat, and use native resultsSummary caches.

* `ctmaTables()` now accepts `fontSize = 10` (points) for titles, headers,
  cells and notes in Word, XML, TeX and PDF exports.

## Regular Stan table compatibility (2026-10-29)

* Reads joint population DRIFT arrays from regular optimized and sampled Stan fits.
* Reconstructs missing optimized-fit caches from retained raw draws through the
  fitted Stan program, with Kalman filtering disabled and no model refitting.
* Correctly labels native ML, MAP and Bayesian fits from their direct args fields.
* Retains native-summary precision for four-decimal tables, avoids partial cache
  name matching, and preserves a wrapper's CT representation during DT refresh.
* Validated against regular ctsem 3.11.1 and an existing 2000-draw CoTiMA benchmark.

# CoTiMA2 0.14.40

## Table presentation options (2026-10-29)

* layout selects portrait (long, default) or landscape (wide) pages consistently
  across Word, XML, TeX and PDF exports. Oversized tables continue in column panels.
* sortBy groups ctmaInit estimates by study (default) or by parameter.
* rowLayout keeps one parameter per row (default), combines DRIFT entries, or
  combines all selected parameters with grouped parameter/statistic headers.
* Numeric long-format values and safe staged output publication are preserved.

# CoTiMA2 0.14.39

## Saved-fit table summaries (2026-10-29)

* ctmaTables defaults to four display decimals.
* Missing statistics and DT uncertainty can be regenerated from saved native fits
  with summary(timeinterval=lag), with one consent for all primary studies.
* recomputeSummary="yes" permits batch use; no models are refitted and raw point
  estimates are never treated as uncertainty draws.

# CoTiMA2 0.14.38

## Table selectors and primary-study summaries (2026-10-28)

* Accepts bare, case-insensitive matrix families such as parameters=c(drift, diffusion).
  Quoted selectors and character-vector variables remain supported.
* Presents every primary study from a ctmaInit aggregate summary with original study
  labels, retained uncertainty and explicit aggregate fit-statistic notes; no refitting.
* Preserves unavailable statistics as unavailable and aligns study/parameter text
  columns in Word and TeX exports.

# CoTiMA2 0.14.37

## APA tables (2026-10-28)

* Adds ctmaTables() with checked summary agreement, named/matrix parameter selection,
  source-aware statistics, interactive selection and APA-style Word/XML/TeX/PDF exports.
* Adds joint-draw DT effects at selected fitted-time lags and coordinate-aligned model comparisons.
* Exports are staged; existing outputs require explicit overwrite. Unsupported summaries
  and unavailable statistics fail explicitly rather than fabricating transformed values.
* Documents optional Word/PDF dependencies and the limits of legacy summary provenance.

# CoTiMA2 0.14.36

## Power analysis refactoring (2026-10-28)

* Separates validation, invariant fitting/loading, matrix extraction, implied moments,
  regression effects, power probabilities, integer sample-size search and result assembly.
* Verifies unrestricted Gaussian regression eligibility for direct covariance calculations.
  Supports explicit restricted Gaussian regression syntax through a lavaan fallback, with
  console and stored summary notes identifying the calculation route.
* Corrects negative-effect p-values, two-wave and higher-dimensional calculations, lag
  bounds, reduced hypotheses, root boundaries and tied optimal-lag selection.
* Fast default power includes both rejection tails. useMBESS=TRUE retains the legacy
  probability convention. Missing post-hoc powers stay NA instead of becoming zero.
* Restores original time units from invariant-fit scaling metadata. Reduced-fit caches
  now validate covariance/model metadata and are reused across requested power levels.

# CoTiMA2 0.14.35

## Plotting corrections (2026-10-28)

* Correct forest pooled confidence intervals and funnel confidence limits.
* Correct time-range indexing, axis positions, power-only plots and fractional-lag selection.
* Handle multiple fits, legacy example objects and per-fit moderator/lag mappings.
* Export uniquely named PNG files in the requested directory, including headless sessions.

# CoTiMA2 0.14.34

- Separates optimizer, identification, transform-saturation and posterior
  diagnostics in Julia fit summaries. Adds ctmaFitDiagnostics() for stored
  fits without refitting or starting Julia. Unknown diagnostics remain unknown.
- New native fits cache population matrices for a labelled heuristic flag
  when binary linear-predictor SD exceeds 10; no parameter is fixed or changed.
  Optimizer convergence is explicitly not a certificate of identification,
  reliable standard errors or likelihood accuracy.

# CoTiMA2 0.14.33

- Updates the ctsemjulia adapter for upstream revision 57a9758d: supports
  automatic sampling plus explicit nuts, saem, map and smc kernels, particles
  and coreset controls. NULL defaults delegate tuning and process allocation
  to ctsem, avoiding implicit NUTS controls that would invalidate SMC.
- Exposes backendArgs$intoverpop independently of the sampler in ctmaInit()
  and ctmaFit(). Rejects contradictory targets and SAEM placement without
  random effects early. Reports the native resolved route; joint sampling
  now has ctsemjulia_mode='joint', independent of its sampler.

# CoTiMA2 0.14.32

- Restricts `ctmaBiG()` SE validation to the DRIFT parameters used in its
  analysis. Zero SEs for fixed DIFFUSION/T0VAR cells no longer stop the fit.
  Invalid drift SEs are reported with study, matrix and parameter name;
  excluded studies are ignored. Empty estimation-problem lists no longer
  trigger a warning about failed primary-study fits.

# CoTiMA2 0.14.31

- Makes generated `ctModelText` easier to edit: the default model name is
  `m`, matrices use `matrix(..., nrow = ..., ncol = ...)`, and numeric values
  have no integer `L` suffix. The parameter table uses `data.frame()` and
  preserves post-construction constraints.

# CoTiMA2 0.14.30

- Fixes a post-fit `ctmaInit()` crash when a DIFFUSION or T0VAR interval
  diagnostic occurs without a preceding DRIFT diagnostic. Problems are now
  recorded independently with study and matrix-family labels; diagnostics
  cannot index an empty list or append a later study's problem to an earlier
  study. Missing parameter labels receive matrix-index fallbacks.

# CoTiMA2 0.14.29

- Adds Bayesian sampling to `backend = "ctsemjulia"` for `ctmaFit()` and
  `ctmaInit()` with compatible ctsem 4.x development versions. Native sampler
  settings are supplied through `backendArgs$sampleControl`; both `"nuts"`
  and `"saem"` are supported together with their common and sampler-specific
  controls. Random-effect NUTS fits retain the Laplace-marginal target, while
  SAEM uses `placement = "saem"` by default and samples the joint posterior.

# CoTiMA2 0.14.28

- Supports both generations of the experimental ctsem Julia/Laplace API:
  earlier versions exporting a separate `ctLaplaceCorrect()` function and
  ctsem 4.0.0 or newer versions integrating correction and refinement into
  `ctLaplaceCheck()`. The `ctsemjulia` availability check now reports the
  detected interface in `laplace_correction` instead of incorrectly rejecting
  the integrated API because `ctLaplaceCorrect()` is no longer exported.

- Suppresses ctsem's Stan-specific binary-approximation comparison while
  generating setup data for `backend = "julia"`. The Julia likelihood remains
  active, and all genuine setup warnings continue to be shown.

# CoTiMA2 0.14.27

- Preserves the complete fitted DRIFT and DIFFUSION matrices in `ctmaInit()`
  summaries when users fix selected matrix elements numerically. Fixed elements
  are no longer removed before assigning the full matrix-element names, and
  DIFFUSION results are no longer filtered using the free-parameter positions
  of DRIFT.

# CoTiMA2 0.14.26

- Fixes custom diffusion specifications in `ctmaInit()`. Free labels and fixed
  numerical values are now transferred correctly instead of referring to the
  nonexistent `diffParamsParams` object. Custom drift specifications now also
  preserve fixed nonzero values, and both specifications receive explicit
  dimension checks.
- Suppresses ctsem's internal “Maximum likelihood estimation requested” message
  during setup-only generation. The CoTiMA2 Julia backend now reports ML or
  Bayesian NUTS explicitly according to the estimator actually requested.
- Makes Bayesian NUTS robust to invalid intermediate covariance proposals in
  the CoTiMA2 Julia backend. Non-positive-definite, singular, and related
  numerical trial points are now rejected normally instead of terminating the
  complete chain with a `PosDefException` or nested `TaskFailedException`.
- Clarifies that the OTL printed by `summary()` is calculated from the mean
  estimated drift matrix. `ctmaOTL(..., CI = TRUE)` now repeats the numerical
  search across transformed drift draws and reports median OTLs and uncertainty
  intervals for ML/MAP or Bayesian fits. Lists and three-dimensional arrays of
  drift matrices are also supported.
- Preserves the requested binary manifest types when `ctmaInit()` rebuilds a
  model for process-based `randomIntercepts = "CINT"` or `"MANIFEST"`.
  Previously, the replacement model reverted to ctsem's all-continuous
  default even when `binaries` had been supplied.
- Corrects missing-row detection in `ctmaShapeRawData()`. Observed values or
  timestamps that sum to zero are no longer mistaken for entirely missing
  rows, including person-standardized data. The `withinTimeA` T0 check now
  tests actual completeness rather than numeric sums.
- Uses exact time-point suffixes in `ctmaShapeRawData()`, so matching `T1` no
  longer unintentionally includes `T10`, `T11`, and later waves. Long-to-wide
  wave counting now also uses the distinct numeric time suffixes.
- Restores the Stan path with the current ctsem development version. The
  removed historical `vb = FALSE` control is now discarded before calling
  `ctsem::ctFit()`, while a genuine `vb = TRUE` request produces an explicit
  CoTiMA2 error recommending ML/MAP optimization or Bayesian sampling.

# CoTiMA2 0.14.23

- `ctmaInit(..., fit = FALSE)` and `ctmaFit(..., fit = FALSE)` now return an
  executable `ctModelText` representation of the generated ctsem model. The
  returned summary explains that `eval(parse(text = result$ctModelText))` can
  be used to reconstruct the model, including CoTiMA2's final parameter table
  and post-construction constraints.

# CoTiMA2 0.14.22

- Adds `backend = "ctsemjulia"` support to `ctmaFitConfig()`. The function
  validates the matching unfitted model and native ctsem Julia/Laplace
  controls, retains them in `$recommended`, and reports setup time. It does
  not run CoTiMA2-specific subject-thread or ForwardDiff-chunk benchmarks,
  which are unavailable through the native ctsem interface.

# CoTiMA2 0.14.21

- Prefixes warnings generated while fitting or summarizing primary-study
  models in `ctmaInit()` with the study's position and, when available, its
  study number and source. Deferred warnings therefore remain attributable to
  the correct primary study.

# CoTiMA2 0.14.20

- Revises the Julia usage guide around the current high-level workflow:
  CoTiMA2's `backend = "julia"` can now fit both primary-study models in
  `ctmaInit()` and the pooled model in `ctmaFit()`.
- Adds a comparison of the `"stan"`, `"julia"`, and `"ctsemjulia"`
  backends, documents `ctmaInit()` thread allocation and uncertainty behavior,
  and adds workflow-specific `ctmaBackendDefaults()` examples.
- Retains `ctmaJuliaFit()` as the documented low-level validation and
  diagnostic interface, while removing obsolete `julia_file` placeholders
  from ordinary installed-package examples.
- Updates the workflow diagram and end-to-end template to use direct backend
  selection and `ctmaFitConfig()`.

# CoTiMA2 0.14.19

- Clarifies in every help page exposing backend controls that
  `ctmaBackendDefaults()` without arguments returns the Stan list rather than
  defaults for every backend.
- Makes the effective `ctsemjulia` ML default visible as
  `optimcontrol$uncertainty = "hessian"`, matching ctsem and providing standard
  errors and intervals for ordinary fits. Development diagnostics can still
  skip post-fit uncertainty explicitly with `estonly = TRUE`.

# CoTiMA2 0.14.18

- Normalizes optimizer diagnostics returned by the current ctsem 3.12.0
  `juliaFit` API under `$ctsemjulia_diagnostics`, while retaining the native
  `$optim` and `$estimate` components unchanged. The normalized view records
  convergence, gradient norm, iterations, and the number of converged inner
  Laplace modes.
- Marks native `subject_loglik` output as unsuitable for personwise LOO or
  WAIC when study-level random effects are integrated, or when the backend
  returns a constant placeholder vector. The original values remain available
  for reproducibility.
- Documents a reproducible native-Laplace reference-fit and inner-tolerance
  sensitivity workflow.

# CoTiMA2 0.14.17

- `ctmaFit(backend = "ctsemjulia")` now accepts pooled models containing
  subject-level random effects without requiring an additional study-level
  random effect. Thus, for example, `indVarying = "MANIFEST"` can use native
  Laplace integration while ordinary study-indicator effects remain fixed.
  Such subject-only models no longer construct an unused outer study-grouping
  level or print the corresponding study-membership message.

# CoTiMA2 0.14.16

- `ctmaInit(backend = "ctsemjulia")` now supports native ctsem Julia
  maximum-likelihood fits of individual primary studies. Models without
  person-level random effects use direct ML; ctsem's `intoverpop = "auto"`
  selects Laplace integration when the primary-study model contains such
  effects. The initial implementation requires `doPar = 1` to avoid nested
  R/Julia parallelism.
  Native `popsd` and raw-correlation summaries are converted into CoTiMA2's
  random-effect SD, covariance, and correlation output. In `ctmaInit()`,
  `indVarying` requests person-level variation and activates Laplace
  integration; `randomIntercepts` instead adds explicit latent intercept
  processes.

- Every CoTiMA function exposing a `backend` argument now detects an explicit
  `backend = "ctsemjulia"` request. If the compatible native ctsem Julia API is
  absent, the error provides an at-your-own-risk recipe that installs Charles
  Driver's `juliaFit` branch and `JuliaConnectoR` into an isolated R library,
  without replacing the user's production ctsem installation.

- `ctmaFit(backend = "ctsemjulia")` now uses native ctsem Julia ML directly
  for models without random effects and retains the Laplace path when subject-
  or study-level random effects are requested. The fitted object records the
  selected route in `$ctsemjulia_mode`.

# CoTiMA2 0.14.14

- Renamed package documentation sources from `CoTiMA_...` to `CoTiMA2_...`
  and synchronized the User Guide filename and title page with package version
  0.14.14. The tarball build script now stops when the User Guide name or
  embedded version does not match `DESCRIPTION`.
- Added `ctmaStudyCodingBenchmark()` for a controlled, paired comparison of
  dummy and weighted study coding with identical Stan settings, seeds, model
  arguments, and data. It reports runtime per post-warmup iteration,
  divergences, tree-depth saturation, leapfrog effort, acceptance, R-hat, and
  effective sample size while clearly treating short runs as computational
  diagnostics rather than substantive posterior analyses.
- Documented that simulations with identical true effects across studies are
  useful for isolating coding-related computational geometry but do not test
  behavior under genuine between-study heterogeneity.

# CoTiMA2 0.14.13

- Fixed Stan Bayesian fits started through `ctmaFit()`, `ctmaAllInvFit()`, or
  `ctmaInit()` so that an unspecified warmup is set to half of `iter` instead
  of being passed to ctsem as zero warmup. An explicit `backendArgs$warmup`
  override is now supported and validated.
- Added a short study-coding diagnostic under `tools/` to compare dummy and
  weighted design geometry and, optionally, bounded Julia optimization pilots.

# CoTiMA2 0.14.12

- Hierarchical summaries now distinguish the transformed raw-scale population
  centre from the equal-study average of transformed study parameters. The
  latter is calculated within every posterior draw and is normally the
  meta-analytic natural-scale estimand.
- Added equal-study posterior summaries for jointly transformed T0VAR and T0
  covariance elements. Calling `summary()` prints a concise interpretation of
  the different population, study-specific, and heterogeneity estimands.

# CoTiMA2 0.14.11

- Added backend-independent, parameter-selective primary-study contrasts via
  `studyCoding` and `studyVarying`. The defaults use dummy coding and allow
  `CINT`, `DIFFUSION`, and `T0VAR` to differ between studies while keeping
  DRIFT invariant unless explicitly requested.
- Deprecated `WEC=TRUE`; it now maps to weighted study coding for `CINT`,
  `DIFFUSION`, and `T0VAR`. Weighted DRIFT heterogeneity analyses must include
  `"DRIFT"` explicitly in `studyVarying`.
- Updated `ctmaRedHet()` validation and the user and Julia-diagnostics guides
  for the new study-coding interface.

# CoTiMA2 0.14.10

- Added `ctmaTransformJuliaFit()` to calculate constrained ctsem and
  study-specific point transformations from a completed Julia fit without
  optimization, a Hessian, covariance estimation, or uncertainty draws.
- Added the standalone `CoTiMA_Julia_Fit-Diagnostics.Rnw` guide, including a
  decision tree for parallel-backend, optimizer, study-design, local-parameter,
  transformed-point, and Hessian diagnostics.
- `ctAddJuliaSamples()` and `ctmaTransformJuliaFit()` now also accept diagnostic
  preparation objects that store the matching ctsem setup under `$fit`.

# CoTiMA2 0.14.9

- Added a guarded Julia ML subset warm start. With
  `backendArgs$warm_start = "auto"`, CoTiMA2 samples complete persons within
  studies, enlarges the requested fraction for base-parameter count,
  repeated-measurement, study-coverage, and binary-category requirements, and
  optimizes base parameters while TI effects remain zero.
- A subset candidate is accepted only when its full-data objective is finite
  and no worse than the ordinary start. Explicit `inits` disable the pilot.
  Detailed selection, optimization, validation, and timing diagnostics are
  retained in `fit$warm_start` and `fit$warm_start_timing`.

# CoTiMA2 0.14.8

- `ctmaFit(backend="julia", indVarying="CINT")` and its `"MANIFEST"`
  counterpart now use a Julia-compatible augmented phantom-process model
  instead of ctsem's unsupported state-dependent `nindvarying` branch.
- The restricted model freely estimates one pooled person-level
  random-intercept covariance matrix while fixing all TI effects on phantom
  variances and T0--phantom covariances. Phantom means and their TI effects
  remain available. The returned argument list records
  `randomInterceptStructure = "pooled"`, providing an explicit extension point
  for later study-random-effects or Laplace estimation.

# CoTiMA2 0.14.7

- Removed captured scalar and array aliases from threaded likelihood and
  gradient reductions. Each worker now updates only its explicitly indexed
  partial accumulator. Subject-level diagnostics established that the
  numerical subject kernel itself was exactly reproducible and localized the
  race to this reduction layer.

# CoTiMA2 0.14.6

- Subject-parallel likelihood and gradient loops now use static thread
  assignment. A new subject-level consistency diagnostic localizes any
  remaining serial-versus-parallel discrepancy.
- ctmaFitConfig() no longer ranks thread counts when both concurrent
  components have fallen back to their deterministic serial implementations.
  Candidate timings are repeated and ranked by their medians.
- Short carefulFit pilots now consider raw-gradient reduction in addition to
  objective improvement per second, making their recommendation more relevant
  to eventual convergence.

# CoTiMA2 0.14.5

- Added an independent repeatability and serial-agreement gate for concurrent
  numeric likelihood evaluation. Likelihood and gradient parallelism are now
  enabled separately only when their own complete-model checks pass.
- Replaced spawned likelihood reductions with bounded, indexed
  `Threads.@threads` partial sums. If either parallel component is unstable,
  the optimizer automatically uses its deterministic serial counterpart, so
  the objective and gradient always describe the same function.

# CoTiMA2 0.14.4

- Reintroduced bounded parallel subject gradients using indexed
  `Threads.@threads` reductions instead of spawned task closures. Before ML or
  Bayesian estimation, Julia now compares the complete serial and parallel
  gradients at the common starting vector. Parallel AD is enabled only when
  the maximum relative coordinate difference is at most `1e-10`; otherwise it
  automatically retains the exact serial gradient while keeping numeric
  likelihood evaluations parallel.

# CoTiMA2 0.14.3

- Julia now uses subject-task parallelism only for ordinary numeric likelihood
  evaluations. ForwardDiff likelihoods, gradients, and Hessians use the
  serial-safe path because concurrent dual-number evaluation was shown to
  disagree with the exact serial derivative on TI-predictor models.
- Setup-only `ctmaJuliaFit(estimation="none")` calls no longer calculate
  Hessian uncertainty unless `uncertainty=TRUE` is explicitly requested.

# CoTiMA2 0.14.2

- Fixed concurrent subject reductions so every spawned Julia task captures
  its own immutable subject range and owns its likelihood, gradient, or
  Hessian accumulator. This restores agreement between serial and concurrent
  differentiation for TI-predictor models.

# CoTiMA2 0.14.1

- Julia ML optimization now retains the best finite objective evaluated in
  every optimization stage. A stalled `ObjectiveIncreased` or `NoXChange`
  endpoint can no longer replace a better accepted point or be propagated to
  the next stage.
- Joint and staged Julia optimization automatically retry stalled stages with
  initial steps reduced by factors of ten, while reporting the total optimizer
  work across attempts.

# CoTiMA2 0.14.0

- Added `ctmaFitConfig()`, a time-budgeted configuration pilot accepting the
  model-building arguments of `ctmaFit()`. Julia pilots rank combinations of
  subject concurrency and ForwardDiff chunk size, then compare short joint and
  staged (`carefulFit`) optimizer pilots. Stan controls are validated and
  retained with setup timing reported.
- Julia thread-pool capacity now defaults to `julia_threads = "auto"`, resolved
  as the CPUs available to the R process minus one. The new runtime-adjustable
  `subject_threads` control limits concurrent subject-processing tasks without
  requiring an R restart.
- Replaced thread-ID-indexed static subject reductions with independent
  task-local reductions for likelihoods, gradients, study-RE gradients, and
  Hessians.

# CoTiMA2 0.13.8

- Fixed the bundled Julia environment by resolving `ForwardDiff` and `Optim`
  as direct dependencies and added an actionable setup error if required Julia
  packages are unavailable.

# CoTiMA2 0.13.7

- Added `Julia_Install.Rnw`, a beginner-oriented installation guide with
  separate copy-and-paste instructions for Windows, macOS, and Ubuntu/Linux,
  including R upgrades, JuliaCall rebuilding, verification, and troubleshooting.
- Julia backend requests now print the R command that opens the Julia
  installation and troubleshooting guide.
- Simplified the internal ctsem setup notice, suppressed duplicate version
  notices from nested CoTiMA calls, and silenced Julia's project-activation
  output.
- Declared `ForwardDiff` and `Optim` as direct dependencies of the bundled
  Julia project so that `ctmaJuliaSetup()` installs everything loaded by
  `CtsemJulia.jl`.

# CoTiMA2 0.13.6

- Added `CoTiMA_RI_Random_EFfects.Rnw` as the fourth maintained vignette,
  documenting random-intercept CoTiMA with study-level random effects.

# CoTiMA2 0.13.5

- Prevented extreme binary-logit predictions from rounding to exact zero or
  one and producing a singular Bernoulli innovation variance.
- Julia's staged optimizer now treats positive-definiteness, singularity, and
  threaded task failures in gradient callbacks as rejectable line-search trial
  points instead of aborting the complete fit.
- Renamed the Julia and random-effects guide sources to
  `CoTiMA_Julia_Usage.Rnw` and `CoTiMA_Random_Effects.Rnw`.

# CoTiMA2 0.13.4

- Consolidated the combined hierarchical and moment-based random-effects guide
  into the canonical package vignette directory.
- Added the general CoTiMA 1.0.4 guide and its figure assets to the vignette
  sources, yielding three maintained Rnw guides: general use, Julia, and
  random effects.
- Added the small random-effects recovery simulation under
  `tools/random-effects-validation/` and adapted it to load CoTiMA2 directly.
- The local build helper now compiles every Rnw source and installs its PDF
  under `inst/doc` before building the source tarball.

# CoTiMA2 0.13.3

- Consolidated the Julia guide into one canonical package vignette, removed
  duplicate/generated vignette build files, and added a reproducible local
  build-and-install verification script.
- Updated the guide's integration-status section to describe the Julia backend
  as an existing package feature rather than future work.

# CoTiMA2 0.13.2

- Expanded the Julia usage vignette with binary-variable syntax, CINT versus
  MANIFESTMEANS parameterizations, their identification rationale, validation
  rules and exemptions, and details of the Julia binary likelihood.

# CoTiMA2 0.13.1

- Added Julia estimation for mixed continuous and binary manifest-variable
  models. The Julia likelihood now includes binary-logit probabilities,
  Bernoulli log-likelihood contributions, Bernoulli observation variance in
  the extended Kalman update, and ctsem-compatible measurement Jacobians.

# CoTiMA2 0.13.0

- Added model-specification checks for binary manifest variables. Every
  binary variable must have either a freely estimated connected CINT or a
  freely estimated MANIFESTMEANS parameter; specifications with neither now
  stop before fitting. CINT and manifest-mean vectors are also checked against
  their latent and manifest dimensions.

# CoTiMA2 0.12.9

- Julia maximum-likelihood fits now estimate Hessian-based uncertainty and
  transformed standard errors and confidence intervals by default, including
  direct `ctmaJuliaFit()` calls. Stan continues to estimate uncertainty by
  default through `optimcontrol$estonly = FALSE` and positive
  `optimcontrol$finishsamples`.

# CoTiMA2 0.12.8

- Restored the Julia setup and executable-discovery source in source-package
  builds so automatic Julia discovery works on macOS, Linux, and Windows.

# CoTiMA2 0.12.7

- Increased the default Julia ML optimization ceiling from 100 to 5,000
  iterations for direct `ctmaJuliaFit()` calls and higher-level workflows.

# CoTiMA2 0.12.6

- Julia fits now print the effective Julia and BLAS thread counts.
- `ctmaFit(backend = "julia")` now automatically translates `coresToUse`
  into a Julia resource configuration when users have not explicitly supplied
  Julia worker/thread controls. ML uses the resolved cores for subject
  parallelism (or divides them across multistarts), Bayesian estimation divides
  them across concurrent chains, and BLAS remains single-threaded to avoid
  nested oversubscription.
- Audited the other Julia fitting entry points. `ctmaInit()`,
  `ctmaAllInvFit()`, `ctmaEqual()`, and `ctmaPower()` now identify themselves
  correctly in their automatic-allocation notes; `ctmaOptimizeFit()` now also
  derives its Julia allocation from `coresToUse`; and `ctmaReFit()` reports its
  effective main-process Julia and BLAS thread counts.

# CoTiMA2 0.12.5

- Suppressed the misleading "No model is fitted" banner when `ctmaFit()`
  internally prepares a `fit = FALSE` ctsem model for immediate Julia
  estimation. The banner remains visible when users explicitly request
  `fit = FALSE`.

# CoTiMA2 0.12.4

- `ctmaGenData(ctmaExtract = FALSE)` now prints a follow-up
  `ctmaExtract()` command containing the actual `activeDirectory`. The new
  optional `resultName` argument inserts the user's result-object name; when
  it is omitted, the note clearly identifies the placeholder that must be
  replaced.

# CoTiMA2 0.12.3

- Improved conflict handling in `ctmaLoadExamples()`. Its default error now
  explains how to remove or rename conflicting objects or deliberately use
  `overwrite = TRUE`. Deliberately overwritten values are additionally saved
  in `ctmaSecuredObjects`, including distinct backups across repeated loads.

# CoTiMA2 0.12.2

- Fixed false modification reports in `ctmaUnloadExamples()` for complex fit
  objects containing environments, external references, or lazily evaluated
  components. Loaded values are now retained by reference and compared with
  `identical()`, relying on R's copy-on-modify behavior. Added an integration
  test that loads every packaged example, changes one object, and verifies
  that only this object remains.

# CoTiMA2 0.12.1

- Replaced all internal dependence on the exported `CoTiMAStanctArgs` object
  with a private factory that returns a fresh Stan-default list for every
  call. `ctmaBackendDefaults("stan")` is now the canonical public accessor.
- Retained `CoTiMAStanctArgs` temporarily as a deprecated compatibility
  snapshot and retained the legacy function arguments with deprecation
  notices. Removed its redundant user-guide example-data copy.

# CoTiMA2 0.12.0

- Migrated `ctmaRedHet(dt=)` to a backend-neutral raw-draw map. Discrete-time
  residual effects are now calculated draw by draw as the difference between
  matrix exponentials of the complete study DRIFT and its moderator-predicted
  DRIFT, before estimating residual heterogeneity.
- Packaged user-guide objects are no longer attached automatically. Use
  `ctmaLoadExamples()` to load selected examples explicitly and
  `ctmaUnloadExamples()` to remove only examples that remain exactly
  unchanged. `ctmaPrep()` now constrains all name-based lookups to its caller.

# CoTiMA2 0.11.1

- Migrated the continuous-time `ctmaRedHet()` path to the corrected shared
  two-stage meta-analysis calculations used by `ctmaBiG()`.
- Heterogeneity reduction is now based on WEC-reconstructed residual study
  effects around moderator-predicted study means. The aligned result table
  reports unconditional and moderated residual variance and proportional
  reduction, while retaining Q, I-squared, and descriptive dispersion as
  secondary diagnostics.
- Added backend-neutral extraction, explicit handling of zero denominators and
  negative reductions, S3 print/summary methods, and validation tests.

# CoTiMA2 0.11.0

- Added ctmaReRedHet() to compare residual study-level random-effect
  variances before and after including moderators. It reports
  parameter-specific pseudo-R-squared reductions, independent cross-posterior
  Monte Carlo intervals, threshold probabilities, and an overall reduction in
  the sum of marginal variances.
- Added strict comparability checks for studies, random-effect
  specifications, transformations, covariance structures, and priors.
- Documented the moderator heterogeneity-reduction workflow and its
  interpretation limits in the Julia/CoTiMA methodology vignette.

# CoTiMA2 0.10.2

- Corrected `ctmaPub()` author matching across common `Surname, Initials` and
  `Initials; Surname` formats and stopped treating labels such as `Study1` as
  authors.
- Corrected recency aggregation for functions other than `sum`, and corrected
  exclusion of individual publication years.
- Added input validation and returned author-matching diagnostics.

# CoTiMA2 0.10.1

- Added backend-independent primary-study extraction to `ctmaBiG()`.
  Transformed results from Stan and Julia `ctmaInit()` fits now enter the same
  validated meta-analysis implementation, including mixed-backend objects.
- `ctmaBiG()` now records the detected backend for every included study and
  gives an actionable error when a Julia fit lacks transformed draws.

# CoTiMA2 0.10.0

- Corrected `ctmaBiG()` common- and random-effects calculations: two-sided
  p-values, non-negative DerSimonian--Laird heterogeneity, parameter-specific
  study counts, corrected H-squared/I-squared intervals, and prediction
  intervals that include uncertainty in the pooled mean.
- Corrected T0 covariance standard-error extraction and discrete-time z-curve
  input selection in `ctmaBiG()`.

# CoTiMA2 0.9.99

- Added `backend` and `backendArgs` to `ctmaEqual()`, with Stan retained as
  the default and Julia ML/Bayesian fitting routed through the shared backend
  infrastructure.
- `ctmaEqual()` now accepts both conventional `CoTiMAFit` inputs and the
  compact `ctmaJuliaFit` objects returned by Julia-based `ctmaFit()` calls.
- Equality-constrained study-parameter summaries now use unique display row
  names when several matrix cells share one parameter.
- Fixed `ctmaEqual(NULL)` so that it reports the intended input error instead
  of dereferencing the missing object first.

# CoTiMA2 0.9.98

- Added `backend` and `backendArgs` to `ctmaPower()`. Its internal invariant
  model now uses either Stan (default) or Julia consistently, including
  resource allocation, finish-sample mapping, and stored backend metadata.
- Fixed one-variable long-data filtering in `ctmaPower()`.

# CoTiMA2 0.9.97

- Added a central backend-aware core resolver. Stan/R worker counts are
  conservatively capped to avoid exhausting R connections on many-core hosts;
  Julia keeps its thread-based allocation.
- Added the public `backend` and `backendArgs` interface and Julia ML/Bayesian
  route to `ctmaAllInvFit()`; Stan remains the default backend.

# CoTiMA2 0.9.96

- `ctmaInit(finishsamples=...)` now maps to Julia's `transformed_draws`
  unless `backendArgs$transformed_draws` is supplied explicitly.

# CoTiMA2 0.9.95

- Resolves negative `coresToUse` values before allocating Julia resources;
  for example, `coresToUse = -1` uses every detected core except one. ML,
  multistart ML, and Bayesian chains receive an automatic allocation unless
  the user supplies an explicit Julia thread control in `backendArgs`.
- Labels the elapsed time reported on exit from each principal workflow as its
  total wall-clock execution time, distinguishing it from nested fit,
  transformation, or per-study timings.

# CoTiMA2 0.9.94

- Maps `indVarying = "MANIFEST"` and `indVarying = "CINT"` to CoTiMA's
  Julia-compatible latent pseudo-process random-intercept formulation within
  `ctmaInit()` only. When not overridden in `backendArgs`, `coresToUse` now
  supplies `julia_threads` for this workflow. Julia ML single-study fits use
  5,000 optimizer iterations; automatically translated pseudo-process fits use
  a 0.05 raw-gradient tolerance unless the user supplies another value.
- Fixes pseudo-process construction for one or any other number of latent
  variables and retains a ctsem transformation object so Julia fits can feed
  CoTiMA's random-intercept covariance summaries.

# CoTiMA2 0.9.93

- Adds the experimental Julia ML and Bayesian backend route to `ctmaInit()`,
  retaining ctsem-transformed single-study summaries for downstream CoTiMA2
  workflows.

# CoTiMA2 0.9.92

- Reports wall-clock execution time when each principal workflow exits,
  including exits caused by an error.

# CoTiMA2 0.9.91

- Establishes the experimental CoTiMA 2.0 development line under the separate
  R package name `CoTiMA2`, allowing the original `CoTiMA` package to remain
  installed independently.
- Adds the optional Julia ML and Bayesian backends, study-level random-effects
  workflows, backend argument infrastructure, and the associated validation
  and documentation developed before this preview snapshot.
- Principal modeling workflows print an explicit experimental-version note at
  entry so saved scripts and console logs identify which implementation ran.
# CoTiMA2 0.14.49

- Match CPU control names exactly so the native optimcontrol$coreset logical flag is not mistaken for an optimcontrol$cores count. This fixes a pre-fit failure discovered in the isolated installation test.

# CoTiMA2 0.14.48

- Resource resolution honors available CPU restrictions and the requested core budget, including bundled Julia worker/BLAS products. Invalid or excessive explicit allocations fail before starting Julia.
- Owned subprocesses inherit single-thread BLAS/OpenMP limits, with the caller's environment restored on exit. This does not reconfigure an R BLAS library already loaded in the caller.
- Bundled Julia setup and fitting use a content-keyed writable user project instead of the installed package tree. Dry runs do not copy the project; dependency setup requires explicit consent.

# CoTiMA2 0.14.47

- Native ctsemjulia supports explicit quadrature refinement for optimized random-effects fits.
- Fit diagnostics distinguish checked and Laplace log likelihoods and expose source-reported optimizer resolution metadata.
- Quadrature retains integrated random-effects diagnostic safeguards; sampling and models without random effects reject this optimization-only request early.

# CoTiMA2 0.14.46

* Automatic Stan study-RE initialization follows the fitting seed (including a
  fit_args$seed override), separates chain streams and restores caller RNG state.
* ctmaOptimizeInit validates required inputs before retry execution and uses
  owned Unix fork workers without replacing the caller's foreach backend.
* ctmaGenData composes cluster cleanup with option restoration on exit.
* Existing output files now cause a clear noninteractive error unless
  silentOverwrite=TRUE; interactive rename choices recheck existing targets.

# CoTiMA2 0.14.45

* Reports cached Laplace approximation-accuracy status separately from optimizer
  convergence in ctmaFitDiagnostics(), native summary footers and table notes.
* Preserves unresolved or missing accuracy verdicts: an operational status of
  "checked" is not interpreted as an accuracy pass. No check or fit is rerun.
* Reports stored integration gap, maximum standardized shift and correction
  application when available, without altering parameter estimates or intervals.

# CoTiMA2 0.14.44

* Corrects mixed per-manifest mean specifications such as `c("mmV1", 0)`;
  explicit vectors no longer fail a scalar `if` condition or lose fixed entries.
* Adds regression coverage for vectors, numeric fixed values, scalar zero and auto.
* Documents the distinction between a binary measurement offset and a dynamic
  CINT, including why an initial mean fixed at zero does not encode a nonzero
  binary baseline prevalence. This is model guidance, not automatic refitting.

# CoTiMA2 0.14.43

* Reports stored bundled NUTS Rhat, bulk ESS and divergences in ctmaFitDiagnostics without refitting.

* Rejects unsupported bundled Julia MAP requests instead of silently fitting ML.
  Use `ctsemjulia` or `stan` with `optimize=TRUE, priors=TRUE` for MAP.
* Bayesian bundled Julia uncertainty uses retained posterior draws without
  requiring a likelihood Hessian at the initialization point.
* Filters removed inert Stan optimizer defaults only when the installed ctsem
  rejects them; explicit unsupported non-default requests produce an error.
* Routes pooled Stan fitting through the compatibility wrapper.
* Supports ctsem 4's renamed matrix registry in transformed study summaries.

# CoTiMA2 0.14.42

* Implements ctsem 4 z covariance conversion in the bundled Julia engine; previous off-diagonal code-2 fits need refitting. Unknown future codes fail before engine startup.
* Accepts native sampleControl$iter without changing its semantics.
* Separates posterior convergence from placement status, handles native pooled storage, and reports stored transformed diagnostics and SMC's non-applicable Rhat correctly.
* Corrects table convergence notes and reuses retained native matrix summaries.
* Clarifies the explicit Hessian default and native runtime selection.

# CoTiMA2 0.14.41

* `ctmaTables()` now accepts `fontSize = 10` (points) for titles, headers,
  cells and notes in Word, XML, TeX and PDF exports.

## Regular Stan table compatibility (2026-10-29)

* Reads joint population DRIFT arrays from regular optimized and sampled Stan fits.
* Reconstructs missing optimized-fit caches from retained raw draws through the
  fitted Stan program, with Kalman filtering disabled and no model refitting.
* Correctly labels native ML, MAP and Bayesian fits from their direct args fields.
* Retains native-summary precision for four-decimal tables, avoids partial cache
  name matching, and preserves a wrapper's CT representation during DT refresh.
* Validated against regular ctsem 3.11.1 and an existing 2000-draw CoTiMA benchmark.

# CoTiMA2 0.14.40

## Table presentation options (2026-10-29)

* layout selects portrait (long, default) or landscape (wide) pages consistently
  across Word, XML, TeX and PDF exports. Oversized tables continue in column panels.
* sortBy groups ctmaInit estimates by study (default) or by parameter.
* rowLayout keeps one parameter per row (default), combines DRIFT entries, or
  combines all selected parameters with grouped parameter/statistic headers.
* Numeric long-format values and safe staged output publication are preserved.

# CoTiMA2 0.14.39

## Saved-fit table summaries (2026-10-29)

* ctmaTables defaults to four display decimals.
* Missing statistics and DT uncertainty can be regenerated from saved native fits
  with summary(timeinterval=lag), with one consent for all primary studies.
* recomputeSummary="yes" permits batch use; no models are refitted and raw point
  estimates are never treated as uncertainty draws.

# CoTiMA2 0.14.38

## Table selectors and primary-study summaries (2026-10-28)

* Accepts bare, case-insensitive matrix families such as parameters=c(drift, diffusion).
  Quoted selectors and character-vector variables remain supported.
* Presents every primary study from a ctmaInit aggregate summary with original study
  labels, retained uncertainty and explicit aggregate fit-statistic notes; no refitting.
* Preserves unavailable statistics as unavailable and aligns study/parameter text
  columns in Word and TeX exports.

# CoTiMA2 0.14.37

## APA tables (2026-10-28)

* Adds ctmaTables() with checked summary agreement, named/matrix parameter selection,
  source-aware statistics, interactive selection and APA-style Word/XML/TeX/PDF exports.
* Adds joint-draw DT effects at selected fitted-time lags and coordinate-aligned model comparisons.
* Exports are staged; existing outputs require explicit overwrite. Unsupported summaries
  and unavailable statistics fail explicitly rather than fabricating transformed values.
* Documents optional Word/PDF dependencies and the limits of legacy summary provenance.

# CoTiMA2 0.14.36

## Power analysis refactoring (2026-10-28)

* Separates validation, invariant fitting/loading, matrix extraction, implied moments,
  regression effects, power probabilities, integer sample-size search and result assembly.
* Verifies unrestricted Gaussian regression eligibility for direct covariance calculations.
  Supports explicit restricted Gaussian regression syntax through a lavaan fallback, with
  console and stored summary notes identifying the calculation route.
* Corrects negative-effect p-values, two-wave and higher-dimensional calculations, lag
  bounds, reduced hypotheses, root boundaries and tied optimal-lag selection.
* Fast default power includes both rejection tails. useMBESS=TRUE retains the legacy
  probability convention. Missing post-hoc powers stay NA instead of becoming zero.
* Restores original time units from invariant-fit scaling metadata. Reduced-fit caches
  now validate covariance/model metadata and are reused across requested power levels.

# CoTiMA2 0.14.35

# CoTiMA2 0.14.35

## Plotting corrections (2026-10-28)

* Correct forest pooled confidence intervals and funnel confidence limits.
* Correct time-range indexing, axis positions, power-only plots and fractional-lag selection.
* Handle multiple fits, legacy example objects and per-fit moderator/lag mappings.
* Export uniquely named PNG files in the requested directory, including headless sessions.

# CoTiMA2 0.14.34

- Separates optimizer, identification, transform-saturation and posterior
  diagnostics in Julia fit summaries. Adds ctmaFitDiagnostics() for stored
  fits without refitting or starting Julia. Unknown diagnostics remain unknown.
- New native fits cache population matrices for a labelled heuristic flag
  when binary linear-predictor SD exceeds 10; no parameter is fixed or changed.
  Optimizer convergence is explicitly not a certificate of identification,
  reliable standard errors or likelihood accuracy.

# CoTiMA2 0.14.33

- Updates the ctsemjulia adapter for upstream revision 57a9758d: supports
  automatic sampling plus explicit nuts, saem, map and smc kernels, particles
  and coreset controls. NULL defaults delegate tuning and process allocation
  to ctsem, avoiding implicit NUTS controls that would invalidate SMC.
- Exposes backendArgs$intoverpop independently of the sampler in ctmaInit()
  and ctmaFit(). Rejects contradictory targets and SAEM placement without
  random effects early. Reports the native resolved route; joint sampling
  now has ctsemjulia_mode='joint', independent of its sampler.

# CoTiMA2 0.14.32

- Restricts `ctmaBiG()` SE validation to the DRIFT parameters used in its
  analysis. Zero SEs for fixed DIFFUSION/T0VAR cells no longer stop the fit.
  Invalid drift SEs are reported with study, matrix and parameter name;
  excluded studies are ignored. Empty estimation-problem lists no longer
  trigger a warning about failed primary-study fits.

# CoTiMA2 0.14.31

- Makes generated `ctModelText` easier to edit: the default model name is
  `m`, matrices use `matrix(..., nrow = ..., ncol = ...)`, and numeric values
  have no integer `L` suffix. The parameter table uses `data.frame()` and
  preserves post-construction constraints.

# CoTiMA2 0.14.30

- Fixes a post-fit `ctmaInit()` crash when a DIFFUSION or T0VAR interval
  diagnostic occurs without a preceding DRIFT diagnostic. Problems are now
  recorded independently with study and matrix-family labels; diagnostics
  cannot index an empty list or append a later study's problem to an earlier
  study. Missing parameter labels receive matrix-index fallbacks.

# CoTiMA2 0.14.29

- Adds Bayesian sampling to `backend = "ctsemjulia"` for `ctmaFit()` and
  `ctmaInit()` with compatible ctsem 4.x development versions. Native sampler
  settings are supplied through `backendArgs$sampleControl`; both `"nuts"`
  and `"saem"` are supported together with their common and sampler-specific
  controls. Random-effect NUTS fits retain the Laplace-marginal target, while
  SAEM uses `placement = "saem"` by default and samples the joint posterior.

# CoTiMA2 0.14.28

- Supports both generations of the experimental ctsem Julia/Laplace API:
  earlier versions exporting a separate `ctLaplaceCorrect()` function and
  ctsem 4.0.0 or newer versions integrating correction and refinement into
  `ctLaplaceCheck()`. The `ctsemjulia` availability check now reports the
  detected interface in `laplace_correction` instead of incorrectly rejecting
  the integrated API because `ctLaplaceCorrect()` is no longer exported.

- Suppresses ctsem's Stan-specific binary-approximation comparison while
  generating setup data for `backend = "julia"`. The Julia likelihood remains
  active, and all genuine setup warnings continue to be shown.

# CoTiMA2 0.14.27

- Preserves the complete fitted DRIFT and DIFFUSION matrices in `ctmaInit()`
  summaries when users fix selected matrix elements numerically. Fixed elements
  are no longer removed before assigning the full matrix-element names, and
  DIFFUSION results are no longer filtered using the free-parameter positions
  of DRIFT.

# CoTiMA2 0.14.26

- Fixes custom diffusion specifications in `ctmaInit()`. Free labels and fixed
  numerical values are now transferred correctly instead of referring to the
  nonexistent `diffParamsParams` object. Custom drift specifications now also
  preserve fixed nonzero values, and both specifications receive explicit
  dimension checks.
- Suppresses ctsem's internal “Maximum likelihood estimation requested” message
  during setup-only generation. The CoTiMA2 Julia backend now reports ML or
  Bayesian NUTS explicitly according to the estimator actually requested.
- Makes Bayesian NUTS robust to invalid intermediate covariance proposals in
  the CoTiMA2 Julia backend. Non-positive-definite, singular, and related
  numerical trial points are now rejected normally instead of terminating the
  complete chain with a `PosDefException` or nested `TaskFailedException`.
- Clarifies that the OTL printed by `summary()` is calculated from the mean
  estimated drift matrix. `ctmaOTL(..., CI = TRUE)` now repeats the numerical
  search across transformed drift draws and reports median OTLs and uncertainty
  intervals for ML/MAP or Bayesian fits. Lists and three-dimensional arrays of
  drift matrices are also supported.
- Preserves the requested binary manifest types when `ctmaInit()` rebuilds a
  model for process-based `randomIntercepts = "CINT"` or `"MANIFEST"`.
  Previously, the replacement model reverted to ctsem's all-continuous
  default even when `binaries` had been supplied.
- Corrects missing-row detection in `ctmaShapeRawData()`. Observed values or
  timestamps that sum to zero are no longer mistaken for entirely missing
  rows, including person-standardized data. The `withinTimeA` T0 check now
  tests actual completeness rather than numeric sums.
- Uses exact time-point suffixes in `ctmaShapeRawData()`, so matching `T1` no
  longer unintentionally includes `T10`, `T11`, and later waves. Long-to-wide
  wave counting now also uses the distinct numeric time suffixes.
- Restores the Stan path with the current ctsem development version. The
  removed historical `vb = FALSE` control is now discarded before calling
  `ctsem::ctFit()`, while a genuine `vb = TRUE` request produces an explicit
  CoTiMA2 error recommending ML/MAP optimization or Bayesian sampling.

# CoTiMA2 0.14.23

- `ctmaInit(..., fit = FALSE)` and `ctmaFit(..., fit = FALSE)` now return an
  executable `ctModelText` representation of the generated ctsem model. The
  returned summary explains that `eval(parse(text = result$ctModelText))` can
  be used to reconstruct the model, including CoTiMA2's final parameter table
  and post-construction constraints.

# CoTiMA2 0.14.22

- Adds `backend = "ctsemjulia"` support to `ctmaFitConfig()`. The function
  validates the matching unfitted model and native ctsem Julia/Laplace
  controls, retains them in `$recommended`, and reports setup time. It does
  not run CoTiMA2-specific subject-thread or ForwardDiff-chunk benchmarks,
  which are unavailable through the native ctsem interface.

# CoTiMA2 0.14.21

- Prefixes warnings generated while fitting or summarizing primary-study
  models in `ctmaInit()` with the study's position and, when available, its
  study number and source. Deferred warnings therefore remain attributable to
  the correct primary study.

# CoTiMA2 0.14.20

- Revises the Julia usage guide around the current high-level workflow:
  CoTiMA2's `backend = "julia"` can now fit both primary-study models in
  `ctmaInit()` and the pooled model in `ctmaFit()`.
- Adds a comparison of the `"stan"`, `"julia"`, and `"ctsemjulia"`
  backends, documents `ctmaInit()` thread allocation and uncertainty behavior,
  and adds workflow-specific `ctmaBackendDefaults()` examples.
- Retains `ctmaJuliaFit()` as the documented low-level validation and
  diagnostic interface, while removing obsolete `julia_file` placeholders
  from ordinary installed-package examples.
- Updates the workflow diagram and end-to-end template to use direct backend
  selection and `ctmaFitConfig()`.

# CoTiMA2 0.14.19

- Clarifies in every help page exposing backend controls that
  `ctmaBackendDefaults()` without arguments returns the Stan list rather than
  defaults for every backend.
- Makes the effective `ctsemjulia` ML default visible as
  `optimcontrol$uncertainty = "hessian"`, matching ctsem and providing standard
  errors and intervals for ordinary fits. Development diagnostics can still
  skip post-fit uncertainty explicitly with `estonly = TRUE`.

# CoTiMA2 0.14.18

- Normalizes optimizer diagnostics returned by the current ctsem 3.12.0
  `juliaFit` API under `$ctsemjulia_diagnostics`, while retaining the native
  `$optim` and `$estimate` components unchanged. The normalized view records
  convergence, gradient norm, iterations, and the number of converged inner
  Laplace modes.
- Marks native `subject_loglik` output as unsuitable for personwise LOO or
  WAIC when study-level random effects are integrated, or when the backend
  returns a constant placeholder vector. The original values remain available
  for reproducibility.
- Documents a reproducible native-Laplace reference-fit and inner-tolerance
  sensitivity workflow.

# CoTiMA2 0.14.17

- `ctmaFit(backend = "ctsemjulia")` now accepts pooled models containing
  subject-level random effects without requiring an additional study-level
  random effect. Thus, for example, `indVarying = "MANIFEST"` can use native
  Laplace integration while ordinary study-indicator effects remain fixed.
  Such subject-only models no longer construct an unused outer study-grouping
  level or print the corresponding study-membership message.

# CoTiMA2 0.14.16

- `ctmaInit(backend = "ctsemjulia")` now supports native ctsem Julia
  maximum-likelihood fits of individual primary studies. Models without
  person-level random effects use direct ML; ctsem's `intoverpop = "auto"`
  selects Laplace integration when the primary-study model contains such
  effects. The initial implementation requires `doPar = 1` to avoid nested
  R/Julia parallelism.
  Native `popsd` and raw-correlation summaries are converted into CoTiMA2's
  random-effect SD, covariance, and correlation output. In `ctmaInit()`,
  `indVarying` requests person-level variation and activates Laplace
  integration; `randomIntercepts` instead adds explicit latent intercept
  processes.

- Every CoTiMA function exposing a `backend` argument now detects an explicit
  `backend = "ctsemjulia"` request. If the compatible native ctsem Julia API is
  absent, the error provides an at-your-own-risk recipe that installs Charles
  Driver's `juliaFit` branch and `JuliaConnectoR` into an isolated R library,
  without replacing the user's production ctsem installation.

- `ctmaFit(backend = "ctsemjulia")` now uses native ctsem Julia ML directly
  for models without random effects and retains the Laplace path when subject-
  or study-level random effects are requested. The fitted object records the
  selected route in `$ctsemjulia_mode`.

# CoTiMA2 0.14.14

- Renamed package documentation sources from `CoTiMA_...` to `CoTiMA2_...`
  and synchronized the User Guide filename and title page with package version
  0.14.14. The tarball build script now stops when the User Guide name or
  embedded version does not match `DESCRIPTION`.
- Added `ctmaStudyCodingBenchmark()` for a controlled, paired comparison of
  dummy and weighted study coding with identical Stan settings, seeds, model
  arguments, and data. It reports runtime per post-warmup iteration,
  divergences, tree-depth saturation, leapfrog effort, acceptance, R-hat, and
  effective sample size while clearly treating short runs as computational
  diagnostics rather than substantive posterior analyses.
- Documented that simulations with identical true effects across studies are
  useful for isolating coding-related computational geometry but do not test
  behavior under genuine between-study heterogeneity.

# CoTiMA2 0.14.13

- Fixed Stan Bayesian fits started through `ctmaFit()`, `ctmaAllInvFit()`, or
  `ctmaInit()` so that an unspecified warmup is set to half of `iter` instead
  of being passed to ctsem as zero warmup. An explicit `backendArgs$warmup`
  override is now supported and validated.
- Added a short study-coding diagnostic under `tools/` to compare dummy and
  weighted design geometry and, optionally, bounded Julia optimization pilots.

# CoTiMA2 0.14.12

- Hierarchical summaries now distinguish the transformed raw-scale population
  centre from the equal-study average of transformed study parameters. The
  latter is calculated within every posterior draw and is normally the
  meta-analytic natural-scale estimand.
- Added equal-study posterior summaries for jointly transformed T0VAR and T0
  covariance elements. Calling `summary()` prints a concise interpretation of
  the different population, study-specific, and heterogeneity estimands.

# CoTiMA2 0.14.11

- Added backend-independent, parameter-selective primary-study contrasts via
  `studyCoding` and `studyVarying`. The defaults use dummy coding and allow
  `CINT`, `DIFFUSION`, and `T0VAR` to differ between studies while keeping
  DRIFT invariant unless explicitly requested.
- Deprecated `WEC=TRUE`; it now maps to weighted study coding for `CINT`,
  `DIFFUSION`, and `T0VAR`. Weighted DRIFT heterogeneity analyses must include
  `"DRIFT"` explicitly in `studyVarying`.
- Updated `ctmaRedHet()` validation and the user and Julia-diagnostics guides
  for the new study-coding interface.

# CoTiMA2 0.14.10

- Added `ctmaTransformJuliaFit()` to calculate constrained ctsem and
  study-specific point transformations from a completed Julia fit without
  optimization, a Hessian, covariance estimation, or uncertainty draws.
- Added the standalone `CoTiMA_Julia_Fit-Diagnostics.Rnw` guide, including a
  decision tree for parallel-backend, optimizer, study-design, local-parameter,
  transformed-point, and Hessian diagnostics.
- `ctAddJuliaSamples()` and `ctmaTransformJuliaFit()` now also accept diagnostic
  preparation objects that store the matching ctsem setup under `$fit`.

# CoTiMA2 0.14.9

- Added a guarded Julia ML subset warm start. With
  `backendArgs$warm_start = "auto"`, CoTiMA2 samples complete persons within
  studies, enlarges the requested fraction for base-parameter count,
  repeated-measurement, study-coverage, and binary-category requirements, and
  optimizes base parameters while TI effects remain zero.
- A subset candidate is accepted only when its full-data objective is finite
  and no worse than the ordinary start. Explicit `inits` disable the pilot.
  Detailed selection, optimization, validation, and timing diagnostics are
  retained in `fit$warm_start` and `fit$warm_start_timing`.

# CoTiMA2 0.14.8

- `ctmaFit(backend="julia", indVarying="CINT")` and its `"MANIFEST"`
  counterpart now use a Julia-compatible augmented phantom-process model
  instead of ctsem's unsupported state-dependent `nindvarying` branch.
- The restricted model freely estimates one pooled person-level
  random-intercept covariance matrix while fixing all TI effects on phantom
  variances and T0--phantom covariances. Phantom means and their TI effects
  remain available. The returned argument list records
  `randomInterceptStructure = "pooled"`, providing an explicit extension point
  for later study-random-effects or Laplace estimation.

# CoTiMA2 0.14.7

- Removed captured scalar and array aliases from threaded likelihood and
  gradient reductions. Each worker now updates only its explicitly indexed
  partial accumulator. Subject-level diagnostics established that the
  numerical subject kernel itself was exactly reproducible and localized the
  race to this reduction layer.

# CoTiMA2 0.14.6

- Subject-parallel likelihood and gradient loops now use static thread
  assignment. A new subject-level consistency diagnostic localizes any
  remaining serial-versus-parallel discrepancy.
- ctmaFitConfig() no longer ranks thread counts when both concurrent
  components have fallen back to their deterministic serial implementations.
  Candidate timings are repeated and ranked by their medians.
- Short carefulFit pilots now consider raw-gradient reduction in addition to
  objective improvement per second, making their recommendation more relevant
  to eventual convergence.

# CoTiMA2 0.14.5

- Added an independent repeatability and serial-agreement gate for concurrent
  numeric likelihood evaluation. Likelihood and gradient parallelism are now
  enabled separately only when their own complete-model checks pass.
- Replaced spawned likelihood reductions with bounded, indexed
  `Threads.@threads` partial sums. If either parallel component is unstable,
  the optimizer automatically uses its deterministic serial counterpart, so
  the objective and gradient always describe the same function.

# CoTiMA2 0.14.4

- Reintroduced bounded parallel subject gradients using indexed
  `Threads.@threads` reductions instead of spawned task closures. Before ML or
  Bayesian estimation, Julia now compares the complete serial and parallel
  gradients at the common starting vector. Parallel AD is enabled only when
  the maximum relative coordinate difference is at most `1e-10`; otherwise it
  automatically retains the exact serial gradient while keeping numeric
  likelihood evaluations parallel.

# CoTiMA2 0.14.3

- Julia now uses subject-task parallelism only for ordinary numeric likelihood
  evaluations. ForwardDiff likelihoods, gradients, and Hessians use the
  serial-safe path because concurrent dual-number evaluation was shown to
  disagree with the exact serial derivative on TI-predictor models.
- Setup-only `ctmaJuliaFit(estimation="none")` calls no longer calculate
  Hessian uncertainty unless `uncertainty=TRUE` is explicitly requested.

# CoTiMA2 0.14.2

- Fixed concurrent subject reductions so every spawned Julia task captures
  its own immutable subject range and owns its likelihood, gradient, or
  Hessian accumulator. This restores agreement between serial and concurrent
  differentiation for TI-predictor models.

# CoTiMA2 0.14.1

- Julia ML optimization now retains the best finite objective evaluated in
  every optimization stage. A stalled `ObjectiveIncreased` or `NoXChange`
  endpoint can no longer replace a better accepted point or be propagated to
  the next stage.
- Joint and staged Julia optimization automatically retry stalled stages with
  initial steps reduced by factors of ten, while reporting the total optimizer
  work across attempts.

# CoTiMA2 0.14.0

- Added `ctmaFitConfig()`, a time-budgeted configuration pilot accepting the
  model-building arguments of `ctmaFit()`. Julia pilots rank combinations of
  subject concurrency and ForwardDiff chunk size, then compare short joint and
  staged (`carefulFit`) optimizer pilots. Stan controls are validated and
  retained with setup timing reported.
- Julia thread-pool capacity now defaults to `julia_threads = "auto"`, resolved
  as the CPUs available to the R process minus one. The new runtime-adjustable
  `subject_threads` control limits concurrent subject-processing tasks without
  requiring an R restart.
- Replaced thread-ID-indexed static subject reductions with independent
  task-local reductions for likelihoods, gradients, study-RE gradients, and
  Hessians.

# CoTiMA2 0.13.8

- Fixed the bundled Julia environment by resolving `ForwardDiff` and `Optim`
  as direct dependencies and added an actionable setup error if required Julia
  packages are unavailable.

# CoTiMA2 0.13.7

- Added `Julia_Install.Rnw`, a beginner-oriented installation guide with
  separate copy-and-paste instructions for Windows, macOS, and Ubuntu/Linux,
  including R upgrades, JuliaCall rebuilding, verification, and troubleshooting.
- Julia backend requests now print the R command that opens the Julia
  installation and troubleshooting guide.
- Simplified the internal ctsem setup notice, suppressed duplicate version
  notices from nested CoTiMA calls, and silenced Julia's project-activation
  output.
- Declared `ForwardDiff` and `Optim` as direct dependencies of the bundled
  Julia project so that `ctmaJuliaSetup()` installs everything loaded by
  `CtsemJulia.jl`.

# CoTiMA2 0.13.6

- Added `CoTiMA_RI_Random_EFfects.Rnw` as the fourth maintained vignette,
  documenting random-intercept CoTiMA with study-level random effects.

# CoTiMA2 0.13.5

- Prevented extreme binary-logit predictions from rounding to exact zero or
  one and producing a singular Bernoulli innovation variance.
- Julia's staged optimizer now treats positive-definiteness, singularity, and
  threaded task failures in gradient callbacks as rejectable line-search trial
  points instead of aborting the complete fit.
- Renamed the Julia and random-effects guide sources to
  `CoTiMA_Julia_Usage.Rnw` and `CoTiMA_Random_Effects.Rnw`.

# CoTiMA2 0.13.4

- Consolidated the combined hierarchical and moment-based random-effects guide
  into the canonical package vignette directory.
- Added the general CoTiMA 1.0.4 guide and its figure assets to the vignette
  sources, yielding three maintained Rnw guides: general use, Julia, and
  random effects.
- Added the small random-effects recovery simulation under
  `tools/random-effects-validation/` and adapted it to load CoTiMA2 directly.
- The local build helper now compiles every Rnw source and installs its PDF
  under `inst/doc` before building the source tarball.

# CoTiMA2 0.13.3

- Consolidated the Julia guide into one canonical package vignette, removed
  duplicate/generated vignette build files, and added a reproducible local
  build-and-install verification script.
- Updated the guide's integration-status section to describe the Julia backend
  as an existing package feature rather than future work.

# CoTiMA2 0.13.2

- Expanded the Julia usage vignette with binary-variable syntax, CINT versus
  MANIFESTMEANS parameterizations, their identification rationale, validation
  rules and exemptions, and details of the Julia binary likelihood.

# CoTiMA2 0.13.1

- Added Julia estimation for mixed continuous and binary manifest-variable
  models. The Julia likelihood now includes binary-logit probabilities,
  Bernoulli log-likelihood contributions, Bernoulli observation variance in
  the extended Kalman update, and ctsem-compatible measurement Jacobians.

# CoTiMA2 0.13.0

- Added model-specification checks for binary manifest variables. Every
  binary variable must have either a freely estimated connected CINT or a
  freely estimated MANIFESTMEANS parameter; specifications with neither now
  stop before fitting. CINT and manifest-mean vectors are also checked against
  their latent and manifest dimensions.

# CoTiMA2 0.12.9

- Julia maximum-likelihood fits now estimate Hessian-based uncertainty and
  transformed standard errors and confidence intervals by default, including
  direct `ctmaJuliaFit()` calls. Stan continues to estimate uncertainty by
  default through `optimcontrol$estonly = FALSE` and positive
  `optimcontrol$finishsamples`.

# CoTiMA2 0.12.8

- Restored the Julia setup and executable-discovery source in source-package
  builds so automatic Julia discovery works on macOS, Linux, and Windows.

# CoTiMA2 0.12.7

- Increased the default Julia ML optimization ceiling from 100 to 5,000
  iterations for direct `ctmaJuliaFit()` calls and higher-level workflows.

# CoTiMA2 0.12.6

- Julia fits now print the effective Julia and BLAS thread counts.
- `ctmaFit(backend = "julia")` now automatically translates `coresToUse`
  into a Julia resource configuration when users have not explicitly supplied
  Julia worker/thread controls. ML uses the resolved cores for subject
  parallelism (or divides them across multistarts), Bayesian estimation divides
  them across concurrent chains, and BLAS remains single-threaded to avoid
  nested oversubscription.
- Audited the other Julia fitting entry points. `ctmaInit()`,
  `ctmaAllInvFit()`, `ctmaEqual()`, and `ctmaPower()` now identify themselves
  correctly in their automatic-allocation notes; `ctmaOptimizeFit()` now also
  derives its Julia allocation from `coresToUse`; and `ctmaReFit()` reports its
  effective main-process Julia and BLAS thread counts.

# CoTiMA2 0.12.5

- Suppressed the misleading "No model is fitted" banner when `ctmaFit()`
  internally prepares a `fit = FALSE` ctsem model for immediate Julia
  estimation. The banner remains visible when users explicitly request
  `fit = FALSE`.

# CoTiMA2 0.12.4

- `ctmaGenData(ctmaExtract = FALSE)` now prints a follow-up
  `ctmaExtract()` command containing the actual `activeDirectory`. The new
  optional `resultName` argument inserts the user's result-object name; when
  it is omitted, the note clearly identifies the placeholder that must be
  replaced.

# CoTiMA2 0.12.3

- Improved conflict handling in `ctmaLoadExamples()`. Its default error now
  explains how to remove or rename conflicting objects or deliberately use
  `overwrite = TRUE`. Deliberately overwritten values are additionally saved
  in `ctmaSecuredObjects`, including distinct backups across repeated loads.

# CoTiMA2 0.12.2

- Fixed false modification reports in `ctmaUnloadExamples()` for complex fit
  objects containing environments, external references, or lazily evaluated
  components. Loaded values are now retained by reference and compared with
  `identical()`, relying on R's copy-on-modify behavior. Added an integration
  test that loads every packaged example, changes one object, and verifies
  that only this object remains.

# CoTiMA2 0.12.1

- Replaced all internal dependence on the exported `CoTiMAStanctArgs` object
  with a private factory that returns a fresh Stan-default list for every
  call. `ctmaBackendDefaults("stan")` is now the canonical public accessor.
- Retained `CoTiMAStanctArgs` temporarily as a deprecated compatibility
  snapshot and retained the legacy function arguments with deprecation
  notices. Removed its redundant user-guide example-data copy.

# CoTiMA2 0.12.0

- Migrated `ctmaRedHet(dt=)` to a backend-neutral raw-draw map. Discrete-time
  residual effects are now calculated draw by draw as the difference between
  matrix exponentials of the complete study DRIFT and its moderator-predicted
  DRIFT, before estimating residual heterogeneity.
- Packaged user-guide objects are no longer attached automatically. Use
  `ctmaLoadExamples()` to load selected examples explicitly and
  `ctmaUnloadExamples()` to remove only examples that remain exactly
  unchanged. `ctmaPrep()` now constrains all name-based lookups to its caller.

# CoTiMA2 0.11.1

- Migrated the continuous-time `ctmaRedHet()` path to the corrected shared
  two-stage meta-analysis calculations used by `ctmaBiG()`.
- Heterogeneity reduction is now based on WEC-reconstructed residual study
  effects around moderator-predicted study means. The aligned result table
  reports unconditional and moderated residual variance and proportional
  reduction, while retaining Q, I-squared, and descriptive dispersion as
  secondary diagnostics.
- Added backend-neutral extraction, explicit handling of zero denominators and
  negative reductions, S3 print/summary methods, and validation tests.

# CoTiMA2 0.11.0

- Added ctmaReRedHet() to compare residual study-level random-effect
  variances before and after including moderators. It reports
  parameter-specific pseudo-R-squared reductions, independent cross-posterior
  Monte Carlo intervals, threshold probabilities, and an overall reduction in
  the sum of marginal variances.
- Added strict comparability checks for studies, random-effect
  specifications, transformations, covariance structures, and priors.
- Documented the moderator heterogeneity-reduction workflow and its
  interpretation limits in the Julia/CoTiMA methodology vignette.

# CoTiMA2 0.10.2

- Corrected `ctmaPub()` author matching across common `Surname, Initials` and
  `Initials; Surname` formats and stopped treating labels such as `Study1` as
  authors.
- Corrected recency aggregation for functions other than `sum`, and corrected
  exclusion of individual publication years.
- Added input validation and returned author-matching diagnostics.

# CoTiMA2 0.10.1

- Added backend-independent primary-study extraction to `ctmaBiG()`.
  Transformed results from Stan and Julia `ctmaInit()` fits now enter the same
  validated meta-analysis implementation, including mixed-backend objects.
- `ctmaBiG()` now records the detected backend for every included study and
  gives an actionable error when a Julia fit lacks transformed draws.

# CoTiMA2 0.10.0

- Corrected `ctmaBiG()` common- and random-effects calculations: two-sided
  p-values, non-negative DerSimonian--Laird heterogeneity, parameter-specific
  study counts, corrected H-squared/I-squared intervals, and prediction
  intervals that include uncertainty in the pooled mean.
- Corrected T0 covariance standard-error extraction and discrete-time z-curve
  input selection in `ctmaBiG()`.

# CoTiMA2 0.9.99

- Added `backend` and `backendArgs` to `ctmaEqual()`, with Stan retained as
  the default and Julia ML/Bayesian fitting routed through the shared backend
  infrastructure.
- `ctmaEqual()` now accepts both conventional `CoTiMAFit` inputs and the
  compact `ctmaJuliaFit` objects returned by Julia-based `ctmaFit()` calls.
- Equality-constrained study-parameter summaries now use unique display row
  names when several matrix cells share one parameter.
- Fixed `ctmaEqual(NULL)` so that it reports the intended input error instead
  of dereferencing the missing object first.

# CoTiMA2 0.9.98

- Added `backend` and `backendArgs` to `ctmaPower()`. Its internal invariant
  model now uses either Stan (default) or Julia consistently, including
  resource allocation, finish-sample mapping, and stored backend metadata.
- Fixed one-variable long-data filtering in `ctmaPower()`.

# CoTiMA2 0.9.97

- Added a central backend-aware core resolver. Stan/R worker counts are
  conservatively capped to avoid exhausting R connections on many-core hosts;
  Julia keeps its thread-based allocation.
- Added the public `backend` and `backendArgs` interface and Julia ML/Bayesian
  route to `ctmaAllInvFit()`; Stan remains the default backend.

# CoTiMA2 0.9.96

- `ctmaInit(finishsamples=...)` now maps to Julia's `transformed_draws`
  unless `backendArgs$transformed_draws` is supplied explicitly.

# CoTiMA2 0.9.95

- Resolves negative `coresToUse` values before allocating Julia resources;
  for example, `coresToUse = -1` uses every detected core except one. ML,
  multistart ML, and Bayesian chains receive an automatic allocation unless
  the user supplies an explicit Julia thread control in `backendArgs`.
- Labels the elapsed time reported on exit from each principal workflow as its
  total wall-clock execution time, distinguishing it from nested fit,
  transformation, or per-study timings.

# CoTiMA2 0.9.94

- Maps `indVarying = "MANIFEST"` and `indVarying = "CINT"` to CoTiMA's
  Julia-compatible latent pseudo-process random-intercept formulation within
  `ctmaInit()` only. When not overridden in `backendArgs`, `coresToUse` now
  supplies `julia_threads` for this workflow. Julia ML single-study fits use
  5,000 optimizer iterations; automatically translated pseudo-process fits use
  a 0.05 raw-gradient tolerance unless the user supplies another value.
- Fixes pseudo-process construction for one or any other number of latent
  variables and retains a ctsem transformation object so Julia fits can feed
  CoTiMA's random-intercept covariance summaries.

# CoTiMA2 0.9.93

- Adds the experimental Julia ML and Bayesian backend route to `ctmaInit()`,
  retaining ctsem-transformed single-study summaries for downstream CoTiMA2
  workflows.

# CoTiMA2 0.9.92

- Reports wall-clock execution time when each principal workflow exits,
  including exits caused by an error.

# CoTiMA2 0.9.91

- Establishes the experimental CoTiMA 2.0 development line under the separate
  R package name `CoTiMA2`, allowing the original `CoTiMA` package to remain
  installed independently.
- Adds the optional Julia ML and Bayesian backends, study-level random-effects
  workflows, backend argument infrastructure, and the associated validation
  and documentation developed before this preview snapshot.
- Principal modeling workflows print an explicit experimental-version note at
  entry so saved scripts and console logs identify which implementation ran.

### Primary-study identification reporting (unreleased)
- Preserve explicit native ctsem no-width flags as NA in parameter-matrix and combined primary-study uncertainty tables, including stored-fit summary refresh without refitting. Keep point estimates unchanged.
- Add study-labelled observed two-wave random-intercept design warnings and combined identification, boundary and unstable-interval notes. Wave count is not a universal identification test.
- Interval-problem labels now use original study identifiers rather than list positions.

### Observed study-design partitions (unreleased)
- ctmaInit returns studyDesign and ctmaPrep-compatible studyLists$twoWaves / studyLists$threeOrMoreWaves (NULL for empty groups), preserving study numbers, order and metadata. No studies are excluded.
- Study-labelled two-wave warnings distinguish separately estimated random-intercept covariance from the shared covariance requested by indVarying in pooled ctmaFit models. Explicitly pooled phantom covariance is also exempt from the separate-study warning.

### Native pooled study-specific determined diffusion (unreleased)
- Support shared drift with fully study-specific stationary within-person covariance in ctmaFit(backend="ctsemjulia", stationary=TRUE, determinedDiffusions=TRUE). Saturated dummy/weighted study contrasts act on the covariance chart; derived diffusion varies by study and the free parameter count is retained.
- Reject general process moderators, partially varying covariance coordinates and study-varying drift rather than silently changing invariance constraints. Existing ML/Gaussian/random-effect safeguards remain. Other backend support for common-process determined models is unchanged.

* Added the non-exported research adapter ctmaLohmannFit for literal FE/URE/ERE/CRE
  replication from a locally supplied Lohmann et al. supplement. Separate internal
  help and inst/research documentation explain input ordering, explicit sampling
  covariances, source fingerprints and preserved mathematical/code limitations.
  No existing ctmaFit behavior changes and no posterior validation is claimed.

## Development after 0.14.59: User Guide selection compatibility

* Retain the historical empty NA-study closing row produced by ctmaPrep.
  ctmaFit now recognizes that row at its primaryStudyList selection boundary,
  only when the recorded count and study payloads confirm it is empty. Real
  missing IDs, populated closing rows and misalignment remain errors. No change
  to study counts, contrast counts or the existing legacy consumers is intended.

* Undefined transformed random-effect correlation draws no longer abort ctmaInit
  during quantile extraction. Affected quantiles remain NA with a study-labelled
  warning; finite-coordinate quantiles and model estimation are unchanged.
