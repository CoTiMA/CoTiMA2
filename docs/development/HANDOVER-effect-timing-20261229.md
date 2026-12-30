# Handover: OTL, HTE and HTD (2026-12-29)

For DeepSeek, ChatGPT, Nemotron and whoever continues the work. Written by
Claude on branch `claude/project-thread-fg93sr`, worktree
`/Users/cdormann/SynologyDrive/Synology Drive/CHRISTIAN/TEXTE/METHODEN/R/GitHub CoTiMA2/.worktrees/claude-hte-htd`,
based on `main` = `19e810d` (0.22.1).

## 1. Definitions

`f(t) = [exp(A t)]_ij` for drift matrix `A`, rows = affected, columns = causing
constructs; the initial perturbation is one unit in construct j alone.

- OTL: earliest `t >= 0` at which `|f|` has its global maximum.
- HTE: earliest `t <= OTL` with `|f(t)| >= |f(OTL)| / 2`.
- HTD: time after the OTL until `|f|` first falls to `|f(OTL)| / 2`. The absolute
  lag is `OTL + HTD` (column `end`).

## 2. New files

| File | Content |
|---|---|
| `R/ctmaEffectTiming.R` | the only numerical core `.ctmaEffectTiming(drift, from, to)`, the table over effects and draws `.ctmaTimingTable()`, print method, summary adapter `.ctmaAddEffectTiming()` |
| `R/ctmaTimingStan.R` | conditional drift matrices of Stan fits at moderator values, `.ctmaTimingStanConditional()`; draw-wise computation by the existing `.ctmaModeratorStanDrift()` |
| `R/ctmaPlotTiming.R` | marks of `ctmaPlot(plotTiming = TRUE)` |
| `tests/testthat/test-effect-timing.R` | analytical, brute-force, special-case, uncertainty, summary and plot tests |

## 3. Modified functions

- `.ctmaOptimalTimeLag()` and `.ctmaNativeOptimalTimeLag()`
  (`R/ctmaNativeOTL.R`): use the core; `timeRange` is only validated.
- `ctmaOTL()`: new `mod.values`, `mod.number`, result element `effect.timing`,
  intervals for `ctsemjulia` fits, warning at a grid boundary.
- `summary.CoTiMAFit()`, `summary.CoTiMAPooledJuliaFit()`: add `effect.timing`
  behind `max.effects`. It is computed when `summary()` is called and not stored,
  so it also appears for fits saved earlier.
- `.ctmaPlotNativeConditional()`: the evaluator has an argument `draws`.
- `ctmaPlot()`, `.ctmaPlotCtsemDrift()`, `.ctmaPlotCtsemSimpleSlopes()`: new
  argument `plotTiming`.
- `NAMESPACE`: `S3method(print, ctmaEffectTiming)`, entered by hand.

## 4. Numerical method

1. Keep only the states on a directed path from j to i. This removes the
   constant random-intercept states and identifies structural zeros.
2. Reject systems whose largest real eigenvalue is not negative.
3. Bracket on a geometric grid from `1e-4 / max|lambda|` to `40 / min|Re lambda|`,
   plus 32 points per period for complex eigenvalues.
4. Find the extrema as roots of `f'(t) = [A exp(A t)]_ij` and both half-times as
   roots of `|f| - max/2`, with `uniroot()`.

`f` is evaluated spectrally; with nearly dependent eigenvectors (repeated
eigenvalues) `OpenMx::expm()` is used. One effect takes about 0.5 ms, so 1000
draws and two effects add about 1 s to `summary()`.

`status` is `ok`, `zero`, `unstable`, `invalid` or `failed`; `note` is the text
for the user.

## 5. Decisions

- User Guide: the text below Figure 9 had the two maximum effects swapped and
  quoted older values than the figure; corrected to .1527 (V1toV2) and .3126
  (V2toV1).
- `max.effects` keeps absolute values (backward compatible); the sign is in
  `effect.timing`.
- No discrete-time version, because `ctmaFit()` estimates CT models only.
- Intervals contain usable draws only; `computable` is their proportion.

## 6. Open points

- `mod.values` needs the ctsem object of the fit. The bundled moderated fits
  contain only summaries; `CoTiMAMod1onFullFit_6` and `CoTiMAMod2on23Fit_6`
  cannot be plotted either. Stan fits without stored moderator coding (before
  0.14.69.9001) are supported for continuous moderators without clusters.
- The bundled example fits store no drift draws, so they show no intervals.
- Draws whose global maximum jumps between two local maxima are flagged
  (`competing`), but the interval is still a single one.
- `failed` is returned for oscillations with more than about 6000 visible periods.
- Bayesian native fits: `summary()` uses the engine's population matrix, as
  `opt.lag.orig.time` always did, and `ctmaOTL()` uses `modelResults$DRIFT`. With
  the point estimate `"mean"` the two can differ slightly.

## 7. Correction of `ctmaPlot()` for categorical moderators (2026-12-30)

`ctmaPlot()` drew Stan fits with a categorical moderator from uncentred dummies,
although `ctmaFit()` centres them if `scaleMod = TRUE`. All categories were
wrong (auto effects of a real fit: -0.3686 instead of -0.1870 for category 1,
-2.0401 instead of -1.2398 for category 2). `.ctmaPlotDummyCentre()` in
`R/ctmaPlot.R` now reads the centre from the fitted predictor values, which also
works for saved fits. The effects are taken from the DRIFT rows of the parameter
table instead of an offset derived from the manifest means. The curves of the
real fit equal `.ctmaTimingStanConditional()`. The same correction was made in
the package CoTiMA (branch `claude/plot-category-curves`).

## 8. Checks

- Full suite on the Mac (two processes): 123 files, 4757 assertions, 0 failures,
  1 skipped.
- Real moderated `ctsemjulia` fit (1000 draws), read only: summary, `ctmaOTL()`
  with intervals and at both categories, both plot styles.
- Two real Stan fits (`CoTiMAInitFit_6`, continuous and categorical moderator,
  200 draws): the conditional drift matrices equal the stored `pop_DRIFT` at the
  zero profile and the subject-level DRIFT of the Stan program in every study
  (deviation 0).

## 9. Examples

```r
pkgload::load_all("<worktree>")
drift <- matrix(c(-1, 0, 1, -1), 2, 2, byrow = TRUE)
ctmaOTL(driftMat = drift)$effect.timing     # OTL 1, HTE 0.23, HTD 1.68

chain <- matrix(c(-.2, 0, 0, .3, -.4, 0, 0, .3, -.3), 3, 3, byrow = TRUE)
ctmaOTL(driftMat = chain)$effect.timing     # V1 -> V3: OTL 6.93 = 10 * log(2)

summary(CoTiMA::CoTiMAFullFit_3)$effect.timing
ctmaPlot(CoTiMA::CoTiMAFullFit_3, activeDirectory = tempdir(), timeUnit = "Quarters",
  timeRange = c(0, 10, .1), plotAutoEffects = FALSE, plotTiming = TRUE)
```
