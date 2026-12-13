# Pending NEWS entries for `deepseek/work`

Move these bullets into `NEWS.md` at integration (new version, English).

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
- The legacy DRIFT recovery reads the `matrix` column when the estimate table
  has one (native table) and falls back to the `DRIFT ...` rownames (Stan table).
  Cell labels keep the established `V<col>toV<row>` convention, so the row-wise
  `V1toV1, V2toV1, V1toV2, V2toV2` order of every stored DRIFT vector is
  unchanged.
- Both "does not contain recoverable DRIFT estimates" errors now name
  `class(x)` and the branch that was taken, so a misfiled fit is diagnosable from
  the message alone.
- The native detection deliberately does not fire on an object that already
  carries usable `modelResults$DRIFT`: `ctmaPower()` results record
  `backend = "ctsemjulia"` (inherited from the fitted object) but plot power
  curves, not drift trajectories, and must keep their own branch.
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
- The plot parameters `col`, `lty`, `lwd`, `type` and `pch` now also reach the
  funnel, forest and power plots, not only the discrete-time drift plots. They
  arrive as `fit$col` etc. through `.ctmaPlotStyleArgs()` and keep the historical
  appearance while unset: funnel plots colour their study points (`col`, `pch`,
  `type`) and draw the confidence polygon with `lty`/`lwd`, forest plots colour
  the study rectangles and intervals (`col`, `lty`, `lwd`; the canvas stays
  `type = "n"` because a forest plot draws rectangles and intervals, not points),
  and power plots use `col`/`lty`/`lwd`/`type` whenever the power-specific
  `fit$pow.*` settings are absent, which still win. Two dead settings were wired
  up on the way: `pow.type` and `pow.lty` were computed but never passed to
  `plot()`; their defaults (`"l"` and `1`) reproduce the previous output exactly.
- New engine-free test file `tests/testthat/test-plot-funnel-forest-power-style.R`
  (14 assertions) compares rendered PNG pages, because an ignored plot parameter
  produces a byte-identical image: `col`, `pch` and `lty`/`lwd` for funnel plots,
  `col` and `lwd` for forest plots, the `col`/`lwd` fallback for power plots, the
  precedence of `pow.col`, recycling over fitted objects, and unchanged output
  for `NULL` settings. Before the change 7 of the 14 assertions fail.

  "Legacy summary does not uniquely identify every DRIFT matrix cell."
