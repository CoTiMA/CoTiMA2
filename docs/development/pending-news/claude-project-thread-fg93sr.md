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
