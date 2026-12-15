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
- New engine-free test file `tests/testthat/test-native-legacy-summary.R`
  (23 assertions).
