# Pending NEWS entries for `deepseek/work`

Move these bullets into `NEWS.md` at integration (new version, English).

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
