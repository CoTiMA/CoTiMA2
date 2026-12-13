# Development: ctmaPRaw joint raw-data synthesis

- Add opt-in `method="joint"`, `categorical`, `constraints`, and
  `synthesisControl` arguments at the end of the existing signature. Raw-data
  calibration preserves all rows, missingness patterns, pairwise N, marginals,
  and declared within-wave tuples. Rcpp/compiler use is optional and lazy.
- Fix raw preparation dropping persons without time-varying observations;
  retain empty patterns, while preserving legacy minGroupN rules for nonempty
  patterns. A call whose nonempty patterns all fail still raises
  `ctma_synthesis_error`; empty patterns alone are not a successful synthesis. All-NA columns inferred as logical by text readers are accepted.
- Fix wide exports shifting later waves into earlier columns. Time columns now
  describe the fixed scheduled grid. Long exports explicitly reject persons
  without any observed occasion instead of silently dropping them.
- Document compatibility, constraints, diagnostics, optional dependencies and
  limitations in `docs/development/ctmaPRaw-joint-synthesis.md`.
- Fix the ctsem contract test under `R CMD check`: the DESCRIPTION lookup used
  the source-tree path only, so `checking tests` failed for an installed
  package. It now falls back to `system.file("DESCRIPTION", package="CoTiMA2")`.
- Report the requested calibration budget: `calibration$proposals` and
  `accepted` count executed swaps, so a run with nothing to calibrate (one wave,
  one variable) reported `proposals = 0` while `calibration$control$proposals`
  said otherwise. `calibration$requested` and `calibration$calibrated` now make
  that state explicit. New `tests/testthat/test-ctma-praw-joint-fallback.R` also
  pins that such a run loads no compiler, that a failing engine stops the
  synthesis instead of returning raw values, and that the compiled engine is
  cached per session. The C++ `legacy_variance` switch is documented as unused
  by the R wrapper (always `FALSE`).
- Review of the joint engine (masks, marginals, `preserveJoint` tuples, RNG
  restoration, resource limits) found no correctness defect. New
  `tests/testthat/test-ctma-praw-joint-review.R` pins the reviewed invariants:
  exact pairwise N and marginal multisets for a nominal/binary/TI-predictor mix,
  one valid `preserveJoint` check per wave, rejection of groups mixing
  time-varying and TI variables, identical column retention of `method="joint"`
  and the legacy route when `includeTIPreds` is unset, and the `maxFeatures` /
  `maxTargets` errors. `preserveJoint` names base variables, not columns, so a
  group is always checked wave by wave.

