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
- Review of the joint engine (masks, marginals, `preserveJoint` tuples, RNG
  restoration, resource limits) found no correctness defect. New
  `tests/testthat/test-ctma-praw-joint-review.R` pins the reviewed invariants:
  exact pairwise N and marginal multisets for a nominal/binary/TI-predictor mix,
  one valid `preserveJoint` check per wave, rejection of groups mixing
  time-varying and TI variables, identical column retention of `method="joint"`
  and the legacy route when `includeTIPreds` is unset, and the `maxFeatures` /
  `maxTargets` errors. `preserveJoint` names base variables, not columns, so a
  group is always checked wave by wave.

