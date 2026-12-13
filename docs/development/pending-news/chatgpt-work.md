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

