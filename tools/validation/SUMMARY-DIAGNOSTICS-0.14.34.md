# CoTiMA2 0.14.34 summary diagnostics — 27 October 2026

## Change

New native Julia fits retain their native classes and add a CoTiMA2 summary
subclass/footer. ctmaFitDiagnostics() also reads older stored fits without
starting Julia. It separates optimizer convergence, identification diagnostics,
parameter-transform saturation, nonfinite estimates, and posterior diagnostics.
Bayesian optimizer convergence is labelled as placement convergence. Study
diagnostics retain primary-study identifiers.

Native fits cache point-estimate population matrices. Binary linear-predictor
SD above 10 at Time 0 or the population stationary covariance is explicitly a
heuristic flag; no parameter, bound, SE or model constraint changes. Missing
diagnostics remain unknown. The implementation does not certify the accuracy
of the native binary likelihood or fix the upstream discrepancy reported earlier.

## Validation

- Final regression suite: 818 passing assertions, 11 test-level warnings,
  zero failures and zero skips. The final source-package check reports Status: OK.
- Real stored native extreme, unidentified and Bayesian fits: checks and native
  summaries preserve their tables and append the intended separate diagnostics.
- New public ctmaInit() fit of three mixed continuous/binary primary studies:
  completed; each study's identification and saturation findings appear under
  its own study number. Existing native identification warnings were retained.
- Reloaded extreme fit in a fresh R process with deliberately invalid
  JULIA_BINDIR/JULIA_HOME: diagnostics completed successfully using cached
  matrices, without starting Julia.
- All Rnw guides compiled; source tarball installation succeeded. Manual and
  vignette-output rebuilding are disabled for the subsequent R CMD check;
  PDF compilation is verified separately.

Remote records: /home/cdormann/SynologyDrive/R/CoTiMA2-Benchmark/summary-diagnostics-20261027

Main-project modifications are not automatically pushed by this validation.
