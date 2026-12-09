# Fresh User Guide reference replay

Reviewed 8 November 2026. This is a development-source/reference-data update,
not a new tarball, a production-library installation, or a CRAN validation claim.

## What was recomputed and what this review establishes

The replay began from public covariance/raw-input definitions, not from historical
fit estimates or a replacement old fit after failure. It covered the executable
core examples, revised six-study examples, a fresh 48-study D/BO initialization,
BiG/power, RI/IV primary and pooled examples, both 50-attempt searches, final
100000-draw Gaussian approximations, LCS and applicable native templates.
Full engine fits remain separately archived on the authorized Ryzen host.
Compatible generic templates used the approved public six-study fixture.

The guide has 85 listings, including output illustrations, installations and
user-specific templates. Their presence is not evidence of 85 successful fits
on both backends. Explicit Stan calls remain Stan; native legacy gambling/LCS
and conditional drift plotting have capability restrictions. The binary-specific
RI template was not run by relabelling continuous variables as binary.

The direct printed-value index links 712 entries to saved new results: 679 finite
comparisons and 33 matching undefined/infinite statistics. “Compared” does not
mean equal. The CSV records old/new values, differences, model and time factor.
Two malformed historical initialization headers were replaced by complete fresh
study-labelled tables rather than silently shifting study IDs.

Core guide numerical tables now show fresh saved summaries. Older optimizer
transcripts and plot illustrations are explicitly identified as historical.
Random seeds, approximation draws, coordinate scaling and software changes can
produce different numbers. No blanket reproducibility or valid-CI claim is made.

## Important statistical findings

### Final RI example: unusable propagated uncertainty

The final fit reports -2 log likelihood 49306.51362414, 96 parameters, time factor
0.1, optimizer maximum raw gradient 0.0181829 and absolute objective-change
termination. The log flags parameter 40 as possibly unidentified.

The stored observed-information matrix had a negative eigenvalue approximately
-3.98e-6. Inverting it produced a non-positive-definite covariance; the engine
applied a nearest-positive-definite covariance repair (`nearPD_cov`). This repair
is not proof of identification or trustworthy confidence intervals.

Of 100000 **already saved Gaussian approximation draws**, 15464 (15.464%) have a
nonnegative largest real eigenvalue in the two-dimensional dynamic drift block.
The phantom intercept block was excluded from this stability calculation. The
largest real eigenvalue is 38.5564. Exponentiating unstable draws explains the
extreme DT means and SDs (SD up to about 9.59e13). These are not MCMC posterior
draws. No draws were removed, no sample was extended, and no fit was repeated.
Neither these intervals nor apparently moderate medians establish valid inference.
The complete failed-uncertainty result is archived, not admitted as a newly
validated package reference.

### Final IV example: less extreme, still uncertified

The final IV fit reports -2 log likelihood 49515.30274802, 46 parameters, time
factor 0.48, maximum raw gradient 0.00954583 and objective-change termination.
Its log flags parameter 29. Its information matrix also had negative curvature
(about -1.10e-5), and its solved covariance required `nearPD_cov` repair.
None of its saved 100000 dynamic drift draws was unstable. That useful contrast
with RI does not certify its uncertainty. RI and IV are different model
structures with different selected time factors; their coefficients must not be
compared as if they shared raw coordinates or one model specification.

### SAEM template and time scaling

Both runs used the same fresh six-study input, person-level CINT variation,
`intoverpop="none"`, priors, four chains, 1000 warmup, 1000 requested draws,
maxDraws=8000, eight cores and seed 20261016. Only the second fit added
`scaleTime=1/12`.

| Time factor | Elapsed seconds | Maximum R-hat | Minimum ESS (rounded) | Divergences |
|---|---:|---:|---:|---:|
| 1 | 5421 | 4.106 | 17 | 9 |
| 1/12 | 5168 | 2.314 | 18 | 66 |

Neither run yields an adequately converged posterior. Time scaling did not solve
this example. Unchanged raw priors can imply different scientific priors after
time scaling; this is not a controlled proof of pure numerical equivalence.
Existing primary-study NUTS runs are not a matched pooled-model comparison.

### Other references and interpretation

In the fresh 48-study D/BO initialization, 42 stored primary-fit covariances
record numerical repair. This is a caution about uncertainty, not a claim that
42 studies have mathematically unidentified models. Compact teaching objects
retain this information and print a caution through their stored summary.
BiG/power examples are computational demonstrations, not independently certified
substantive tests when their inputs have problematic uncertainty.

Partial-invariance old/new baseline drift coefficients use different TI scaling:
the historical object has scaleTI=TRUE, the fresh current guide call FALSE.
Both have 49 parameters and -2LL rounded to 25265.27. Different baseline
coefficients in these coordinates are not by themselves a failed fit; rounded
likelihood agreement is not proof of identical optima. The guide now explains
this distinction. Its description of asymDIFFUSIONcov was also corrected:
for a stable linear process this is an implied stationary covariance, not an
intrinsically meaningless internal quantity.

## Reference data and compatibility safeguards

Only historically existing example names are replaced. Input definitions and
compact fresh numerical teaching results have portable paths, provenance and
explicit uncertainty status. Full ctsem/Stan/Julia fit engines are excluded.
The final failed RI/IV uncertainty fits stay in the separate archive.

Initial compact candidates accidentally omitted empirical caches; the final
initialization references preserve the **fresh** wide caches, including all 48
D/BO studies. Long-format conversion is tested in addition to wide-data reuse.
Minimal per-study records preserve initialization summary classification and
are marked `reference_only`; they are not complete ctsem fits and cannot be
used for new posterior summaries. Retrieve archived full fits for engine-level
postprocessing. Stored summary tables remain available for supported reporting.

Both data/ and inst/example-data/ carry identical serialized files. The historical
empty closing study row in prepared objects is retained. Runtime changes already
reviewed separately preserve that row at selection boundaries (edeb221) and
return NA for undefined correlation quantiles rather than aborting (f4d4279).
Neither changes the scientific model or drops invalid draws.

## Evidence and limits

- `reported-vs-new.csv`: direct indexed numerical comparisons.
- `reference-inventory.csv`: exact replaced historical names and status.
- `DRIFT_DRAW_STABILITY.csv`: raw saved-draw stability and optimizer metadata.
- `consumer-tests.txt`: final loading, cache/long conversion, summaries and tables.
- Full job/repair logs and immutable worker scripts remain under the remote run.

The initial driver retained stale errors after separately documented recoveries.
The RI follow-up and IV workflow completed; a nonzero first resumed aggregate
exit is not a new IV failure. Trailing harness parse failures after verified saved
results were recovered without refitting. Actual sampling/numerical failures
remain failures. Generic native diagnostics sidecars with missing legacy-Stan
fields were not used to infer zero identification problems.

Remaining work before treating all guide results as current inferential examples:
choose and validate a scientific response to weak RI/IV identification, validate
a well-converged matched Bayesian example, and refresh remaining historical
optimizer/plot illustrations when their statistical limitations are resolved.
No new model restrictions, exclusions or fitting runs were introduced in this review.
