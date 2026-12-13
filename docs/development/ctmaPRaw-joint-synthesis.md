# ctmaPRaw: opt-in joint raw-data synthesis and row/wave fixes

Implementation date: 13 December 2026. This document distinguishes the established
moment-based API, the new joint engine, and two explicitly requested legacy fixes.

## Why this change was needed

The annual SOEP prototype showed two different limitations of the old workflow:

1. Estimating moments separately in each complete longitudinal missingness pattern
   discarded many small patterns. Keeping annual data from 27 waves made those
   patterns particularly sparse.
2. Generating occupational/leadership categories separately from personality did
   not adequately preserve longitudinal and cross-variable associations.

The joint approach separates the observation masks from distribution estimation.
It keeps the masks, empirical marginals and declared valid category combinations,
then improves a selected joint correlation objective by constrained reassignment.
It does not need to estimate a covariance matrix independently in every small
missingness group.

This is an opt-in method for **raw data**, not a new inference from correlations
and pairwise N alone. Those summaries do not identify category frequencies,
missingness patterns or valid joint tuples.

## Compatibility contract

All 28 existing formal arguments remain in their original order with their
original defaults. Four named-only arguments are appended after a reserved
`...` separator:

```r
...  # reserved; extra arguments are rejected
method = "legacy"
categorical = NULL
constraints = NULL
synthesisControl = list()
```

The separator is deliberate: adding `constraints` before `...` would make an
existing abbreviation such as `co=` ambiguous with `countTolerance`. Old argument
matching remains intact; the four new arguments require their full names. Extra
arguments in `...` raise an error, as unsupported arguments did previously.

An unchanged matrix/covariance call still follows the established Gaussian or
mixed moment route. `binaries = c(0, 1)` retains its ctsem-compatible **family
vector** meaning; it is not interpreted as column indices. The historical
invisible return convention is retained. No CoTiMA fitting function is switched
to the joint engine automatically.

There are two intentional exceptions to bit-for-bit compatibility for affected
raw-data/export calls. Christian explicitly requested these bug fixes:

* Raw preparation no longer unconditionally deletes persons whose time-varying
  measurements are all missing. TI-only patterns enter the normal legacy
  synthesis/audit. Completely empty rows are retained without invented values,
  even when their pattern is below `minGroupN`: no moments need estimating.
* Wide exports no longer move later observations into earlier wave columns when
  time columns are requested. For example, an observed `x_T2` with missing `x_T1`
  remains `x_T2`, never becoming `x_T1`.

The legacy engine still omits nonempty groups below `minGroupN` or groups whose
moments it cannot synthesize; those exclusions remain in its audit. Removing the
unconditional row filter does **not** make the legacy engine an exact-N method.
Use `method="joint"` when exact preservation of all input rows/N is required.

The historical Gaussian moment engine can append all-missing allocation
placeholders. Its return value is unchanged; those placeholders are excluded
from exports as before. This exception does not apply to raw-data rows or
explicit missingness-pattern summaries.

New-method declarations supplied with `method="legacy"` produce an informative
error rather than being silently ignored. Unknown controls are also errors.

## New arguments

### `method`

* `"legacy"`: established Gaussian/mixed/pattern-moment algorithms.
* `"joint"`: raw-data initialization and constrained joint calibration.

`"joint"` requires `primaryRawData`, in the existing wide file format. It cannot
be combined with supplied covariance/correlation matrices or pattern summaries.
There is no silent fallback to a different engine.

### `categorical`

A character vector of variable names infers levels, or a named list declares them:

```r
categorical = list(
  occupation = NULL,
  management = c(1, 2, 3, 4)
)
```

Names refer to a time-varying base variable across all waves (`occupation_T0`,
`occupation_T1`, ...), or to a named TI predictor. Codes must be numeric, but
need not be consecutive or integer-valued. Non-numeric factors/labels should be
recoded explicitly before use. Explicit levels must cover every observed value.
Unused declared levels are not invented in the output.

A time-varying variable cannot be declared both binary and nominal. A nominal TI
declaration takes precedence over automatic 0/1 detection of that TI predictor.
Missingness sentinels are processed before interpreting categories; do not
include a substantive category such as SOEP `pgstib=-1` in `missingIn`.

Internally, categories are represented by mutually exclusive dummy indicators.
Output retains the original numeric category codes. Numeric distances between
those codes are never used as meaningful Pearson correlation targets.

### `constraints`

The initial implementation supports only `preserveJoint`:

```r
constraints = list(
  preserveJoint = list(c("occupation", "retirement", "self_employment"))
)
```

For each wave, that group's original tuples—including its missingness and
eligibility combinations—are reassigned within identical availability patterns.
Its within-wave joint distribution is preserved exactly. This also preserves a
binary recoding already present in the input, such as retirement derived from
occupational status.

Groups must be disjoint; merge overlapping groups explicitly. Groups containing
only TI predictors are supported. Mixing TI and time-varying variables in one
group is rejected because repeated wave-specific swaps would otherwise change
TI values inconsistently. Arbitrary formulas, derivation expressions, structural
rules and user callbacks are **not implemented** in this first release. Invalid
combinations already present in the input are preserved, not repaired.

### `synthesisControl`

| Control | Default | Meaning |
|---|---|---|
| `missingness` | `"preserve"` | Only supported policy; preserve the full pattern multiset and pairwise N. |
| `calibration` | `"pairwise"` | Only supported objective family. |
| `proposals` | `100000L` | Maximum candidate swaps; zero performs initialization only. |
| `diagnostics` | `"full"` | `"full"` independently recomputes selected target correlations; `"summary"` omits that potentially large table. |
| `minCategoryCount` | `10L` | Minimum marginal positive count for a nominal dummy to enter calibration. All categories retain their counts regardless. |
| `nominalWindow` | `1L` | Maximum **wave-index** separation between nominal dummies and time-varying numeric/binary targets; not calendar-time distance. |
| `nominalWeight` | `0.15` | Relative objective weight for selected nominal associations. |
| `maxFeatures` | `2000L` | Explicit resource guard on numeric/binary plus dummy features. |
| `maxTargets` | `100000L` | Explicit resource guard on pairwise targets. |

Limits cause an error rather than silently dropping variables or observations.
Large diagnostics can be costly: their work scales with persons times targets.
Use `diagnostics="summary"` when the full table is not needed.

The existing `seed` is the only seed control. With a supplied seed, the caller's
RNG state is restored, including on errors; with `NULL`, the caller's RNG advances.
The legacy `timeout`, `maxBinary`, `minGroupN`, `tolerance`, `countTolerance` and
moment-matrix controls do not govern the joint calibration algorithm.

`keepIntegerVariables` and `keepRangeOfVariables` remain authoritative constraints
when TRUE. The joint engine reassigns exact empirical values, so it actually
preserves integer support and ranges even if either is FALSE. FALSE does not
require the algorithm to generate fractional or out-of-range values.

## Example

The following example defines the wide-column order explicitly, so the binary
family vector is unambiguous:

```r
# Columns:
# score_T0, occupation_T0, retired_T0,
# score_T1, occupation_T1, retired_T1,
# age, gender, dT1; an original id column may be present but is ignored.

syn <- CoTiMA2::ctmaPRaw(
  activeDirectory = data_directory,
  primaryRawData = "input.rds",
  binaries = c(0, 0, 1),
  includeTIPreds = c("age", "gender"),
  missingIn = NA,
  missingOut = NA,
  seed = 1234,
  method = "joint",
  categorical = list(occupation = NULL),
  constraints = list(
    preserveJoint = list(c("occupation", "retired"))
  ),
  synthesisControl = list(proposals = 100000L, diagnostics = "full"),
  export = "synthetic.rds"
)

stopifnot(identical(syn$N, syn$original_N))
syn$calibration[c("initial_loss", "final_loss", "accepted")]
syn$constraintChecks
syn$calibration$targets
```

`calibration$proposals` and `calibration$accepted` count what the engine
actually executed, so both are zero when the run had nothing to calibrate
(for example a single wave with a single variable) even though a positive
budget was requested. `calibration$requested` repeats the requested budget and
`calibration$calibrated` states whether the engine ran at all; `initial_loss`
and `final_loss` are `NA` in that case. The C++ routine carries an internal
`legacy_variance` switch for the older variance floor, which the R wrapper
never sets: it is always `FALSE` and has no user-facing effect.

The binary vector follows variable order at T0 and is repeated over waves. It is
not a selector for every second column regardless of the supplied layout.

## What the engine does

1. Reuse the wide-file parser and existing missing-code/interval conventions,
   but do not construct small-pattern covariance matrices or discard input rows.
2. Validate nominal declarations, binary support and disjoint tuple constraints.
3. Partition each within-wave constraint group into availability blocks. Other
   columns form individual reassignment blocks. Singleton blocks are retained.
4. Construct a regularized Gaussian rank initialization for varying numeric and
   binary columns. Empirical values are assigned by generated scores; binary
   and continuous coordinates initialize constrained tuples jointly.
5. Construct primary and one-hot features. Calibration targets comprise all
   numeric/binary pairs, nearby nominal-to-numeric pairs, TI associations,
   same-wave cross-variable nominal pairs, and same-category persistence to the
   preceding available wave. This is **not every possible cross-lag nominal pair**.
6. Use the generalized Rcpp swap engine. Random proposals are supplemented with
   within-family guidance and proposals directed at poorly matched correlations.
   Sparse current-synthetic category/upper-tail pools help rare categories and
   influential supervision-count values. A proposal is accepted only if it
   improves the joint objective. Extra small conditional-moment penalties and
   downweighting below pairwise N=100 follow the prototype.
7. Verify the observation masks, empirical marginals, declared tuple frequencies
   and all pairwise Ns. Shuffle output rows without returning the permutation.
8. Recompute final primary correlations. Full diagnostics independently recompute
   each selected dummy/numeric target from the final data.

Nominal codes are not rounded Gaussian values. The approach is empirical-value
reassignment/calibration, not exact Gaussian `mvrnorm(empirical=TRUE)` and not
independent sampling from a fitted generative distribution.

## Return object

Existing standard components remain available: `data`, `correlation`, `N`,
`lostN`, `original_correlation`, `original_N`, `correlation_difference`, `audit`,
`diagnostics`, `overallLostN`, `relativeLostN`, and `exportFile` when exporting.
For joint synthesis, losses of N are zero and the audit retains every pattern.
The per-pattern moment-error fields are NA: the new engine does not promise
exact moments within each complete missingness pattern.

New components are `method`, `layout`, `categorical`, `calibration`,
`constraintChecks` and `missingnessChecks`. The primary correlation matrices use
NA in nominal rows/columns because arbitrary category codes have no metric
meaning. Their observation counts are still present in N; one-hot comparisons
are in `calibration$targets` with full diagnostics.

## Rows, times and exports

* Both engines now retain rows through wide export, including all-missing rows.
* Wide `T0`, `T1`, ... report the common scheduled grid. `dT1`, `dT2`, ... report
  adjacent scheduled intervals. There is no wave-column compaction.
* Long output contains observed occasions and generated IDs. Its dT is the gap
  since the preceding observed occasion, zero at the first one.
* A person without any observed time-varying variable has no representable long
  row. Long export raises an explicit error. Use wide output, or include an
  observed presence/attendance variable when an otherwise empty occasion exists.
* An entirely missing occasion cannot be distinguished from absence from a wide
  file unless such a presence indicator is supplied. No record-presence metadata
  is invented.
* Original `id` is not exported. Wide data have no ID column, as before; long IDs
  are newly generated after row shuffling.
* The existing `0.001` interval marker still masks its corresponding wave before
  synthesis. Exact N refers to those parsed analysis data; masked cells are
  counted in `missingnessChecks$time_masked_cells`.
* Individual irregular time intervals are not synthesized. Existing mean/mode
  inference or an explicit common `delta_t` remains in effect.

## Dependencies and implementation layout

The package keeps `NeedsCompilation: no`. Rcpp is an optional Suggests dependency.
Only a positive-budget joint calibration needs Rcpp and a working C++ compiler.
`inst/cpp/ctmaPRawJoint.cpp` is lazily compiled into a private, session-cached
function. Installing or loading CoTiMA2, and all legacy calls, do not trigger it.
An initialization-only or degenerate call without calibration targets does not
compile it either. There is no network access or automatic package installation.

* `R/ctmaPRaw.R`: four appended arguments, explicit dispatch, unchanged legacy
  moment engine.
* `R/ctmaPRawJoint.R`: declarations, constraints, initialization, feature/target
  construction, diagnostics and lazy engine loader.
* `inst/cpp/ctmaPRawJoint.cpp`: generalized calibrated-swap engine, supporting any
  number of declared variable families and non-integer numeric nominal codes.
* `R/ctmaPRawExport.R`: shared parsing, retained rows, fixed-grid wide export and
  explicit long-export rejection of unrepresentable persons.
* `R/ctmaPRawPairwise.R`: retain completely empty patterns without estimating
  nonexistent moments; ordinary legacy minGroupN rules remain.

## Validation and limits

Regression tests cover argument order/default dispatch; joint seed reproducibility
and RNG restoration; exact N/missingness/marginals; binary recodings and valid
nominal tuples; fractional numeric category codes; more than the prototype's
four numeric/three nominal families; invalid declarations; initialization without
Rcpp; empty data; TI-only rows; and fixed-grid/long-export semantics. Existing
ctmaPRaw tests are included, with the old shifted-wave expectation corrected.

Test run on 13 December 2026 (Mac, `pkgload::load_all()`, Rcpp and clang++
available, so the C++ engine was compiled): all six `test-ctma-praw-*.R` files
pass (250 assertions), and the full suite of the branch passes with 103 files,
3632 assertions, 0 failed, 0 errors, 0 skipped. The first run found one
regression: retaining empty patterns let a call whose nonempty patterns all fell
below `minGroupN` return only all-NA rows instead of the established
`ctma_synthesis_error`. Fixed in `R/ctmaPRawPairwise.R`: empty patterns alone
no longer count as a successful synthesis when persons with observations exist;
an input without any observation still keeps its empty rows. The SOEP
prototype's previously reported 0.004 mean / 0.091 maximum primary-correlation
error is **not** a benchmark of this newly generalized package implementation.
A new full SOEP benchmark or CoTiMA fit comparison requires a separate run.

Important limitations:

* Exact N and marginals do not imply exact correlations or equivalent fitted
  CoTiMA/ctsem parameters. Calibration is budget-limited and may reach local optima.
* The correlation comparisons are calibration diagnostics, not held-out validation.
* Rare-category indicators below the configured count threshold are not individually
  calibrated, although their counts and declared tuple constraints remain intact.
* Empirical values, joint tuples and rare masks are reused. Singleton blocks may
  remain unchanged; with restrictive constraints, an entire original record can
  coincide with a synthetic one. No formal anonymity/disclosure guarantee follows
  from new IDs or from this method. Data-use permission remains relevant.
* The first release intentionally does not add long-format input, arbitrary
  derivation expressions, a privacy mechanism, an automatic convergence claim,
  or synthesis from pairwise moments alone.
