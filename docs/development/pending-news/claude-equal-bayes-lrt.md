- `ctmaEqual()` and `ctmaCompFit()` no longer report a likelihood-ratio
  (-2LL difference) p-value for Bayesian fits. The chi-square reference
  distribution of the test holds under maximum likelihood only; a posterior
  sample provides no likelihood-ratio statistic. `ctmaEqual()` now stops with
  an explanatory error when the invariance model was estimated by Bayesian
  sampling (`optimize = FALSE`). Previously a Stan Bayes fit was refitted and
  tested, and a fit of the bundled Julia backend (`backend = "julia"`), which
  stores no Stan arguments, was misread as an ML
  fit. `ctmaCompFit()` withholds the p-value and warns when either model is
  Bayesian. Maximum a posteriori fits (`optimize = TRUE, priors = TRUE`) keep
  their p-value with a warning that it is only approximate. `ctmaEqual()`
  results now record `optimize` and `priors` in `$argumentList`.
- User Guide: the section on equality constraints explains why the -2LL
  difference test requires maximum likelihood estimation and names Bayesian
  alternatives (posterior of the difference between the effects, LOO/WAIC,
  Bayes factors). Cross-references to that section now use a label instead of
  a hard-coded section number, and two object names in the `summary()` calls
  of the example were corrected (`CoTiMAFullInvEq23Fit_6`).
