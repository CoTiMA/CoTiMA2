- `ctmaEqual()` and `ctmaCompFit()` no longer report a likelihood-ratio
  (-2LL difference) p-value for Bayesian fits. The chi-square reference
  distribution of the test holds under maximum likelihood only; a posterior
  sample provides no likelihood-ratio statistic. Previously a Stan Bayes fit
  was refitted and tested, and a fit of the bundled Julia backend
  (`backend = "julia"`), which stores no Stan arguments, was misread as an ML
  fit. `ctmaCompFit()` withholds the p-value and warns when either model is
  Bayesian. Maximum a posteriori fits (`optimize = TRUE, priors = TRUE`) keep
  their p-value with a warning that it is only approximate. `ctmaEqual()`
  results now record `optimize` and `priors` in `$argumentList`.
- For a Bayesian invariance model (`optimize = FALSE`), `ctmaEqual()` no
  longer refits. It computes, from the posterior draws of the supplied fit,
  all g(g-1)/2 pairwise differences of the g invariant DRIFT effects and
  reports for each pair the posterior mean, sd and median, the probability
  that the first effect is larger, the credible intervals of the new argument
  `credibleLevels` (default `c(0.95, 0.99)`) with whether 0 lies inside them,
  a simultaneous (sup-t) credible band when there are several pairs, and,
  with the new argument `rope`, the share of draws inside a region of
  practical equivalence and an equal/different/undecided classification. The
  result has class `CoTiMAEqualPosterior` (table in `$posteriorDifferences`,
  printed by `summary()`).
- User Guide: the section on equality constraints explains why the -2LL
  difference test requires maximum likelihood estimation and describes the
  posterior differences for Bayesian fits. Cross-references to that section
  now use a label instead of a hard-coded section number, and two object
  names in the `summary()` calls of the example were corrected
  (`CoTiMAFullInvEq23Fit_6`).
