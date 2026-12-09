# Independent binary likelihood verification — 27 October 2026

Tested implementation: ctsem juliaFit revision **57a9758d**, version 4.0.0, accessed through CoTiMA2 0.14.33's native adapter. This report concerns this pinned revision and these models, not every Julia backend or later upstream revisions.

## Finding

The extreme-variance solutions from the paired identification pilot have materially inflated native likelihoods relative to independent integration. This is not explained by the reference's grid resolution or by the CINT/MANIFESTMEANS coordinate mapping. **The native and reference likelihoods rank the two fitted solutions in the opposite order in both selected datasets.**

| Simulated dataset / fitted solution | Native log likelihood | Independent reference | Reference minus native |
|---|---:|---:|---:|
| Balanced, n=100, free Q, MANIFESTMEANS (Q=22.65) | -1550.569 | -1550.648 | -0.079 |
| Balanced, n=100, free Q, CINT (Q=3,042,400) | -1496.705 | -1552.532 | -55.826 |
| Rare outcome, n=100, free Q, MANIFESTMEANS (Q=37,797.55) | -1231.782 | -1248.133 | -16.351 |
| Rare outcome, n=100, free Q, CINT (Q approximately 3.89e-7) | -1246.874 | -1246.874 | -0.001 |

These are evaluations at the stored fitted parameters, not independent re-optimizations. Neither reference optimum nor corrected standard errors have been established.

## Independent calculations

The models have diagonal DRIFT, DIFFUSIONcov, initial covariance and LAMBDA, no random effects, and independent continuous and binary measurements. Their joint likelihood therefore factors into a scalar Gaussian continuous-time Kalman likelihood and a scalar logistic-Gaussian latent-process likelihood. Parameter extraction used **DIFFUSIONcov, T0cov and MANIFESTcov**, rather than confusing the model's SD parameter matrices with covariances.

1. A standalone base-R implementation propagates the complete binary filtering density on a state grid, without projecting the posterior back to a Gaussian. Time-specific grids standardize by the exact unconditional Gaussian mean/variance. Gaussian transition bin masses use normal CDF differences. Binary emissions use bin-averaged logistic probabilities. The independent continuous component uses the exact scalar Kalman recursion. No ctsem or CoTiMA2 code is called by this reference.
2. All twelve selected fits were checked at 101, 201, 401, 801 and 1601 grid cells. The two extreme cases were additionally checked at 3201 and 6401 cells. Their final total likelihood changes were approximately **0.0000016 and 0.0000680**, far smaller than the discrepancies above. Grid refinement is an empirical accuracy check, not a formal absolute-error bound.
3. An independent Monte Carlo implementation samples the eight-dimensional Gaussian latent trajectory and averages conditional probabilities of the observed binary patterns. Each extreme case used eight independent batches of 1,048,576 draws (8,388,608 total). Its binary log-likelihood estimates were -553.816 and -242.777, with Monte Carlo SEs of the batch means approximately 0.028 and 0.029. Corresponding fine-grid values were -553.772 and -242.778. The differences are consistent with Monte Carlo uncertainty and much smaller than the native discrepancies. Log-transform Monte Carlo bias is not separately corrected.
4. Analytic reference checks passed for independent symmetric Bernoulli observations (log likelihood -N log 2) and a single Gaussian observation with known marginal variance.
5. Freshly constructed ctsem models reproduced five stored native likelihoods within 1.3e-6, including both extremes, without CoTiMA2 or saved fit objects. This localizes the discrepancy to the tested native ctsem calculation rather than the CoTiMA2 adapter.

Stable n=400 controls had total reference/native differences of about 0.001 or less; moderate n=100 solutions in the table differed by about 0.079. A Gaussian-projected nonlinear filter can approximate the full latent-path likelihood, so exact agreement is not assumed in every case. The 16–56 log-likelihood-point discrepancies and reversed rankings at extreme variance are the material concern.

## Interpretation

The preceding pilot's extreme estimates cannot be interpreted solely as statistical weak identification or competing valid maxima of the exact model likelihood. Numerical approximation of the native binary likelihood is materially involved in these cases. Convergence, small gradients, and successful mapping between intercept parameterizations do not certify objective accuracy.

The inspected source uses scalar categorical integration followed by Gaussian projection; the specific contributions of quadrature accuracy versus Gaussian closure have **not** been isolated. This report does not claim that either mechanism alone is the confirmed root cause. No upstream engine code, default, or parameter bound was changed.

Recommended next step: provide the portable reproducer to Charles Driver and resolve the likelihood-accuracy issue before deriving an automated diffusion-fixing rule or trusting the extreme fitted solutions. This report and reproducer have not been emailed automatically.

## Reproduction

The companion directory includes parameters.csv, three simulated data CSVs, grid.R, mc.R, native-reproduce.R and the comparison tables. From R with that directory as the working directory:

```r
Sys.setenv(REFERENCE_ROOT = getwd())
source("grid.R")                  # base R only; default five grid resolutions
source("mc.R")                    # requires Rcpp and a working C++ compiler
# In an experimental ctsem session:
source("native-reproduce.R")      # no CoTiMA2 dependency or saved fit objects
```

The native reproducer uses exported physical parameters in newly constructed models; covariance matrices are converted to SD parameter matrices where ctsem requires that representation. The binary observation link is logistic with unit loading and zero added binary measurement variance.

Full records are retained on Ryzen under /home/cdormann/SynologyDrive/R/CoTiMA2-Benchmark/binary-identification-20261027/independent-reference.
