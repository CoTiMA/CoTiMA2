## Selection models in `ctmaBiG()`

- `ctmaBiG(selection = TRUE)` adds selection models with a priori weights
  (Vevea & Woods, 2005), the sensitivity analysis for publication bias
  reported by Guthier, Dormann, and Voelkle (2020, Table 6). Common and random
  effects of each drift coefficient are estimated without selection and under
  moderate and severe one-tailed and two-tailed selection. With `dt`, the
  discrete time effects are covered as well. The default `selection = FALSE`
  leaves the results unchanged.
- `selectionDirection`, e.g. `c(V1toV2 = 1)`, specifies the expected direction
  favoured by one-tailed selection. The sign of the common effect is used for
  coefficients that are not specified. The output reports the directions used.
  Directions of auto effects refer to continuous time.
- `selectionCuts` and `selectionWeights` replace the default p value intervals
  and weights.
- A warning names the coefficients for which a p value interval contains three
  or fewer studies. The number of studies per interval is part of the output.
- The random effects use a maximum likelihood estimate of tau2, whereas the
  established random effects use the DerSimonian-Laird estimate. Both can
  therefore differ without selection.

## Egger's tests, PET-PEESE and funnel plots

- `ctmaBiG()` reports which estimator the PET-PEESE rule selected for each
  effect, with the p value of the PET estimate that decides on it.
- `ctmaBiG(lagAdjustment = TRUE)` additionally reports Egger's tests and
  PET-PEESE corrections of the continuous time effects with the logarithm of
  the mean time lag of each study as a covariate. Short lags can make both a
  drift coefficient and its standard error large, which looks like publication
  bias.
- `ctmaPlot(funnelMaxSE = )` limits the standard error axis of funnel plots to
  a value or, with `"auto"`, omits studies with an extreme standard error. The
  omitted studies are named. The default shows all studies as before.
- Fixed: `ctmaBiG()` stopped with an error for OpenMx-fitted Init fits after
  the analysis had been completed.
- Fixed: `plot()` stopped with "The DRIFT/SE dimensions do not match the stored
  study count" for results of `ctmaBiG(excludeStudies = )`. Funnel and forest
  plots now show the analysed studies only.
