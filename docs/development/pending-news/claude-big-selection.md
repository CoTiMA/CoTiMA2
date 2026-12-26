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
