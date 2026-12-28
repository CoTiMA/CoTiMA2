## Study effects under ctsem 4.0.0

- `ctmaFit()` requests `tipredDefault = TRUE` when it builds the model. ctsem
  4.0.0 changed this default to `FALSE`, which removed effects without an
  error. With `studyVarying = NULL`, the study dummies no longer affected
  DIFFUSION and T0VAR. With `cluster`, the cluster dummies affected DRIFT only.
  Models with the default `studyVarying` and no `cluster` were not affected.
  Refit affected models that were estimated with ctsem 4.0.0.
