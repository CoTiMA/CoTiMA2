- Native ctsem compatibility checks validate the fitting and uncertainty
  interfaces that CoTiMA2 uses. The removal of the public `ctLaplaceCheck()`
  no longer disables `backend = "ctsemjulia"`; ctsem manages those checks
  internally. Missing or incompatible required fitting functions still stop
  the workflow. Legacy public Laplace-check routes remain recognised.
