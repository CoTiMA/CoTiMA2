# CoTiMA2 >= 0.14.69.9002. f is the original pooled bivariate fit.
# Route A: reuse exactly the stored pooled data and model.
base_model <- list(
  data = f$data,
  ctModel = f$studyFitList$ctstanmodelbase,
  argumentList = f$argumentList,
  studyList = f$studyList
)

re_controls <- list(
  study_random_effects = "DRIFT",
  study_covariance = "independent",
  study_dummy_ti = base_model$ctModel$TIpredNames[
    seq_len(length(f$studyList) - 1L)],
  intoverpop = "none",
  sampleControl = list(sampler = "nuts", seed = 1234)
)

# Preflight, without estimation:
setup_random <- CoTiMA2::ctmaFit(
  model = base_model, backend = "ctsemjulia",
  optimize = FALSE, priors = TRUE,
  chains = 4, iter = 2000, coresToUse = 4,
  backendArgs = re_controls, fit = FALSE
)

# Run when ready to start estimation:
# f_random <- CoTiMA2::ctmaFit(
#   model = base_model, backend = "ctsemjulia",
#   optimize = FALSE, priors = TRUE,
#   chains = 4, iter = 2000, coresToUse = 4,
#   backendArgs = re_controls
# )
# summary(f_random)

# Route B: rebuild from study-level inputs (refits the individual studies).
# The example below describes an unconstrained bivariate model. Explicitly
# repeat any original equality, stationarity, measurement, or time-scale
# settings in BOTH construction calls. This route is not automatic cloning.
# studies <- CoTiMA2::ctmaFitToPrep(f)
# init <- CoTiMA2::ctmaInit(
#   primaryStudies = studies, n.latent = 2,
#   indVarying = "MANIFEST", backend = "ctsemjulia"
# )
# f_random <- CoTiMA2::ctmaFit(
#   ctmaInitFit = init, indVarying = "MANIFEST",
#   backend = "ctsemjulia", optimize = FALSE, priors = TRUE,
#   chains = 4, iter = 2000, coresToUse = 4,
#   backendArgs = list(
#     study_random_effects = "DRIFT", study_covariance = "independent",
#     intoverpop = "none", sampleControl = list(sampler = "nuts", seed = 1234)
#   )
# )
# Notes:
# - ctmaFitToPrep(f) uses the stored study matrices; pseudo-data may be regenerated.
# - reUseEmprawData=TRUE requires cached wide data, typically in the original init fit.
# - Independent study effects do not restrict the person-level covariance.
# - Native ctsem priors are not automatically identical to ctmaReFit priors.
