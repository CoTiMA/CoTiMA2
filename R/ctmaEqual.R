#' ctmaEqual
#'
#' @description test if the two or more invariant drift parameters in the CoTiMAFit object supplied are equal. The supplied CoTiMA fit-object
#' (ctmaInvariantFit) has to be a model fitted with \code{\link{ctmaFit}} where at least two parameters were set invariant across primary studies (e.g., 2 cross
#' effects). All parameters that are set invariant in the supplied model are then constrained to be equal by ctmaEqual (no user action
#' required), the model is fitted, and a log-likelihood ratio test is performed informing about the probability that equality applies.
#' The likelihood-ratio test requires maximum likelihood fits (\code{optimize = TRUE, priors = FALSE}). A fit estimated by
#' Bayesian sampling (\code{optimize = FALSE}) is rejected, because the -2LL difference of Bayesian fits has no chi-square
#' reference distribution; a maximum a posteriori fit (\code{priors = TRUE}) produces a warning that the p-value is only approximate.
#'
#' @details Native pooled Gaussian ML inputs can be refitted with any supported backend (by default ctsem's native \code{"ctsemjulia"}) without transferring raw starts. Native binary/ordinal, Bayesian, study-random-effect and derived-DRIFT equality refits are not supported. Numerical failure to obtain admissible uncertainty draws remains an error, not validated inference.
#'
#' @param ctmaInvariantFit  object to which a CoTiMA fit has been assigned to (i.e., what has been returned by \code{\link{ctmaFit}}).
#' In most cases probably a model in which (only) two effects were specified with invariantDrift.
#' @param activeDirectory defines another active directory than the one used in ctmaInvariantFit
#' @param digits Number of digits used for rounding (in outputs)
#' @param coresToUse If neg., the value is subtracted from available cores, else value = cores to use
#' @param backend estimation backend for the equality refit: ctsem's native
#'   \code{"ctsemjulia"} (the default), \code{"stan"}, or CoTiMA2's
#'   experimental \code{"julia"}. A native pooled Gaussian ML input can be
#'   refitted with these backends; raw starts are not transferred. Native
#'   binary, Bayesian and derived-DRIFT equality refits are not supported.
#' @param backendArgs named list of controls for the selected backend. Native
#'   defaults are shown by
#'   \code{ctmaBackendDefaults("ctsemjulia", "ML", "ctmaEqual")};
#'   use \code{ctmaBackendDefaults("stan")} for the Stan controls.
#' @param refitAttempts Number of independent equality refits (single integer
#'   >= 1). Every start is run and the lowest -2LL is reported; a start that
#'   reaches the supplied fit's -2LL ends the search because no constrained fit
#'   can improve on it. \code{1} restores a single refit.
#' @param refitSeed Optional single integer (>= 0) from which the seed of every
#'   attempt is derived. The seeds are returned in \code{$refit_attempts}, so
#'   an accepted result can be recomputed with the same \code{refitSeed}. With
#'   \code{NULL} a seed is drawn from the current random stream, so
#'   \code{set.seed()} before the call makes the run reproducible.
#' @param startValuesFromFit Logical. If \code{TRUE}, the raw estimates of the
#'   supplied fit are transferred to the constrained layout by parameter name,
#'   and the second and later attempts start there instead of at random engine
#'   starts. Because tying parameters merges labels, a merged coordinate starts
#'   at the mean of the estimates it was built from. Coordinates without a
#'   counterpart are an error; there is no positional fallback. The first
#'   attempt always runs from an engine start, because the constrained layout is
#'   only known from a fitted model. Defaults to \code{FALSE}.
#'
#' @importFrom  parallel detectCores
#' @importFrom  ctsem ctFit
#' @importFrom  OpenMx vech2full
#'
#' @export ctmaEqual
#'
#' @examples
#' # Fit a CoTiMA with a set of parameters set equal that were set
#' # invariant in a previous model (of which the fit object is
#' # supplied in argument ctmaInvariantFit)
#' \dontrun{
#' CoTiMAFullInv23Fit_6$activeDirectory <- "/Users/tmp/" # adapt!
#' CoTiMAFullInvEq23Fit_6 <- ctmaEqual(ctmaInvariantFit=CoTiMAFullInv23Fit_6)
#' }
#'
#' @details Equality refits use fresh engine starting values because tying parameters
#' changes the raw parameter layout. Equality across incompatible parameter
#' transformations is rejected before fitting. Nesting gives
#' \code{-2LL(constrained) >= -2LL(free)}, so a constrained refit may legitimately
#' fit worse than the supplied fit and cannot fit better; independent starts can
#' differ only by stopping in different local optima. \code{ctmaEqual} therefore
#' runs \code{refitAttempts} starts, reports the lowest -2LL, and warns when the
#' starts disagree or when the refit beats the supplied fit. Every attempt runs
#' under its own seed, and the attempts are returned in \code{$refit_attempts}
#' together with \code{$refit_diagnostics}.
#'
#' @return returns a model where two or more parameters were set equal across primary studies and a log-likelihood difference test
#' reporting a likelihood-ratio comparison. Its p-value is not the probability that equality is true.
#'
#' @param ... Reserved. Unknown arguments are rejected with a migration hint where applicable.
ctmaEqual <- function(
    ctmaInvariantFit=NULL,
    activeDirectory=NULL,

    digits=4,
    coresToUse=2,
    backend=c("ctsemjulia", "stan", "julia"),
    backendArgs=list(),
    refitAttempts=5L,
    refitSeed=NULL,
    startValuesFromFit=FALSE, ...)

{  # begin function definition (until end of file)
  .ctmaCheckRetiredArguments(match.call(expand.dots = FALSE), "ctmaEqual")
  .ctmaVersionNote()
  .ctma_timer <- .ctmaRegisterExecutionTimer("ctmaEqual")
  on.exit(.ctma_timer(), add = TRUE)

  .ctmaCheckCtsemJuliaRequest(backend, "ctmaEqual", supported = TRUE)

  # check if fit object is specified
  if (is.null(ctmaInvariantFit)){

    ErrorMsg <- "\nA fitted CoTiMA object with more than a single invariant drift effect (fit of ctmaFit) has to be supplied compare the effects. \nGood luck for the next try!"
    stop(ErrorMsg)
  }

  julia_input <- inherits(ctmaInvariantFit, "ctmaJuliaFit")
  native_input <- inherits(ctmaInvariantFit, "CoTiMAPooledJuliaFit")
  supported_model_type <- length(ctmaInvariantFit$model.type) == 1L &&
    !is.na(ctmaInvariantFit$model.type) &&
    ctmaInvariantFit$model.type %in% c("mx", "stanct", "ct")
  # check if mutipleDriftFit object is supplied
  if (!julia_input && !native_input && !supported_model_type) {

    ErrorMsg <- "\nA fitted CoTiMA object with more than a single invariant drift effect (fit of ctmaFit) has to be supplied compare the effects. \nGood luck for the next try!"
    stop(ErrorMsg)
  }

  # ctmaEqual exists to deliver a likelihood-ratio (-2LL difference) test. Its
  # chi-square reference distribution holds for maximum likelihood fits only:
  # a posterior sample provides no likelihood-ratio statistic, and a MAP
  # optimum is not the likelihood maximum.
  input_estimation_mode <- .ctmaFitEstimationMode(ctmaInvariantFit)
  if (identical(input_estimation_mode, "bayes")) stop(
    "ctmaEqual: the supplied fit was estimated by Bayesian sampling ",
    "(optimize = FALSE). The -2LL difference test performed by ctmaEqual is a ",
    "likelihood-ratio test and has no chi-square reference distribution for ",
    "Bayesian fits, so its p-value would not be interpretable. Either refit ",
    "the invariance model by maximum likelihood (optimize = TRUE, ",
    "priors = FALSE) and use ctmaEqual, or judge equality from the posterior ",
    "of the difference between the invariant effects in the Bayesian fit.",
    call. = FALSE)
  if (identical(input_estimation_mode, "map")) warning(
    "ctmaEqual: the supplied fit is a maximum a posteriori fit ",
    "(optimize = TRUE, priors = TRUE). The -2LL difference test assumes ",
    "maximum likelihood, so its p-value is only approximate. Refit the ",
    "invariance model with priors = FALSE for a valid likelihood-ratio test.",
    call. = FALSE)

  inherited_stan_args <- ctmaInvariantFit$argumentList$CoTiMAStanctArgs
  inherited_estimation <- ctmaInvariantFit$argumentList$estimation
  if (is.null(inherited_estimation)) {
    inherited_optimize <- inherited_stan_args$optimize
    inherited_estimation <- if (isFALSE(inherited_optimize)) "Bayes" else "ML"
  }
  selected_backend <- match.arg(tolower(backend)[1L], c("ctsemjulia", "stan", "julia"))
  backend_resolution <- .ctmaResolveFitBackend(
    backend = selected_backend,
    backendArgs = backendArgs,
    legacy_stan_args = if (identical(selected_backend, "stan") &&
      !length(backendArgs)) inherited_stan_args else NULL,
    estimation = inherited_estimation,
    workflow = "ctmaEqual"
  )
  backend <- backend_resolution$backend
  requested_estimation <- backend_resolution$estimation
  resolved_backend_args <- backend_resolution$backend_args
  CoTiMAStanctArgs <- if (identical(backend, "stan")) {
    .ctmaResolveAllInvStanArgs(overrides = backend_resolution$stan_args)
  } else {
    .ctmaResolveAllInvStanArgs(
      optimize = identical(requested_estimation, "ml"),
      priors = identical(requested_estimation, "bayes")
    )
  }

  input_model <- if (native_input) {
    .ctmaEqualNativeModel(ctmaInvariantFit)
  } else if (julia_input) {
    ctmaInvariantFit$source_object$ctModel
  } else {
    stored <- ctmaInvariantFit$studyFitList
    candidate <- stored$ctstanmodelbase
    if (is.null(candidate) && length(stored) && is.list(stored[[1]])) candidate <- stored[[1]]$ctstanmodelbase
    candidate
  }
  if (is.null(input_model)) {
    stop("The supplied fit does not contain its ctsem model specification.", call. = FALSE)
  }
  drift_rows_all <- which(input_model$pars$matrix == "DRIFT")
  labels <- input_model$pars$param[drift_rows_all]
  if(any(!is.na(labels) & !grepl("^[[:alpha:].][[:alnum:]_.]*$",labels))) stop(
    "ctmaEqual requires explicit DRIFT parameter labels. Equality constraints on derived DRIFT expressions are not supported.",call.=FALSE)

  ti_effect_columns <- if(length(input_model$TIpredNames)) paste0(input_model$TIpredNames, "_effect") else character()
  invariant_rows <- if (length(ti_effect_columns)) {
    drift_rows_all[apply(
      input_model$pars[drift_rows_all, ti_effect_columns, drop = FALSE],
      1L, function(x) all(!as.logical(x))
    )]
  } else drift_rows_all
  invariant_rows <- invariant_rows[!is.na(input_model$pars$param[invariant_rows])]
  invariant_names <- as.character(input_model$pars$param[invariant_rows])
  if (length(invariant_names) < 2L) {

    ErrorMsg <- "\nA fitted CoTiMA object was supplied, but is has to have more than a single invariant drift effect to compare the effects. \nGood luck for the next try!"
    stop(ErrorMsg)
  }



  #######################################################################################################################
  ################################################# Check Cores To Use ##################################################
  #######################################################################################################################
  resource_resolution <- .ctmaResolveCores(
    coresToUse, backend = backend, workflow = "ctmaEqual"
  )
  coresToUse <- resource_resolution$resolved
  if (identical(backend, "julia")) {
    julia_resources <- .ctmaInitJuliaResources(
      coresToUse, requested_estimation, backendArgs, resolved_backend_args,
      workflow = "ctmaEqual"
    )
    resolved_backend_args <- julia_resources$backend_args
  }



  #######################################################################################################################
  ############## Extracting parameters from fitted primary studies created with ctmaFit Function  #######################
  ############### and estimating modified model in which invariant (fixed) effects are set equal. #######################
  #######################################################################################################################

  start.time <- Sys.time(); start.time
  {
    n.latent <- input_model$n.latent; n.latent
    if (is.null(activeDirectory)) {
      activeDirectory <- ctmaInvariantFit$activeDirectory
      if (is.null(activeDirectory)) {
        activeDirectory <- ctmaInvariantFit$source_object$argumentList$activeDirectory
      }
    }
    n.studies <- if (julia_input) input_model$n.TIpred + 1L else unlist(ctmaInvariantFit$n.studies)
    statisticsList <- ctmaInvariantFit$statisticsList
    studyList <- ctmaInvariantFit$studyList
    if (julia_input || native_input) {
      if (is.null(studyList)) studyList <- ctmaInvariantFit$source_object$studyList
      parameterNames <- list(
        DRIFT = as.character(input_model$pars$param[drift_rows_all])
      )
    } else parameterNames <- ctmaInvariantFit$parameterNames
    driftNames <- parameterNames$DRIFT
    if(length(driftNames)!=length(drift_rows_all)) driftNames <- as.character(input_model$pars$param[drift_rows_all])
    missing_names <- is.na(driftNames) | !nzchar(driftNames)
    driftNames[missing_names] <- paste0("DRIFT_",input_model$pars$row[drift_rows_all][missing_names],"_",input_model$pars$col[drift_rows_all][missing_names])
    parameterNames$DRIFT <- driftNames
    targetNames <- invariant_names
    # CHD 30.11.2024
    randomIntercepts <- ctmaInvariantFit$argumentList$randomIntercepts
    if (julia_input && is.null(randomIntercepts)) {
      randomIntercepts <- ctmaInvariantFit$source_object$argumentList$randomIntercepts
    }
    if (is.null(randomIntercepts)) randomIntercepts <- FALSE
  }

  # copy previous model
  prevStanctModel <- input_model

  # Positions of the invariant DRIFT cells. The shared raw parameter is located
  # through the row match below; intermediate matrix positions are not used.
  targetDriftRow <- invariant_rows
  .ctmaEqualCheckTransforms(input_model, targetDriftRow)
  equalDriftPos <- match(targetDriftRow,drift_rows_all)

  # new model
  stanctModel <- prevStanctModel
  newDriftLabel <- paste(stanctModel$pars[targetDriftRow, "param"], collapse = "_eq_"); newDriftLabel
  stanctModel$pars[targetDriftRow, "param"] <- newDriftLabel

  # Equality changes the free-parameter layout. Matrix-row positions are not
  # raw-vector indices, especially when TI effects and fixed cells are present,
  # so a saved raw vector is never reused positionally. With
  # startValuesFromFit = TRUE the estimates are transferred by scientific key
  # once the constrained layout is known (see below); otherwise the engine draws
  # fresh starts.
  prevEst <- NULL
  startValuesFromFit <- .ctmaEqualFlagArgument(startValuesFromFit,
    "startValuesFromFit")
  if (!startValuesFromFit) message(
    "Equality refit: using fresh starting values for the constrained parameter layout.")


  prevData <- ctmaInvariantFit$data
  if (julia_input && is.null(prevData)) prevData <- ctmaInvariantFit$source_object$data

  priors <- FALSE
  if (!(is.null(CoTiMAStanctArgs$priors))) priors <- CoTiMAStanctArgs$priors else priors <- FALSE

  CoTiMAStanctArgs$optimcontrol$bootstrapUncertainty <- NULL

  # Nesting bounds the constrained fit from below: -2LL(constrained) cannot be
  # smaller than -2LL(free). Independent starts of the constrained model can
  # therefore differ only by stopping in different local optima, so every start
  # is run, the lowest -2LL is reported, and a large gap between starts is
  # flagged. The supplied -2LL provides the early stop (a refit that reaches the
  # unconstrained optimum cannot be improved) and detects the impossible
  # direction.
  input_minus2ll <- .ctmaEqualInputMinus2ll(ctmaInvariantFit)
  if (!identical(tolower(requested_estimation), "ml") || !is.finite(input_minus2ll)) {
    input_minus2ll <- NA_real_
    message("Equality refit: the supplied fit provides no comparable ML -2LL, so the multi-start comparison has no reference value.")
  }
  refitAttempts <- .ctmaEqualCountArgument(refitAttempts, "refitAttempts", 1L)
  if (!is.null(refitSeed)) {
    refitSeed <- .ctmaEqualCountArgument(refitSeed, "refitSeed", 0L)
    if (refitSeed > .Machine$integer.max) stop(
      "refitSeed exceeds the supported integer range.", call. = FALSE)
  }
  attempts_total <- refitAttempts
  # A warm start needs one refit to learn the constrained layout, so at least two
  # attempts are run when the supplied estimates are to be transferred.
  if (startValuesFromFit && attempts_total < 2L) {
    attempts_total <- 2L
    message("Equality refit: startValuesFromFit = TRUE requires two attempts (one to learn the constrained layout).")
  }
  refit_tol <- .ctmaEqualRefitTolerance(if (is.finite(input_minus2ll)) input_minus2ll else 0)

  # Each attempt runs under its own recorded seed, and the caller's random
  # stream is restored afterwards, so an accepted result can be recomputed from
  # the reported refitSeed.
  rng_had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  rng_old <- if (rng_had) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (rng_had) {
      assign(".Random.seed", rng_old, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  refitSeed <- if (is.null(refitSeed)) sample.int(.Machine$integer.max, 1L) else refitSeed
  set.seed(refitSeed)
  attempt_seeds <- sample.int(.Machine$integer.max, attempts_total)

  refit_attempts <- data.frame(
    attempt = seq_len(attempts_total),
    seed = as.integer(attempt_seeds),
    start = rep("engine", attempts_total),
    minus2ll = NA_real_,
    difference = NA_real_,
    relation = NA_character_,
    selected = FALSE,
    stringsAsFactors = FALSE
  )
  best_fit <- NULL
  best_summary <- NULL
  best_value <- Inf
  best_attempt <- NA_integer_
  warm_start <- NULL
  for (attempt in seq_len(attempts_total)) {
    set.seed(attempt_seeds[attempt])
    candidate <- .ctmaEqualRefitOnce(
      backend = backend,
      datalong = prevData,
      model = stanctModel,
      backend_args = resolved_backend_args,
      stan_args = CoTiMAStanctArgs,
      cores = coresToUse,
      digits = digits,
      estimation = requested_estimation,
      julia_input = julia_input,
      start_values = warm_start,
      priors = priors
    )
    # The constrained layout is only known from a fitted engine model, so the
    # first attempt runs from an engine start and later attempts reuse the
    # supplied estimates, transferred by scientific key.
    if (startValuesFromFit && attempt == 1L) {
      warm_start <- .ctmaEqualWarmStart(ctmaInvariantFit, candidate)
      message(
        "Equality refit: transferred ", length(warm_start),
        " start values from the supplied fit by parameter name."
      )
    } else if (!is.null(warm_start)) {
      refit_attempts$start[attempt] <- "supplied_fit"
    }
    candidate_summary <- .ctmaEqualFitSummary(candidate, digits)
    value <- .ctmaEqualRefitMinus2ll(candidate_summary)
    relation <- .ctmaEqualRefitRelation(value, input_minus2ll, refit_tol)
    refit_attempts$minus2ll[attempt] <- value
    refit_attempts$difference[attempt] <- value - input_minus2ll
    refit_attempts$relation[attempt] <- relation
    if (attempts_total > 1L) {
      message(
        "Equality refit attempt ", attempt, "/", attempts_total,
        " (seed ", attempt_seeds[attempt], "): -2LL = ",
        format(value, digits = 10),
        if (is.na(relation)) "." else paste0(" (", relation, ").")
      )
    }
    if (is.null(best_fit) || (is.finite(value) && value < best_value)) {
      best_fit <- candidate
      best_summary <- candidate_summary
      best_value <- value
      best_attempt <- attempt
    }
    if (identical(relation, "at_input_optimum")) break
  }
  if (is.null(best_fit)) stop(
    "ctmaEqual: no equality refit produced a usable -2 log likelihood.", call. = FALSE)
  # Report only the starts that were actually run.
  refit_attempts <- refit_attempts[seq_len(attempt), , drop = FALSE]
  refit_attempts$selected <- seq_len(nrow(refit_attempts)) == best_attempt
  if (identical(refit_attempts$relation[best_attempt], "better_than_input")) warning(
    "ctmaEqual: the equality refit fits better than the supplied fit (-2LL ",
    format(best_value, digits = 10), " vs ", format(input_minus2ll, digits = 10),
    "). A model constrained to equality cannot fit better than the model it ",
    "constrains, so either the supplied fit did not reach its own optimum or ",
    "the two fits are not nested (data, time scale or resampling).", call. = FALSE)
  refit_spread <- .ctmaEqualRefitSpread(refit_attempts$minus2ll)
  if (is.finite(refit_spread) && refit_spread > refit_tol) warning(
    "ctmaEqual: independent equality refits ended in different optima (spread ",
    format(refit_spread, digits = 6), " in -2LL over seeds ",
    paste(refit_attempts$seed, collapse = "/"), "). The lowest value is ",
    "reported. The surface is multimodal, so the reported test depends on the ",
    "starts tried; increase refitAttempts if the spread is large relative to ",
    "the difference being tested.", call. = FALSE)

  fitStanctModel <- best_fit

  if (identical(backend, "stan") && !(is.null(CoTiMAStanctArgs$resample))) {
    fitStanctModel <- ctmaStanResample(ctmaFittedModel=fitStanctModel) #, CoTiMAStanctArgs=CoTiMAStanctArgs)
    best_summary <- .ctmaEqualFitSummary(fitStanctModel, digits)
  }
  equalDriftStanctFit <- best_summary

  # Extract estimates & statistics
  # account for changes in ctsem 3.4.1
  if ("matrix" %in% colnames(equalDriftStanctFit$parmatrices)) ctsem341 <- TRUE else ctsem341 <- FALSE
  tmpMean <- grep("ean", colnames(equalDriftStanctFit$parmatrices)); tmpMean
  tmpSd <- tmpMean+1; tmpSd
  Tvalues <- equalDriftStanctFit$parmatrices[,tmpMean]/equalDriftStanctFit$parmatrices[,tmpSd]; Tvalues
  equalDrift_Coeff <- cbind(equalDriftStanctFit$parmatrices, Tvalues); equalDrift_Coeff
  equalDrift_Coeff[, tmpMean:(dim(equalDrift_Coeff)[2])] <- round(equalDrift_Coeff[, tmpMean:(dim(equalDrift_Coeff)[2])], digits); equalDrift_Coeff

  # re-label
  if (ctsem341) {
    tmp1 <- which(equalDrift_Coeff[, "matrix"] == "DRIFT")
    driftNamesTmp <- c(matrix(driftNames, n.latent, n.latent, byrow=TRUE)); driftNamesTmp
    rownames(equalDrift_Coeff) <- paste0(equalDrift_Coeff[, c("matrix")], "_",
                                         equalDrift_Coeff[, c("row")], "_",
                                         equalDrift_Coeff[, c("col")])
  } else {
    tmp1 <- which(rownames(equalDrift_Coeff) == "DRIFT"); tmp1
    driftNamesTmp <- c(matrix(driftNames, n.latent, n.latent, byrow=FALSE)); driftNamesTmp
  }

  driftNamesTmpBackup <- driftNamesTmp
  driftNamesTmp[equalDriftPos] <- paste0(driftNamesTmp[equalDriftPos], " (invariant & equal)"); driftNamesTmp
  if ( (randomIntercepts != "MANIFEST") & (randomIntercepts != "CINT") ) {
    # A shared equality parameter can be reported once for each affected
    # matrix cell. Keep data-frame row names unique while retaining the common
    # parameter label in the displayed text.
    rownames(equalDrift_Coeff)[tmp1] <- make.unique(driftNamesTmp, sep = "__cell")
  }

  if ( (randomIntercepts == "MANIFEST") | (randomIntercepts == "CINT") ) {
    tmp1 <- tmp2 <- grep("DRIFT_", rownames(equalDrift_Coeff)); tmp1
    allDriftNames <- rownames(equalDrift_Coeff)[tmp1]; allDriftNames
    tmp1 <- grep("dt", allDriftNames); tmp1
    allDriftNames2 <- allDriftNames[-tmp1]; allDriftNames2
    driftNamesTmp2 <- gsub(" \\(invariant & equal\\)", "", driftNamesTmp)
    driftNamesTmp2 <- gsub("V", "", driftNamesTmp2)
    driftNamesTmp2 <- gsub("to", "_", driftNamesTmp2)
    tmp1 <- c()
    for (z in 1:length(driftNamesTmp2)) tmp1 <- c(tmp1, grep(driftNamesTmp2[z], allDriftNames2))
    allDriftNames[tmp1] <- driftNamesTmp
    rownames(equalDrift_Coeff)[tmp2] <- allDriftNames
    rm(tmp1); rm(tmp2)
  }

  tmp2 <- grep("toV", rownames(equalDrift_Coeff)); tmp2
  rownames(equalDrift_Coeff)[tmp2] <- paste0("DRIFT ", rownames(equalDrift_Coeff)[tmp2]); equalDrift_Coeff


  #tmp1 <- which(rownames(equalDrift_Coeff) == "DRIFT"); tmp1
  #rownames(equalDrift_Coeff)[tmp1] <- "DRIFT " # space at the end for later extraction
  #tmp2 <- tmp1[equalDriftPos]; tmp2
  #tmp3 <- paste0(rownames(equalDrift_Coeff)[tmp2] , "(invariant & equal)"); tmp3
  ##tmp1 <- which(rownames(equalDrift_Coeff) %in% newDriftLabel); tmp1
  ##tmp2 <- paste0(rownames(equalDrift_Coeff)[tmp1] , " (invariant)"); tmp2
  ##rownames(equalDrift_Coeff)[tmp1] <- tmp2; equalDrift_Coeff
  #rownames(equalDrift_Coeff)[tmp2] <- tmp3; equalDrift_Coeff
  #
  equalDrift_Minus2LogLikelihood  <- -2*equalDriftStanctFit$loglik; equalDrift_Minus2LogLikelihood
  equalDrift_estimatedParameters  <- equalDriftStanctFit$npars; equalDrift_estimatedParameters
  equalDrift_df <- "deprecated"

  if (ctsem341) {
    rows <- which(equalDrift_Coeff[,"matrix"]=="DRIFT")
    cells <- (as.integer(equalDrift_Coeff[rows,"col"])-1L)*n.latent+
      as.integer(equalDrift_Coeff[rows,"row"])
    if(length(rows)!=n.latent^2 || anyDuplicated(cells)) stop(
      "Equality fit summary does not supply every DRIFT matrix cell.",call.=FALSE)
    model_Drift_Coef <- as.numeric(equalDrift_Coeff[rows[order(cells)],tmpMean])
    names(model_Drift_Coef) <- driftNames
  } else {
    model_Drift_Coef <- as.numeric(equalDrift_Coeff[which(rownames(equalDrift_Coeff)=="DRIFT"),tmpMean])
    names(model_Drift_Coef) <- driftNames
  }

  model_Diffusion_Coef <- equalDrift_Coeff[grep("DIFFUSIONcov", substr(rownames(equalDrift_Coeff), 1, 12)), tmpMean] ; model_Diffusion_Coef
  if (!(ctsem341)) model_Diffusion_Coef <- c(OpenMx::vech2full(model_Diffusion_Coef)); model_Diffusion_Coef
  names(model_Diffusion_Coef) <- paste0("diff_", driftNames); model_Diffusion_Coef

  if (ctsem341) {
    model_T0var_Coef <- equalDrift_Coeff[grep("T0cov", substr(rownames(equalDrift_Coeff), 1, 5)), tmpMean]; model_T0var_Coef
  } else {
    model_T0var_Coef <- equalDrift_Coeff[grep("T0VAR", substr(rownames(equalDrift_Coeff), 1, 5)), tmpMean]; model_T0var_Coef
    model_T0var_Coef <- c(OpenMx::vech2full(model_T0var_Coef)); model_T0var_Coef
  }
  names(model_T0var_Coef) <- paste0("T0VAR_", driftNames); model_T0var_Coef

  end.time <- Sys.time()
  time.taken <- end.time - start.time
  #st <- paste0("Computation started at: ", start.time); st
  #et <- paste0("Computation ended at: ", end.time); et
  #tt <- paste0("Computation lasted: ", round(time.taken, digits)); tt

  source_time_scale <- .ctmaEqualTimeScale(ctmaInvariantFit)

  # results is built again after test for equality
  results <- list(activeDirectory=activeDirectory,
                  backend=backend,
                  backendArgs=resolved_backend_args,
                  resource_resolution=resource_resolution,
                  plot.type=NULL, model.type="stanct",
                  #time=list(start.time=start.time, end.time=end.time, time.taken=time.taken),
                  coresToUse=coresToUse, n.studies=n.studies,
                  n.latent=n.latent,
                  studyList=studyList, studyFitList=fitStanctModel,
                  data=prevData, statisticsList=statisticsList,
                  modelResults=list(DRIFT=model_Drift_Coef, DRIFToriginal_time_scale=model_Drift_Coef*source_time_scale, DIFFUSION=model_Diffusion_Coef, T0VAR=model_T0var_Coef, CINT=NULL),
                  parameterNames=parameterNames,
                  CoTiMAStanctArgs=if (identical(backend, "stan")) CoTiMAStanctArgs else NULL,
                  argumentList=list(
                    backend=backend,
                    backendArgs=resolved_backend_args,
                    CoTiMAStanctArgs=if (identical(backend, "stan")) CoTiMAStanctArgs else NULL,
                    estimation=requested_estimation,
                    optimize=!identical(tolower(requested_estimation), "bayes"),
                    priors=identical(backend, "stan") && isTRUE(priors),
                    randomIntercepts=randomIntercepts,
                    coresToUse=coresToUse,
                    refitAttempts=refitAttempts,
                    refitSeed=refitSeed
                  ),
                  equalDrift=newDriftLabel,
                  refit_attempts=refit_attempts,
                  refit_diagnostics=list(reference=input_minus2ll,
                    refit_minus2ll=best_value,
                    difference=best_value-input_minus2ll,
                    spread=refit_spread, refitSeed=refitSeed),
                  summary=list(#model=paste(targetNames, collapse=" equal to "),
                    model=newDriftLabel,
                    estimates=equalDrift_Coeff,
                    minus2ll=equalDrift_Minus2LogLikelihood,
                    n.parameters = round(equalDrift_estimatedParameters, digits),
                    scaleTime=source_time_scale, scaledTime=source_time_scale))
  class(results) <- "CoTiMAFit"

  # model comparison
  comparison_input <- ctmaInvariantFit
  if (is.null(comparison_input$summary$model)) {
    comparison_input$summary$model <- paste(targetNames, collapse = " invariant")
  }
  # The estimation mode has already been checked and reported above.
  compFit <- suppressWarnings(ctmaCompFit(comparison_input, results))[[1]][-7]
  results$summary$ll_diff_test <- compFit

  invisible(results)

} ### END function definition


.ctmaEqualNativeModel <- function(object) {
  native <- .ctmaPooledJuliaNative(object)
  types <- native$model_spec$manifesttype
  if(length(types) && any(types!=0)) stop(
    "Native equality refits require the same native likelihood; ctmaEqual does not translate binary/ordinal manifest types (manifesttype != 0).",call.=FALSE)
  if(isFALSE(object$argumentList$optimize) || isTRUE(object$argumentList$priors)) stop(
    "Native-input equality refits currently require an ML fit without priors.",call.=FALSE)
  model <- object$ctModel
  if(is.null(model))model<-native$model_spec$model
  if(any(model$pars$indvarying_study %in% TRUE))stop(
    "Native study-random-effects equality refits are not supported by ctmaEqual.",call.=FALSE)
  model
}


.ctmaEqualTimeScale <- function(object) {
  value <- object$argumentList$scaleTime
  if(is.null(value))value<-object$summary$scaledTime
  if(is.null(value))value<-object$summary$scaleTime
  if(is.null(value))value<-1
  if(length(value)!=1L || !is.finite(value) || value<=0)stop("The input fit has an invalid time scale.",call.=FALSE)
  as.numeric(value)
}

# A shared raw parameter gives equality on the scientific scale only when
# every selected cell uses the same transformation.
.ctmaEqualCheckTransforms <- function(model, rows) {
  fields <- intersect(c("transform", "multiplier", "offset", "meanscale", "inneroffset"), names(model$pars))
  signatures <- vapply(rows, function(i) paste(vapply(fields, function(field) {
    value <- as.character(model$pars[[field]][i])
    if (is.na(value)) "<NA>" else gsub("[[:space:]]", "", value)
  }, character(1)), collapse = "|"), character(1))
  if (length(unique(signatures)) > 1L) stop(
    "ctmaEqual cannot equate invariant DRIFT effects with different transformations (for example, auto-effects and cross-effects). A shared raw parameter would not make the transformed effects equal. Supply a model in which only the intended, compatibly transformed effects are invariant; inspect its DRIFT TI-effect columns before retrying.",
    call. = FALSE)
  invisible(TRUE)
}

# One equality refit. Fresh engine starts are required because tying parameters
# changes the raw parameter layout (see ctmaEqual()).
.ctmaEqualRefitOnce <- function(backend, datalong, model, backend_args,
    stan_args, cores, digits, estimation, julia_input, start_values, priors) {
  if (identical(backend, "ctsemjulia")) {
    return(.ctmaInitCtsemJuliaStudyFit(
      datalong = datalong,
      model = model,
      same_initial_times = FALSE,
      backend_args = backend_args,
      priors = FALSE,
      cores = cores,
      verbose = 0,
      digits = digits,
      estimation = estimation,
      start_values = start_values
    ))
  }
  if (identical(backend, "julia")) {
    return(.ctmaInitJuliaStudyFit(
      datalong = datalong,
      model = model,
      same_initial_times = FALSE,
      stan_args = stan_args,
      backend_args = backend_args,
      estimation = estimation,
      start_values = if (julia_input) NULL else start_values,
      digits = digits
    ))
  }
  .ctmaCtFitCompat(
    inits=start_values,
    datalong = datalong,
    ctstanmodel = model,
    savesubjectmatrices=stan_args$savesubjectmatrices,
    stanmodeltext=stan_args$stanmodeltext,
    iter=stan_args$iter,
    intoverstates=stan_args$intoverstates,
    binomial=stan_args$binomial,
    fit=stan_args$fit,
    intoverpop=stan_args$intoverpop,
    stationary=stan_args$stationary,
    plot=stan_args$plot,
    #derrind=stan_args$derrind, # CHD deprecated, deleted Aug 2023
    optimize=stan_args$optimize,
    optimcontrol=stan_args$optimcontrol,
    nlcontrol=stan_args$nlcontrol,
    #nopriors=stan_args$nopriors,
    #nopriors=TRUE,
    #priors=stan_args$priors, # added Aug 2023
    priors=priors,
    chains=stan_args$chains,
    forcerecompile=stan_args$forcerecompile,
    savescores=stan_args$savescores,
    gendata=stan_args$gendata,
    control=stan_args$control,
    verbose=stan_args$verbose,
    cores=cores)
}

# -2 log likelihood of the supplied fit. Legacy CoTiMAFit objects and native
# pooled containers store it in different places; the print method is never
# parsed.
.ctmaEqualInputMinus2ll <- function(object) {
  value <- object$summary$minus2ll
  if (!length(value) && is.list(object$estimate)) value <- -2 * object$estimate$loglik
  if (!length(value) && is.list(object$optimization)) value <- -2 * object$optimization$loglik
  value <- as.numeric(unlist(value))
  if (length(value) != 1L || !is.finite(value)) return(NA_real_)
  value
}

# Summary of a refit, obtained the same way for every backend.
.ctmaEqualFitSummary <- function(fit, digits) {
  if (inherits(fit, "ctmaJuliaFit")) return(fit$ctsem_summary)
  if (!is.null(fit$resultsSummary)) return(fit$resultsSummary)
  summary(fit, digits = digits)
}

.ctmaEqualRefitMinus2ll <- function(summary_fit) {
  value <- summary_fit$minus2ll
  if (!length(value)) value <- -2 * summary_fit$loglik
  value <- as.numeric(unlist(value))
  if (length(value) != 1L || !is.finite(value)) return(NA_real_)
  value
}

# Tolerance for comparing -2LL values of nested models.
.ctmaEqualRefitTolerance <- function(input) 1e-6 * max(1, abs(input))

# Nesting gives -2LL(constrained) >= -2LL(free). "worse_than_input" is therefore
# expected (a real equality violation is exactly that), "at_input_optimum" means
# the constraint costs nothing and no start can improve on it, and
# "better_than_input" is the impossible direction. NA means undecidable.
.ctmaEqualRefitRelation <- function(refit, input,
    tol = .ctmaEqualRefitTolerance(input)) {
  if (!is.finite(refit) || !is.finite(input)) return(NA_character_)
  if (refit < input - tol) return("better_than_input")
  if (refit <= input + tol) return("at_input_optimum")
  "worse_than_input"
}

# A positive spread proves that the starts reached different local optima.
.ctmaEqualRefitSpread <- function(values) {
  values <- suppressWarnings(as.numeric(unlist(values)))
  values <- values[is.finite(values)]
  if (length(values) < 2L) return(NA_real_)
  max(values) - min(values)
}

.ctmaEqualCountArgument <- function(value, name, minimum) {
  if (length(value) != 1L || !is.numeric(value) || !is.finite(value) ||
      value != trunc(value) || trunc(value) < minimum) stop(
    name, " must be a single integer >= ", minimum, ".", call. = FALSE)
  as.integer(value)
}

.ctmaEqualFlagArgument <- function(value, name) {
  if (!is.logical(value) || length(value) != 1L || is.na(value)) stop(
    name, " must be TRUE or FALSE.", call. = FALSE)
  value
}
