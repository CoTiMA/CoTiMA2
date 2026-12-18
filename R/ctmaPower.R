#' ctmaPower
#'
#' @description Fits or loads an invariant continuous-time model, then computes plug-in Gaussian discrete-time regression power and required sample sizes across positive time lags. Verified unrestricted regressions use covariance calculations; supported restrictions use lavaan regression fits.
#'
#' @param ctmaInitFit object to which all single 'ctsem' fits of primary studies has been assigned to (i.e., what has been returned by \code{\link{ctmaInit}})
#' @param activeDirectory defines another active directory than the one used in \code{\link{ctmaInit}}
#' @param statisticalPower Distinct requested power probabilities strictly between zero and one; if empty, uses c(.9, .8).
#' @param failSafeN  sample size used to determine across which time intervals effects become non-significant
#' @param failSafeP  p-value used to determine across which time intervals effects become non-significant
#' @param timeRange Nonnegative start/end/positive-step triple. Only positive lags within the bounds are analysed; observed study lags inside those bounds are included.
#' @param useMBESS Use MBESS's legacy upper-tail probability with a two-sided critical value. The default uses the complete two-sided probability.
#' @param coresToUse number of cores. A positive value is the number of cores to use, a
#'   negative value is subtracted from the available cores (\code{-1} uses all but
#'   one). \code{"auto"} chooses the number automatically from the available
#'   cores (Slurm-aware, see \code{coresToUse} in \code{\link{ctmaFit}}) by a
#'   heuristic without test runs and prints the choice.
#' @param indVarying Allows continuous time intercepts to vary at the individual level (random effects model, accounts for unobserved heterogeneity)
#' @param silentOverwrite overwrite old files without asking
#' @param digits number of digits used for rounding (in outputs)
#' @param loadAllInvFit load the fit of fully constrained 'CoTiMA' model
#' @param saveAllInvFit save the fit of fully constrained 'CoTiMA' model
#' @param loadAllInvWOSingFit Load reduced lavaan fits with a filename prefix. Forces the lavaan route; cache covariance/model metadata must match. Legacy bare-fit caches must be regenerated.
#' @param saveAllInvWOSingFit Save reduced lavaan fits with a filename prefix. Forces the lavaan route; cache covariance/model metadata must match. Legacy bare-fit caches must be regenerated.
#' @param skipScaling Must be TRUE; rescaling must be performed explicitly before invariant fitting.
#' @param useSampleFraction Must be NULL; subset the input studies explicitly instead.
#' @param optimize TRUE requests optimization of the invariant CT model; FALSE requests posterior sampling with the selected backend. Power calculations use plug-in matrices in either case.
#' @param priors if FALSE, any priors are disabled – sometimes desirable for optimization
#' @param finishsamples number of samples to draw (either from hessian based covariance or posterior distribution) for final results computation (default = 1000).
#' @param iter number of iterations (defaul = 1000). Sometimes larger values could be required fom Bayesian estimation
#' @param chains number of chains to sample, during HMC or post-optimization importance sampling.
#' @param verbose integer from 0 to 2. Higher values print more information during model fit – for debugging
#' @param customPar logical. If set TRUE (default) leverages the first pass using priors and ensure that the drift diagonal cannot easily go too negative (helps since ctsem > 3.4)
#' @param scaleTime scale time (interval) - sometimes desirable to improve fitting
#' @param CoTiMAStanctArgs optional named list overriding Stan/ctsem fitting
#'   controls. Partial and nested lists are supported.
#' @param backend estimation backend used for internal invariant models:
#'   ctsem's native \code{"ctsemjulia"} (the default), \code{"stan"}, or
#'   CoTiMA2's experimental \code{"julia"}. The model is fitted by
#'   \code{\link{ctmaAllInvFit}}.
#' @param backendArgs named list of controls for the selected backend. Native
#'   defaults are shown by
#'   \code{ctmaBackendDefaults("ctsemjulia", "ML", "ctmaAllInvFit")};
#'   use \code{ctmaBackendDefaults("stan")} for the Stan controls.

#'
#' @importFrom crayon red blue
#' @importFrom parallel detectCores
#' @importFrom ctsem ctModel ctWideToLong ctDeintervalise
#' @importFrom OpenMx vech2full expm
#' @importFrom stats cov2cor pt qt na.omit median
#' @importFrom lavaan sem inspect
#' @importFrom MBESS ss.power.reg.coef
#' @importFrom rootSolve uniroot.all
#'
#' @examples \dontrun{
#' CoTiMAInitFit_D_BO$activeDirectory <- "/Users/tmp/" # adapt!
#' CoTiMAPower_D_BO <- ctmaPower(ctmaInitFit=CoTiMAInitFit_D_BO,
#'                               statisticalPower = c(.50, .80, .95),
#'                               finishsamples = 10000)
#' summary(CoTiMAPower_D_BO)
#' }
#'
#' @param powerMethod Regression calculation route. \code{"auto"} uses direct
#'   covariance calculations only for a verified unrestricted Gaussian regression;
#'   otherwise supported Gaussian restrictions use lavaan. \code{"covariance"}
#'   requires eligibility; \code{"lavaan"} explicitly requests regression fits.
#' @param regressionModel Optional lavaan syntax for the discrete-time Gaussian
#'   regression on variables \code{V1T0,...,VpT0,V1T1,...,VpT1}. NULL constructs
#'   a complete unrestricted regression. Fixed/omitted target slopes have NA power.
#'   Shared labels, equality constraints, latent measurement models and non-Gaussian
#'   indicators are outside the one-coefficient power approximation.
#' @details The fast default includes both tails of the noncentral-t test and
#'   finds the minimum integer N by bisection. \code{useMBESS=TRUE} retains MBESS's
#'   legacy upper-tail probability. Calculations concern plug-in discrete-time
#'   regression effects, not the power of the pooled CT drift test. Missing post-hoc
#'   powers remain NA. The legacy Opt. Lag row selects the first actual minimizing
#'   lag; all ties are returned separately. Console and summary notes identify
#'   whether covariance calculations or lavaan fits were used.
#'   The state projection requires directly observed variables, identity loadings
#'   and zero measurement error; recorded latent measurement/augmented-state
#'   models require simulation-based power analysis.
#'
#' @export ctmaPower
#'
#' @return A \code{"CoTiMAFit"} object containing the invariant model, matrix
#'   estimates, regression eligibility/details, calculation/interpretation notes,
#'   required sample sizes and post-hoc power tables. \code{power_method} records
#'   the route. The legacy \code{Opt. Lag} row selects the first tied minimum;
#'   \code{summary$estimates[["All optimal lags"]]} retains every tied lag.
#'   Infinite N denotes an unattainable target or a requirement beyond the
#'   exact-integer search range; unavailable powers remain NA.
#'   \code{studyFitList} holds the complete all-invariant \code{"CoTiMAFit"}
#'   object returned by \code{\link{ctmaAllInvFit}}, not the bare ctsem fit; the
#'   engine fit is its \code{studyFitList[[1]]}.
#'
#' @param ... Reserved. Unknown arguments are rejected with a migration hint where applicable.
ctmaPower <- function(
    ctmaInitFit=NULL,
    activeDirectory=NULL,
    statisticalPower=c(),
    failSafeN =NULL,
    failSafeP=NULL,
    timeRange=NULL,
    useMBESS=FALSE,
    coresToUse=1,
    digits=4,
    indVarying=FALSE,

    silentOverwrite=FALSE,
    loadAllInvFit=c(),
    saveAllInvFit=c(),
    loadAllInvWOSingFit=c(),
    saveAllInvWOSingFit=c(),
    skipScaling=TRUE,
    useSampleFraction=NULL,
    optimize=TRUE,
    priors=FALSE,
    finishsamples=NULL,
    iter=NULL,
    chains=NULL,
    verbose=NULL,
    customPar=FALSE,
    scaleTime=NULL,
    CoTiMAStanctArgs=NULL,
    backend=c("ctsemjulia", "stan", "julia"),
    backendArgs=list(),
    powerMethod=c("auto", "covariance", "lavaan"),
    regressionModel=NULL, ...) {
  .ctmaCheckRetiredArguments(match.call(expand.dots = FALSE), "ctmaPower")
  .ctmaVersionNote()
  .ctma_timer <- .ctmaRegisterExecutionTimer("ctmaPower")
  on.exit(.ctma_timer(), add=TRUE)
  .ctmaCheckCtsemJuliaRequest(backend, "ctmaPower", supported = TRUE)
  provided_backend_args <- backendArgs
  estimation <- if (isTRUE(optimize)) "ML" else "Bayes"
  resolution <- .ctmaResolveFitBackend(backend=backend, backendArgs=backendArgs,
    legacy_stan_args=CoTiMAStanctArgs, estimation=estimation, workflow="ctmaAllInvFit")
  backend <- resolution$backend
  backendArgs <- resolution$backend_args
  stan_args <- .ctmaResolvePowerStanArgs(
    overrides=if (backend=="stan") resolution$stan_args else NULL,
    scaleTime=scaleTime, optimize=optimize, priors=priors,
    finishsamples=finishsamples, chains=chains, iter=iter,
    verbose=verbose, verbose_was_supplied=!missing(verbose))
  scaleTime <- stan_args$scaleTime
  if (backend=="julia") {
    backendArgs <- .ctmaInitJuliaFinishsamples(finishsamples, provided_backend_args, backendArgs)
    if (!is.null(iter)) {
      if (estimation=="ML") backendArgs$maxiters <- as.integer(iter)
      else { backendArgs$warmup <- as.integer(iter %/% 2L); backendArgs$samples <- as.integer(iter-iter %/% 2L) }
    }
    if (!is.null(chains) && estimation=="Bayes") backendArgs$chains <- as.integer(chains)
  }
  resources <- .ctmaResolveCores(coresToUse, backend=backend, workflow="ctmaPower")
  coresToUse <- resources$resolved
  if (backend=="julia") backendArgs <- .ctmaInitJuliaResources(
    coresToUse, estimation, provided_backend_args, backendArgs, workflow="ctmaPower")$backend_args
  # 1. Validate the design and build the evaluated lag grid.
  design <- .ctmaPowerDesign(ctmaInitFit, timeRange, statisticalPower, failSafeN,
    failSafeP, activeDirectory, skipScaling, useSampleFraction, digits)
  powerMethod <- match.arg(powerMethod)
  if (!is.logical(useMBESS) || length(useMBESS)!=1L || is.na(useMBESS)) stop("useMBESS must be TRUE or FALSE.", call.=FALSE)
  if (!is.finite(scaleTime) || length(scaleTime)!=1L || scaleTime<=0) stop("scaleTime must be positive.", call.=FALSE)
  for (prefix in list(loadAllInvFit,saveAllInvFit,loadAllInvWOSingFit,saveAllInvWOSingFit))
    if (length(prefix)) .ctmaPowerPath(design$directory,prefix)
  # Reject known non-Gaussian indicators before a potentially expensive fit.
  .ctmaPowerGaussian(ctmaInitFit,list())

  # 2. Obtain the invariant fit. Data generation and backend fitting belong to
  # ctmaAllInvFit; ctmaPower no longer duplicates and discards that preparation.
  if (length(loadAllInvFit)) {
    .ctmaPowerMessage("Loading the cached invariant model.")
    pooled <- readRDS(.ctmaPowerPath(design$directory,loadAllInvFit))
  } else {
    .ctmaPowerMessage("Fitting the invariant model used for plug-in power calculations.")
    fit_args <- list(ctmaInitFit=ctmaInitFit,activeDirectory=file.path(design$directory,""),
      digits=digits,coresToUse=coresToUse,
      n.manifest=if (is.null(ctmaInitFit$n.manifest)) 0 else ctmaInitFit$n.manifest,
      indVarying=indVarying,scaleTime=scaleTime,optimize=optimize,priors=priors,
      finishsamples=finishsamples,iter=iter,chains=chains,verbose=stan_args$verbose,
      customPar=customPar)
    fit_args$backend <- backend
    fit_args$backendArgs <- if (backend=="stan") stan_args else backendArgs
    pooled <- do.call(ctmaAllInvFit,fit_args)
  }
  if (length(saveAllInvFit)) .ctmaPowerSave(pooled,
    .ctmaPowerPath(design$directory,saveAllInvFit),silentOverwrite)

  # 3. Extract matrices, choose the verified regression route, evaluate each
  # lag once, and calculate probabilities/sample sizes for all requested powers.
  analysis <- .ctmaPowerAnalyse(ctmaInitFit,pooled,design,useMBESS,powerMethod,
    regressionModel,loadAllInvWOSingFit,saveAllInvWOSingFit,silentOverwrite,digits)
  controls <- list(backend=backend,backendArgs=backendArgs,resource_resolution=resources,
    cores=coresToUse,coresToUse=coresToUse,CoTiMAStanctArgs=if (backend=="stan") stan_args else NULL,
    scaleTime=scaleTime,optimize=optimize,priors=priors,
    powerMethod=powerMethod,regressionModel=regressionModel,useMBESS=useMBESS,
    finishsamples=finishsamples,iter=iter,chains=chains)
  # 4. Assemble the established plotting/summary tables and structured diagnostics.
  invisible(.ctmaPowerResult(ctmaInitFit,pooled,design,analysis,controls,digits))
}
