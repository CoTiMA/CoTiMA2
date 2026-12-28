.ctmaShouldShowNoFitBanner <- function(fit, julia_fit_requested = FALSE) {
  identical(fit, FALSE) && !isTRUE(julia_fit_requested)
}

#' ctmaFit
#'
#' @description Fits a ctsem model with invariant drift effects across primary studies, possible multiple moderators (but all of them of the
#' the same type, either "cont" or "cat"), and possible cluster (e.g., countries where primary studies were conducted).
#'
#' \code{"quadrature"} explicitly refines an optimized native Laplace fit with random effects. It is not a posterior sampler. Support requires a compatible recent ctsem version.
#' @param pointEstimate Point estimator: auto uses optimized mode for ML/MAP where available; mean selects historical draw means and Mean/SD ratios; mode requires optimized values.
#' @param activeDirectory  defines another active directory than the one used in ctmaInitFit
#' @param allInvModel estimates a model with all parameters invariant (DRIFT, DIFFUSION, T0VAR) if set TRUE (defautl = FALSE)
#' @param binaries which manifest is a binary. Still experimental
#' @param catsToCompare when performing contrasts for categorical moderators, the categories (values, not positions) for which effects are set equal. The compared categories are recoded internally so that they become the most extreme values; the fit's \code{moderatorCoding} records that mapping, so \code{ctmaPlot()} and \code{ctmaTables()} still accept the original category values.
#' @param chains number of chains to sample, during HMC or post-optimization importance sampling.
#' @param cint default 'auto' (= 0). Are set free if random intercepts model with varying cints is requested (by indVarying='cint')
#' @param cluster  vector with cluster variables (e.g., countries). Has to be set up carfully. Will be included in \code{\link{ctmaPrep}} in later 'CoTiMA' versions.
#' @param coresToUse number of cores. A positive value is the number of cores to use, a
#'   negative value is subtracted from the available cores (\code{-1} uses all but
#'   one). \code{"auto"} lets CoTiMA2 choose. The available cores are taken from
#'   \code{parallelly::availableCores()}, which honours Slurm, cgroups and CPU
#'   affinity, and are capped by \code{SLURM_CPUS_PER_TASK} when it is set
#'   (\code{parallel::detectCores()} would report the whole node). For a Bayesian
#'   fit with \code{backend = "ctsemjulia"} (\code{optimize = FALSE}) short timed
#'   NUTS trials of the real model with the requested number of chains (10
#'   warm-up + 10 draws each, after one untimed compilation run) are run for the
#'   candidates chains, 2*chains, 4*chains, ... and all available cores, from the
#'   largest down, and the smallest count whose time is within 10 \% of the
#'   fastest trial is used for the actual fit. For maximum likelihood and the
#'   other backends a heuristic is used without trials, because a trial would
#'   cost about as much as the fit: one Julia thread per 32 subjects and chain
#'   (at least one per chain), or one R worker per chain or parallel task with
#'   Stan. The choice is printed and stored in \code{$coreSelection} (requested
#'   value, chosen and available cores, method, trial times). Trials can be tuned
#'   or switched off with \code{options(CoTiMA2.autoCores = list(...))}, entries
#'   \code{candidates}, \code{warmup}, \code{draws}, \code{seed},
#'   \code{tolerance}, \code{unitsPerThread}, \code{threadsPerChain} and
#'   \code{trialEnabled}.
#' @param CoTiMAStanctArgs legacy named list of Stan/ctsem controls. Retained
#'   for compatibility; use \code{backendArgs} in new code. Do not supply both.
#' @param ctmaInitFit object to which all single ctsem fits of primary studies has been assigned to (i.e., what has been returned by \code{\link{ctmaInit}})
#' @param customPar logical. If set TRUE leverages the first pass using priors and ensure that the drift diagonal cannot easily go too negative (helps since ctsem > 3.4)
#' @param digits Number of digits used for rounding (in outputs)
#' @param drift labels for drift effects. Have to be either of the type 'V1toV2' or '0' for effects to be excluded.
#' @param driftsToCompare when performing contrasts for categorical moderators, the (subset of) drift effects analyzed
#' @param equalDrift Constrains all listed effects to be equal (e.g., equalDrift = c("V1toV2", "V2toV1")). Note that this is not required for testing the assumption that two effects are equal in the population. Use the invariantDrift argument and then \code{\link{ctmaEqual}})
#' @param finishsamples number of samples to draw (either from hessian based covariance or posterior distribution) for final results computation (default = 1000).
#' @param fit TRUE (default) fits the requested model. FALSE returns the generated
#'   long-format data, the editable ctsem model in \code{ctModel}, and a
#'   copyable, executable R specification of that model in \code{ctModelText}.
#'   The model can then be modified and fitted using
#'   \code{\link[ctsem]{ctFit}}.
#' @param ind.mod.names vector of names for individual level (!) moderators used in output
#' @param ind.mod.number which in the vector of individual level (!) moderator values shall be used (e.g., 2 for a single moderator or 1:3 for 3 moderators simultaneously)
#' @param ind.mod.type 'cont' or 'cat' of the individual level (!) moderators (mixing them in a single model not yet possible)
#' @param indVarying allows continuous time intercepts to vary at the individual level (random intercepts model, accounts for unobserved heterogeneity). With the Julia backend, CINT and MANIFEST specifications are automatically represented by augmented phantom processes with one pooled random-intercept covariance matrix.
#' @param indVaryingT0 NULL (default) or TRUE retains the automatic initial-mean
#'   random-effect specification selected by indVarying. FALSE disables individual
#'   T0MEANS random effects while retaining manifest/CINT random effects and
#'   the within-person T0VAR specification. In particular, the supported
#'   stationary determined-diffusion manifest-RI model requires FALSE.
#' @param inits vector of start values
#' @param invariantDrift  drift labels for drift effects that are set invariant across primary studies. The legacy default is all; explicitly including DRIFT in studyVarying defaults to none. Explicit invariantDrift="all" conflicts with studyVarying="DRIFT".
#' An explicit partial selection enables study variation in the other drift
#' effects when studyVarying is omitted. If studyVarying is supplied explicitly,
#' it must include DRIFT for partial invariance; conflicting requests are rejected.
#' @param iter number of iterations (defaul = 1000). Sometimes larger values could be required fom Bayesian estimation
#' @param lambda R-type matrix with pattern of fixed (=1) or free (any string) loadings.
#' @param manifestMeans Scalar 0 fixes all manifest means; "auto" assigns free
#'   labels. A vector mixes labels and fixed values, e.g. c("mmV1", 0).
#'   Named lists for manifestMeans, cint and T0means must name every manifest
#'   or latent process, respectively. Numbers fix values and labels free them.
#'   Explicit fixed entries remain fixed with indVarying and randomIntercepts.
#'   A binary manifest offset differs from a dynamic CINT and can represent
#'   nonzero baseline log odds with centered initial latent means.
#' @param manifestVars define the error variances (default = 0) of the manifests with a single time point using R-type lower triangular matrix with nrow=n.manifest & ncol=n.manifest.
#' @param mod.names vector of names for moderators used in output
#' @param mod.number which in the vector of moderator values shall be used (e.g., 2 for a single moderator or 1:3 for 3 moderators simultaneously)
#' @param mod.type 'cont' or 'cat' (mixing them in a single model not yet possible)
#' @param moderatedDrift labels for drift effects that are moderated (default = all drift effects)
#' @param modsToCompare when performing contrasts for categorical moderators, the moderator numbers (position in mod.number) that is used
#' @param optimize TRUE (default) optimizes the model; FALSE requests Bayesian sampling from the selected backend. Priors and uncertainty controls determine ML/MAP and interval calculation.
#' @param referenceStudy Optional reference selection after study exclusions. NULL
#'   preserves input order. Case-insensitive N, T and NT select the largest sample
#'   size, number of scheduled waves and their product; ties retain the first
#'   candidate. A numeric or character original study ID selects that study.
#'   The chosen study moves last, the dummy-reference position; other order is
#'   preserved. With WEC this selects the omitted contrast, not a reference-study
#'   interpretation of the baseline. Raw inits cannot be reused after reordering.
#'   Experimental info maximizes minus log determinant of the cached drift-draw
#'   covariance divided by the number of drift cells. It currently requires
#'   native ctsemjulia unpenalized ML primary fits with converged optimization,
#'   no weak directions, unrepaired Hessian covariance and a nonsingular joint
#'   covariance for all drift cells (fixed drift cells are unsupported). It uses
#'   the common initialization time scale and generates no new fits or draws.
#'   Ineligible studies and scores are recorded in referenceSelection$candidates;
#'   no eligible study is an error. This precision heuristic is not guaranteed
#'   to improve convergence and is not an identification certificate.
#' @param primaryStudyList A preparation object defining the studies and their exact order by original study ID. Study fits, cached data and initialization metadata are matched together. Raw starting values must belong to this same model, study order and parameter layout.
#' @param priors With optimization, TRUE requests MAP for the stan and ctsemjulia backends.
#'   The bundled julia optimizer supports ML only and rejects TRUE when optimize=TRUE.
#'   With sampling, Bayesian priors are handled by the selected sampler. If FALSE, any priors are disabled – sometimes desirable for optimization
#' @param randomIntercepts (default = FALSE) Experimental. Overrides ctsem's default mode for modelling indVarying cints.
#' Study-specific random-intercept covariance models issue a design warning
#' for studies with at most two observed waves per person, without excluding
#' studies. A common covariance requested by indVarying (or an explicitly
#' pooled phantom covariance) is assessed jointly and does not receive this
#' separate-study warning.
#' @param sameInitialTimes Only important for raw data. If TRUE (default=FALSE), T0MEANS occurs for every subject at the same time, rather than just at the earliest observation.
#' @param scaleClus scale vector of cluster indicators - TRUE (default) yields avg. drift estimates, FALSE yields drift estimates of last cluster
#' @param scaleMod scale moderator variables - TRUE (default) recommended for continuous and categorical moderators, to separate withing and betwen efeccts. Continuous moderators are standardised over the person rows of the wide data, so a study with more persons contributes proportionally more to the centre and the spread: the standardisation is case-weighted (person-weighted), not study-weighted. The recorded \code{moderatorCoding} reports the centre and the spread actually used.
#' @param scaleTI scale TI predictors (default = FALSE). Does not change aggregated results anyway, just interpretation of effects for dummies representing primary studies.
#' @param scaleTime scale time (interval) - sometimes desirable to improve fitting
#' @param T0means Default 0 (assuming standardized variables). Can be assigned labels to estimate them freely.
#' @param T0var (default = 'auto')
#' @param transfMod more general option to change moderator values. A vector as long as number of moderators analyzed (e.g., c("mean(x)", "x - median(x)")). \code{scaleMod} is switched off when \code{transfMod} is used, so the transformed values enter the model as they are. The fit's \code{moderatorCoding} records the coding on that fitted scale (\code{center = 0}, \code{scale = 1}) and the mapping from the input values, so \code{ctmaPlot()} accepts either scale.
#' @param useSampleFraction to speed up debugging. Provided as fraction (e.g., 1/10).
#' @param verbose integer from 0 to 2. Higher values print more information during model fit – for debugging
#' @param WEC (default = FALSE) Use weighted effect coding for the study indicators. The drift matrix evaluated at zero study contrasts is the WEC-centred baseline drift matrix. With WECnt = FALSE, it uses sample-size weighting. Study contrasts are centred on the raw parameter scale before transformation to the drift scale; the transformed baseline generally differs from the weighted average of the study-specific drift matrices.
#' @param WECnt (default = TRUE) When weighted effect coding is used, use person--occasion weighting for the WEC-centred baseline drift matrix. Weights are based on retained person--occasion rows; with complete data they correspond to sample size times number of measurement occasions.
#' @param studyCoding Coding of the primary-study indicators. The default,
#'   \code{"dummy"}, uses one reference study. \code{"weighted"} uses
#'   sample-size weighted effect coding and defines the population coefficient
#'   as a weighted study average. This affects both Stan- and Julia-based fits.
#' @param studyVarying Parameter-matrix families allowed to vary between
#'   primary studies. The default is \code{c("CINT", "DIFFUSION", "T0VAR")}.
#'   Add \code{"DRIFT"} only when study-specific drift parameters are intended.
#' @param backend estimation backend. \code{"ctsemjulia"} is the default;
#'   \code{"julia"} prepares the same ctsem model and data and then calls the
#'   validated CoTiMA2 Julia ML or Bayesian engine. The default
#'   \code{"ctsemjulia"} instead uses ctsem's native Julia backend. Models
#'   without random effects use direct ML with \code{intoverpop = "auto"};
#'   hierarchical random effects use the requested native integration target.
#'   Set \code{backendArgs$intoverpop} to \code{"auto"} (default),
#'   \code{"none"} (joint), \code{"laplace"}, or \code{"augmented"}. This route
#'   requires the compatible ctsem API detected by CoTiMA2 at run time.
#' @param compute Optional execution plan from \code{ctmaCompute()}.
#' @param model A reusable model from \code{ctmaFitToModel()}, or an existing pooled model, supplied as a list with
#'   \code{data} (the pooled long-format data) and \code{ctModel} (the ctsem
#'   model specification). \code{argumentList} retains original settings such
#'   as stationarity and initial-time handling; \code{studyList} retains study
#'   metadata. See the example for constructing this list from an old fit.
#'   Used instead of \code{ctmaInitFit} with any backend. Construction arguments
#'   such as \code{indVarying}, \code{scaleTime}, and moderator selections must
#'   not also be supplied: the stored model and data already encode them.
#'   Stan and bundled Julia study effects automatically use \code{ctmaRePrep()}
#'   and \code{ctmaReFit()}; additional controls use \code{backendArgs$rePrep}
#'   and \code{backendArgs$reFit}. With \code{fit=FALSE}, preparation returns
#'   without estimation. Bundled Julia RE supports only independent,
#'   noncentered Bayesian effects and needs a compatible fitted ctsem object
#'   in \code{model$initialFit}. Existing standalone RE functions remain available.
#' @param backendArgs named backend-specific controls. With the explicitly selected Stan
#'   backend these replace \code{CoTiMAStanctArgs}; partial and nested lists are
#'   completed from \code{ctmaBackendDefaults("stan")}. With the Julia
#'   backend, defaults come from \code{ctmaBackendDefaults("julia", ...,
#'   "ctmaFit")}. For Julia, \code{optimize = TRUE} selects ML and
#'   \code{optimize = FALSE} selects Bayesian NUTS. A supplied \code{iter}
#'   becomes \code{maxiters} for ML and is split equally between warmup and
#'   retained draws for Bayesian estimation; explicit \code{chains} is passed
#'   to Bayesian estimation. Julia-specific controls in \code{backendArgs}
#'   remain the preferred way to configure the engine. For
#'   \code{backend = "ctsemjulia"}, select study-level random effects with
#'   \code{study_covariance="independent"} fixes between-study covariances
#'   to zero; the default \code{"full"} retains correlated study effects.
#'   This leaves the person-level covariance structure unchanged. Select
#'   \code{study_random_effects} (matrix names such as \code{"CINT"} or
#'   \code{"DRIFT"}) or exact raw \code{study_parameters}. Optional
#'   \code{subject_random_effects} and \code{subject_parameters} add
#'   subject-level effects; existing subject-level settings in the generated
#'   model are retained. Native ctsem optimizer controls are supplied as
#'   \code{backendArgs$optimcontrol}. With \code{optimize=FALSE}, native
#'   sampler controls are supplied as \code{backendArgs$sampleControl}; set
#'   \code{sampler="nuts"}, \code{"saem"}, \code{"map"}, or \code{"smc"}.
#'   Omit sampler and placement to use ctsem's automatic selection. The map
#'   sampler uses a learned transformation and is not MAP optimization.
#'   Common controls include
#'   \code{chains}, \code{warmup}, \code{draws}, \code{maxDraws},
#'   \code{processes}, and \code{seed}. NUTS additionally uses controls such as
#'   \code{target_accept}, \code{maxdepth}, \code{minESS}, and
#'   \code{rhatTarget}. SMC uses \code{particles} and \code{coreset}; do not
#'   supply \code{chains}, \code{warmup}, or \code{stepsize} for SMC.
#'   \code{ctmaBackendDefaults()} lists the common sampler controls only; the
#'   accepted set is larger, including \code{iter}, \code{maxdepth},
#'   \code{target_accept}, \code{maxdelta}, \code{init_scale},
#'   \code{adapt_metric}, \code{adapt_effects}, and \code{settleTol}. The
#'   complete list is reported when an unknown control is supplied, so a
#'   rejected name is never left unexplained.
#'   SAEM and map require joint random-effects sampling; SMC requires a
#'   marginal target. CoTiMA2 never changes the integration target merely
#'   because a sampler is selected.
#'   Calling \code{ctmaBackendDefaults()}
#'   without arguments returns native ctsem Julia defaults only. Use
#'   \code{ctmaBackendDefaults("ctsemjulia", "ML", "ctmaFit")} or replace
#'   \code{"ML"} by \code{"Bayes"} to inspect the
#'   native-backend interface. It explicitly returns
#'   \code{optimcontrol$uncertainty = "hessian"}, an explicit CoTiMA2 choice rather than ctsem's checked
#'   ML default and providing standard errors and intervals for ordinary ML
#'   fits. Fast development diagnostics can skip post-fit uncertainty with
#'   \code{backendArgs = list(optimcontrol = list(estonly = TRUE))}. By
#'   contrast, Stan does not use a
#'   separate \code{uncertainty} entry here: Bayesian uncertainty is based on
#'   posterior draws, and optimized fits use ctsem's Stan fitting machinery.
#'
#'   Supplying \code{chains} alone does not select NUTS in recent ctsem versions. Use \code{sampleControl=list(sampler="nuts", chains=4L)} when NUTS is intended. SMC chooses its own number of chains.
#' @importFrom  parallel detectCores
#' @importFrom  ctsem ctWideToLong ctDeintervalise ctModel ctFit ctCollapse
#' @importFrom  OpenMx vech2full expm
#' @importFrom  utils packageDescription str
#' @importFrom openxlsx addWorksheet writeData createWorkbook openXL saveWorkbook
#' @importFrom  stats cov2cor quantile sd
#'
#' @export ctmaFit
#'
#' @examples
#' \dontrun{
#' # Example 1. Fit a CoTiMA to all primary studies previously fitted one by one
#' # with the fits assigned to CoTiMAInitFit_6
#' CoTiMAFullFit_6 <- ctmaFit(ctmaInitFit=CoTiMAInitFit_6)
#' summary(CoTiMAFullFit_6)
#' }
#'
#' @examples
#' \dontrun{
#' # Example 2. Fit a CoTiMA with only 2 cross effects invariant (not the auto
#' # effects) to all primary studies previously fitted one by one with the fits
#' # assigned to CoTiMAInitFit_6
#' CoTiMAInitFit_6$activeDirectory <- "/Users/tmp/" # adapt!
#' CoTiMAFullInv23Fit_6 <- ctmaFit(ctmaInitFit=CoTiMAInitFit_6,
#'                         invariantDrift=c("V1toV2", "V2toV1"))
#' summary(CoTiMAFullInv23Fit_6)
#' }
#'
#' @examples
#' \dontrun{
#' # Example 3. Fit a moderated CoTiMA
#' CoTiMAInitFit_6$activeDirectory <- "/Users/tmp/" # adapt!
#' CoTiMAMod1onFullFit_6 <- ctmaFit(ctmaInitFit=CoTiMAInitFit_6,
#'                                  mod.number=1, mod.type="cont",
#'                                  mod.names=c("Control"))
#' summary(CoTiMAMod1onFullFit_6)
#' }
#'
#' @return ctmaFit returns a list containing somearguments supplied, the fitted model, different elements summarizing the main results,
#' model type, and the type of plot that could be performed with the returned object. The arguments in the returned object are activeDirectory,
#' coresToUse, moderator names (mod.names), and moderator type (mod.type). Further arguments, which are just copied from the init-fit object
#' supplied, are, n.latent, studyList, parameterNames, and statisticsList. The fitted model is found in studyFitList, which holds the single
#' pooled ctsem fit itself (a ctStanFit for the Stan backend, a ctJuliaFit for the native ctsemjulia backend) rather than a list of fits.
#' This differs from ctmaInit(), where studyFitList is a list with one element per primary study. Note that n.studies is 1 although studyList
#' still describes all primary studies, and that the example objects shipped with the package carry studyFitList = NULL. Further
#' results returned are n.studies = 1 (required for proper plotting), data (synthesised pseudo raw data), and a list with modelResults (i.e.,
#' DRIFT=model_Drift_Coef, DIFFUSION=model_Diffusion_Coef, T0VAR=model_T0var_Coef, CINT=model_Cint_Coef, MOD=modTI_Coeff,  and
#' CLUS=clusTI_Coeff). Possible invariance constraints are included in invariantDrift. The number of moderators simultaneously analyzed are
#' included in ' n.moderators. The most important new results are returned as the list element "summary", which is printed if the summary
#' function is applied to the returned object. The summary list element comprises "estimates" (the aggregated effects), possible
#' randomEffects (not yet fully working),  the minus2ll value and its n.parameters, the opt.lag sensu Dormann & Griffin (2015) and the
#' max.effects that occur at the opt.lag, clus.effects and mod.effects, and possible warning messages (message). Plot type is
#' plot.type=c("drift") and model.type="ct" ("omx" was deprecated, "stanct" was used until ctsem version 3.10.2).
#' With \code{fit=FALSE}, \code{ctModelText} contains executable R code that
#' reconstructs the returned \code{ctModel}, including its exact parameter
#' table, binary/ordinal manifest types, individual-variation settings, study
#' indicators, and TI predictor effects. Evaluate it with
#' \code{eval(parse(text = x$ctModelText))} or copy it into an R script.
#'
#' @param stationary Logical, default FALSE. Start the latent within-person
#'   process in its stationary distribution. This forwards ctsem's stationary
#'   initialization option; it does not fix observed or within-person variances
#'   to one. In CoTiMA2 use the native \code{backend="ctsemjulia"} or a
#'   compatible Stan ctsem version; the bundled Julia backend is not supported.
#'   If omitted, an explicitly supplied legacy/backend stationary setting is
#'   retained. Conflicting explicit settings are errors.
#' @param stationaryVariance Optional fixed positive stationary process variance.
#'   Currently supports one Gaussian latent process with zero intercepts and no
#'   person-level random effects, using backend='ctsemjulia', stationary=TRUE,
#'   determinedDiffusions=TRUE. Set to 1 for a unit-variance
#'   process. Study-specific DRIFT is supported; diffusion is derived as
#'   Q=-2*DRIFT*stationaryVariance. This is distinct from the default estimated
#'   stationary covariance. Do not select separate DIFFUSION/T0VAR study effects.
#' @param determinedDiffusions Logical, default FALSE. Experimental ML/Bayesian
#'   stable parameterization deriving diffusion covariance as
#'   \eqn{Q=-(A\Sigma+\Sigma A^T)} from drift and an estimated stationary
#'   within-person covariance. Currently requires \code{stationary=TRUE},
#'   one or two unrestricted
#'   Gaussian latent processes. Native study random DRIFT effects are supported.
#'   Native ctsemjulia additionally supports common drift and fully study-specific
#'   covariance using saturated dummy or weighted study contrasts. All free
#'   diffusion coordinates must vary across all study contrasts. The contrasts
#'   are transferred to stationary covariance coordinates, preserving the model
#'   parameter count but changing raw TI coefficient meanings. General process
#'   moderators, fixed study-contrast drift and partial covariance restrictions remain
#'   unsupported and are rejected explicitly.
#'   Random manifest intercepts are allowed with \code{indVaryingT0=FALSE}.
#'   Their native z covariance construction and correlation safeguards are
#'   preserved; unsupported legacy covariance constructions are rejected.
#'   Fixed/equal/custom process constraints, phantom factors, old raw inits,
#'   and prior equivalence to unrestricted diffusion coordinates are not supported. The free
#'   parameter count is not reduced merely by changing parameterization.
#'   The original drift parameters and their exact transforms are retained,
#'   including the usual negative-diagonal constraints. Covariance coordinates
#'   describe total stationary within-person variance and admissible shape.
#'   Under identical stationarity assumptions this preserves the model domain;
#'   numerical optimization can nevertheless reach different solutions.
#'   For pooled common processes, use \code{allInvModel=TRUE} or, in
#'   CoTiMA2, explicitly choose compatible \code{studyVarying}. Unsupported
#'   restrictions are rejected instead of being silently dropped.
#'   Published ctsem 3.11.1 disables its stationary switch. For the supported
#'   determined model with CINT fixed to zero, an exact compatibility path
#'   explicitly sets the estimated initial covariance and zero mean instead.
#'   Binary/ordinal measurements, random CINT and person-level process random effects
#'   are not yet supported by the determined option.
#'
#'   Bayesian sampling is supported by \code{backend="ctsemjulia"} with \code{optimize=FALSE, priors=TRUE}. Native ctsem priors apply directly to raw drift, log stationary variance/shape and study-contrast coordinates. They are not the transformed priors of an unrestricted DIFFUSION model; no additional Jacobian is added. Native study-level random DRIFT effects are mapped to the shared auxiliary coordinates; derived DIFFUSION/T0VAR cannot have independent random effects. Joint NUTS is requested with \code{backendArgs=list(intoverpop="none", sampleControl=list(sampler="nuts"))}.
#' @param ... Reserved. Unknown arguments are rejected with a migration hint where applicable.
#' @examples
#' \dontrun{
#' # f is an existing pooled fit returned by ctmaFit().
#' # Reuse its data, model, settings, and study metadata:
#' base_model <- list(
#'   data = f$data,
#'   ctModel = f$studyFitList$ctstanmodelbase,
#'   argumentList = f$argumentList,
#'   studyList = f$studyList
#' )
#'
#' # Prepare a Bayesian model with four independent study-level drift effects.
#' # Person-level variation already specified in f is retained.
#' re_args <- list(
#'   study_random_effects = "DRIFT",
#'   study_covariance = "independent",
#'   study_dummy_ti = base_model$ctModel$TIpredNames[
#'     seq_len(length(f$studyList) - 1L)]
#' )
#' check <- ctmaFit(
#'   model = base_model, backend = "stan",
#'   optimize = FALSE, priors = TRUE,
#'   backendArgs = re_args, fit = FALSE
#' )
#' # Fit directly, with preparation handled internally:
#' result <- ctmaFit(
#'   model = base_model, backend = "stan",
#'   optimize = FALSE, priors = TRUE, chains = 4, iter = 2000,
#'   backendArgs = re_args
#' )
#'
#' # Native ctsem Julia uses the same model and selections:
#' re_args$intoverpop <- "none"
#' re_args$sampleControl <- list(sampler = "nuts", seed = 1234)
#' result_native <- ctmaFit(
#'   model = base_model, backend = "ctsemjulia",
#'   optimize = FALSE, priors = TRUE, chains = 4, iter = 2000,
#'   backendArgs = re_args
#' )
#' # Bundled Julia is a different engine: independent/noncentered Bayes only.
#' # It additionally needs base_model$initialFit = a compatible fitted ctsem
#' # pooled object. Do not pass native sampleControl/intoverpop to that engine.
#' }
ctmaFit <- function(

    activeDirectory=NULL,
    allInvModel=FALSE,
    binaries=NULL,
    catsToCompare=NULL,
    chains=NULL,
    cint=0,
    cluster=NULL,
    coresToUse=c(2),
    CoTiMAStanctArgs=NULL,
    ctmaInitFit=NULL,
    customPar=FALSE,
    digits=4,
    drift=NULL,
    driftsToCompare=NULL,
    equalDrift=NULL,

    finishsamples=NULL,
    fit=TRUE,
    ind.mod.names=NULL,
    ind.mod.number=NULL,
    ind.mod.type="cont",
    indVarying=FALSE,
    indVaryingT0=NULL,
    inits=NULL,
    invariantDrift=NULL,
    iter=NULL,
    lambda=NULL,
    manifestMeans=0,
    manifestVars=0,
    mod.names=NULL,
    mod.number=NULL,
    mod.type="cont",
    moderatedDrift=NULL,
    modsToCompare=NULL,
    #nopriors=TRUE,
    optimize=TRUE,
    primaryStudyList=NULL,
    priors=FALSE,
    randomIntercepts=FALSE,
    sameInitialTimes=FALSE,
    scaleClus=TRUE,
    scaleMod=TRUE,
    scaleTI=FALSE,
    scaleTime=NULL,
    T0means=0,
    T0var='auto',
    transfMod=NULL,
    useSampleFraction=NULL,
    verbose=0,
    WEC=FALSE,
    WECnt=TRUE,
    studyCoding=c("dummy", "weighted"),
    studyVarying=c("CINT", "DIFFUSION", "T0VAR"),
    backend=c("ctsemjulia", "stan", "julia"),
    backendArgs=list(),
    stationary=FALSE,
    determinedDiffusions=FALSE,
    stationaryVariance=NULL,
    compute=NULL, model=NULL, pointEstimate="auto", referenceStudy=NULL, ...)
{  # begin function definition (until end of file)
  if (!is.null(model) && missing(pointEstimate) && !is.null(model$argumentList$pointEstimate))
    pointEstimate <- model$argumentList$pointEstimate
  pointEstimate <- .ctmaPointChoice(pointEstimate)
  .ctmaCheckRetiredArguments(match.call(expand.dots = FALSE), "ctmaFit")
  if (inherits(model, "CoTiMAModel")) return(.ctmaRunConvertedModel(
    model, match.call(expand.dots = TRUE), parent.frame(), "fit"))
  if (!is.null(model) && !is.null(referenceStudy)) stop("referenceStudy requires a ctmaInitFit or a converted data workflow; it cannot reorder an existing pooled model.",call.=FALSE)
  if (!is.null(model)) return(.ctmaFitExistingModel(
    model, match.call(expand.dots = FALSE), backend, backendArgs,
    optimize, priors, fit, coresToUse, chains, iter, inits, verbose, pointEstimate))
  re_backend_args <- NULL
  re_selectors <- c("study_random_effects", "study_parameters", "reDRIFT", "reDIFFUSION", "reT0VAR")
  if (!identical(tolower(backend[1L]), "ctsemjulia") &&
      is.list(backendArgs) && any(vapply(backendArgs[intersect(names(backendArgs),re_selectors)],
        function(x) length(x) > 0L && any(as.character(x) %in% c("TRUE","1") |
          !as.character(x) %in% c("FALSE","0","")), logical(1)))) {
    re_backend_args <- backendArgs
    # These controls are consumed by the hierarchical adapter after construction.
    backendArgs <- list()
    if (!is.null(re_backend_args$stationary)) backendArgs$stationary <- re_backend_args$stationary
    if (!is.null(compute)) stop("Study-RE fitting on this backend does not support compute plans.",call.=FALSE)
  }
  .ctma_job <- .ctmaComputeEntry(compute, "ctmaFit", match.call(), parent.frame(), backend)
  if (!is.null(.ctma_job)) return(.ctma_job)
  backendArgs <- .ctmaComputeBind(compute, backend, backendArgs, "ctmaFit")
  if (!is.null(backendArgs) && !is.list(backendArgs)) stop(
    "backendArgs must be a fully named list.",call.=FALSE)
  .ctma_stationary <- .ctmaStationaryOptions(
    stationary, determinedDiffusions, missing(stationary),
    backend_stationary = if (!is.null(backendArgs$stationary)) backendArgs$stationary else
      CoTiMAStanctArgs$stationary,
    backend = tolower(backend[1L]), optimize = optimize,
    priors = if (!is.null(backendArgs$priors)) backendArgs$priors else priors,
    inits = if (!is.null(inits)) inits else backendArgs$inits,
    stationaryVariance = stationaryVariance )
  stationary <- .ctma_stationary$stationary
  determinedDiffusions <- .ctma_stationary$determinedDiffusions

  .ctmaVersionNote()
  .ctma_timer <- .ctmaRegisterExecutionTimer("ctmaFit")
  on.exit(.ctma_timer(), add = TRUE)
  .ctma_restore_threads <- .ctmaLimitThreadEnvironment()
  on.exit(.ctma_restore_threads(), add = TRUE)

  cotima_call <- match.call()
  moderatorCoding <- NULL
  if (is.null(WEC)) WEC <- FALSE
  study_coding_resolution <- .ctma_resolve_study_coding(
    studyCoding = studyCoding,
    studyVarying = studyVarying,
    WEC = WEC
  )
  studyCoding <- study_coding_resolution$coding
  study_varying_was_missing <- missing(studyVarying)
  studyVarying <- study_coding_resolution$varying
  # An explicit DRIFT family requests study variation unless a non-conflicting
  # partial invariance restriction was supplied. Do not silently fit a common drift.
  if ("DRIFT" %in% studyVarying) {
    if (is.null(invariantDrift)) invariantDrift <- "none"
    else if (identical(tolower(as.character(invariantDrift)[1L]), "all"))
      stop("studyVarying includes DRIFT but invariantDrift='all'. Use invariantDrift='none' or remove DRIFT from studyVarying.", call. = FALSE)
  }
  studyVarying <- .ctma_resolve_invariant_drift_families(
    invariantDrift, studyVarying, study_varying_was_missing
  )
  requested_fit <- if (is.null(fit)) TRUE else isTRUE(as.logical(fit)[1L])
  .ctmaCheckBundledPriorRequest(backend, optimize, priors)

  requested_estimation <- if (isTRUE(as.logical(optimize)[1L])) {
    "ML"
  } else "Bayes"
  backend_resolution <- .ctmaResolveFitBackend(
    backend = backend,
    backendArgs = backendArgs,
    legacy_stan_args = CoTiMAStanctArgs,
    estimation = requested_estimation
  )
  backend <- backend_resolution$backend
  CoTiMAStanctArgs <- backend_resolution$stan_args
  resolved_backend_args <- backend_resolution$backend_args
  if (identical(backend, "ctsemjulia")) resolved_backend_args$stationary <- stationary
  if (!is.null(CoTiMAStanctArgs)) CoTiMAStanctArgs$stationary <- stationary
  if (identical(backend, "ctsemjulia") &&
      identical(requested_estimation, "Bayes")) {
    if (!is.null(chains) &&
        is.null(backendArgs$sampleControl$chains)) {
      resolved_backend_args$sampleControl$chains <- as.integer(chains)[1L]
    }
    if (!is.null(iter)) {
      if (is.null(backendArgs$sampleControl$warmup)) {
        resolved_backend_args$sampleControl$warmup <-
          as.integer(iter %/% 2L)
      }
      if (is.null(backendArgs$sampleControl$draws)) {
        resolved_backend_args$sampleControl$draws <-
          as.integer(iter - iter %/% 2L)
      }
    }
  }
  julia_fit_requested <- identical(backend, "julia") && requested_fit
  ctsemjulia_fit_requested <- identical(backend, "ctsemjulia") && requested_fit
  backend_fit_requested <- julia_fit_requested || ctsemjulia_fit_requested || !is.null(re_backend_args)
  if (backend_fit_requested) fit <- FALSE

  catchWarnings <- FALSE
  if (catchWarnings) { # function definition to handle possible errors and warnings during fitting
    run_ctStanFit_logged <- function(expr) {
      flag_warn_hessinv <- FALSE
      warn_msgs <- character(0)

      out <- tryCatch(
        withCallingHandlers(
          expr,
          warning = function(w) {
            msg <- conditionMessage(w)
            warn_msgs <<- c(warn_msgs, msg)

            if (grepl("Hessian inversion failed", msg, fixed = TRUE)) {
              flag_warn_hessinv <<- TRUE
            }

            #invokeRestart("muffleWarning")  # optional: Konsole sauber halten
          }
        ),
        error = function(e) {
          # Error sauber zurückgeben statt Abbruch
          err_msg <- conditionMessage(e)

          # optional: "inits = c(...)" aus dem Text ziehen (wenn ctsem das ausgibt)
          inits_txt <- NA_character_
          m <- regexpr("inits\\s*=\\s*c\\([^\\)]*\\)", err_msg)
          if (m[1] != -1) inits_txt <- regmatches(err_msg, m)

          return(list(
            ok = FALSE,
            fit = NULL,
            warn_hessinv = flag_warn_hessinv,
            warnings = warn_msgs,
            error = err_msg,
            inits_suggestion = inits_txt
          ))
        }
      )

      # Wenn kein Error: out ist der Fit
      if (!is.list(out) || isTRUE(inherits(out, "ctFit"))) {
        return(list(
          ok = TRUE,
          fit = out,
          warn_hessinv = flag_warn_hessinv,
          warnings = warn_msgs,
          error = NA_character_,
          inits_suggestion = NA_character_
        ))
      }

      # Wenn error-handler schon list() geliefert hat:
      out
    }
  }

  {
    ctmaInitFitName <- deparse(substitute(ctmaInitFit)); ctmaInitFitName

    if (utils::packageDescription("ctsem")$Version > "3.10.2") type <- "ct" else type <- "stanct"

    if (is.null(scaleTime)) scaleTime <- 1

    { # adaptations to account for new arguments introduces
      if (is.null(T0var)) T0var <- 'auto'
      if (is.null(cint)) cint <- 0
      if (is.null(fit)) fit <- TRUE
      if (is.null(WEC)) WEC <- FALSE
      CoTiMAStanctArgs <- .ctmaResolveFitStanArgs(
        overrides = CoTiMAStanctArgs,
        optimize = optimize,
        priors = priors,
        finishsamples = finishsamples,
        chains = chains,
        iter = iter,
        verbose = verbose,
        verbose_was_supplied = !missing(verbose)
      )
      if (identical(backend, "stan")) {
        resolved_backend_args <- CoTiMAStanctArgs
      }
    }

    {
      if (  (indVarying == "Cint") | (indVarying == "cint")) indVarying <- "CINT"
      if ( (indVarying == "Manifest") | (indVarying == "manifest")) indVarying <- "MANIFEST"
      if (indVarying == TRUE) indVarying <- "MANIFEST"
      indVaryingSettings <- indVarying
      #
      if ( (randomIntercepts == 'cint')  | (randomIntercepts == 'Cint')) randomIntercepts <- "CINT"
      if ( (randomIntercepts == "Manifest") | (randomIntercepts == "manifest") ) randomIntercepts <- "MANIFEST"
      if (randomIntercepts == TRUE)  randomIntercepts <- "MANIFEST"
      randomInterceptsSettings <- randomIntercepts
      if (randomIntercepts == "MANIFEST") {
        indVarying <- FALSE
      }

      err <- FALSE
      if ( (!(randomIntercepts %in% c("MANIFEST", "CINT", FALSE))) |
           (!(indVarying %in% c("MANIFEST", "CINT", FALSE))) ) {
        err <- TRUE
      }
      if (err){

        ErrorMsg <- "\n The arguments \"indVarying\" and \"randomIntercepts\" have to be TRUE or FALSE or \"MANIFEST\" or \"CINT\". "
        stop(ErrorMsg)
      }

      pooled_intercepts <- .ctma_julia_pooled_intercepts(
        indVarying = indVarying,
        randomIntercepts = randomIntercepts,
        backend = backend
      )
      indVarying <- pooled_intercepts$indVarying
      randomIntercepts <- pooled_intercepts$randomIntercepts
      pooledRandomIntercepts <- pooled_intercepts$pooled
      # Capture the model specification before randomIntercepts is reused for
      # estimated covariance summaries during Stan postprocessing.
      randomInterceptStructure <- if (isTRUE(pooledRandomIntercepts)) "pooled" else if (
        randomIntercepts %in% c("CINT", "MANIFEST")
      ) "study-specific" else "none"
    }

    # adapt display of information during model fit
    if (is.null(verbose) & (optimize == FALSE) )  {verbose <- 0} else {verbose <- CoTiMAStanctArgs$verbose}
    if (!is.null(verbose)) CoTiMAStanctArgs$verbose <- verbose

    # check if fit object is specified
    if (is.null(ctmaInitFit)){

      ErrorMsg <- "\nA fitted CoTiMA object has to be supplied to plot something. \nGood luck for the next try!"
      stop(ErrorMsg)
    }

    if (identical(studyCoding, "weighted")) scaleTI <- FALSE

    if (!(is.null(invariantDrift))) { # added 12.7.2023
      if ( ((invariantDrift[1] == "none") | (invariantDrift[1] == "None") | (invariantDrift[1] == "NONE"))  & (scaleTI == TRUE) ) {

        Msg <- "The argument invariantDrift=\'none\' was used. I assume you want to mimic ctmaInit with all drift effects varying across primary studis.
    Therefore, I set the argument scaleTI=FALSE."
        message(Msg)
        scaleTI <- FALSE
      }
    }

    { # check of catsToCompare or catsToCompare is used only with mod.type = "cat"
      if ( ((!(is.null(modsToCompare))) & (mod.type != "cat")) |
           ((!(is.null(catsToCompare))) & (mod.type != "cat")) ) {

        ErrorMsg <- "The arguments modsToCompare or catsToCompare are only allowed for mod.typ=\"cat\" "
        stop(ErrorMsg)
      }
    }
    if ( (!(is.null(catsToCompare))) & (is.null(modsToCompare)) ) modsToCompare <- 1


    { # check if scaleMod is not used in combination with transfMod
      if ( (scaleMod==TRUE) & (!(is.null(transfMod))) ) {
        Msg <- "The arguments scaleMod (default = TRUE) and transfMod cannot be used in combination. ScaleMod was set to FALSE."
        scaleMod <- FALSE
        message(Msg)
      }
    }

  }



  #######################################################################################################################
  ####### Copy/Change INIT File based on information delivered by different PREP files (e.g., moderator studies ) #######
  #######################################################################################################################

  # Preserve the requested study order as well as membership. In particular,
  # optimizer raw TI starts must not be applied to the original unshuffled order.
  if (!is.null(primaryStudyList)) {
    ctmaInitFit <- .ctmaFitStudyOrder(ctmaInitFit, .ctmaPrepSelectionIDs(primaryStudyList))
  }

  if (!is.null(referenceStudy) && !is.null(primaryStudyList))
    ctmaInitFit$primaryStudyList <- primaryStudyList
  reference_selection <- .ctmaSelectReference(ctmaInitFit, referenceStudy,
    inits = if (!is.null(inits)) inits else if (!is.null(backendArgs$inits)) backendArgs$inits else if (!is.null(re_backend_args$inits)) re_backend_args$inits else CoTiMAStanctArgs$inits,
    weighted = identical(studyCoding, "weighted"))
  ctmaInitFit <- reference_selection$init
  if (!is.null(reference_selection$selection)) {
    if (!is.null(primaryStudyList)) primaryStudyList <- ctmaInitFit$primaryStudyList
    if (!is.null(cluster)) {
      selection <- reference_selection$selection
      if (length(cluster) != length(selection$originalOrder)) stop(
        "cluster must match the retained study order before reference selection.",call.=FALSE)
      cluster <- cluster[match(selection$studyOrder,selection$originalOrder)]
    }
  }

  #######################################################################################################################
  ################################################# Check Cores To Use ##################################################
  #######################################################################################################################

  {
    resource_resolution <- .ctmaResolveCores(
      coresToUse, backend = backend, workflow = "ctmaFit",
      # a native fit announces its "auto" choice right before fitting
      announce = !(ctsemjulia_fit_requested && .ctmaIsAutoCores(coresToUse)),
      estimation = requested_estimation,
      chains = if (!is.null(resolved_backend_args$sampleControl$chains))
        resolved_backend_args$sampleControl$chains else chains
    )
    coresToUse <- resource_resolution$resolved
    if (identical(backend, "julia")) {
      julia_resources <- .ctmaInitJuliaResources(
        cores = coresToUse,
        estimation = requested_estimation,
        backendArgs = backendArgs,
        resolved_backend_args = resolved_backend_args,
        workflow = "ctmaFit"
      )
      resolved_backend_args <- julia_resources$backend_args
    }
  }

  #######################################################################################################################
  ############# Extracting Parameters from Fitted Primary Studies created with ctmaInit Function  #####################
  #######################################################################################################################

  {
    #start.time <- Sys.time(); start.time

    {
      if (is.null(ctmaInitFit$n.latent)) {
        n.latent <- length(ctmaInitFit$modelResults$DRIFT[[1]])^.5; n.latent
      } else {
        n.latent <- ctmaInitFit$n.latent
      }
      n.latent
      if (!(is.null(ctmaInitFit$n.manifest))) n.manifest <- ctmaInitFit$n.manifest else n.manifest <- n.latent
      if (is.null(activeDirectory)) activeDirectory <- ctmaInitFit$activeDirectory; activeDirectory

      if (!(is.null(drift))) {
        if (!(is.matrix(drift))) {

          ErrorMsg <- paste0("The argument \"drift = c(", paste(drift, collapse=", "), ")\" was provided, but drift should be a ", n.latent, " x ", n.latent, " matrix.")
          stop(ErrorMsg)
        }
      }

      binaries.orig <- binaries
      if (is.null(binaries)) {
        binaries <- rep(0, max(n.manifest, n.latent))
      }
      if (length(binaries) != max(n.manifest, n.latent)) {

        ErrorMsg <- "\nThe number of binaries provided is incorrect! \nGood luck for the next try!"
        stop(ErrorMsg)
      }

      n.studies <- unlist(ctmaInitFit$n.studies); n.studies
      allTpoints <- ctmaInitFit$statisticsList$allTpoints; allTpoints
      maxTpoints <- max(allTpoints); maxTpoints
      allDeltas <- ctmaInitFit$statisticsList$allDeltas; allDeltas
      maxDelta <- max(allDeltas, na.rm=TRUE); maxDelta
      usedTimeRange <- seq(0, 3*maxDelta, .1); usedTimeRange # new 5.7.2024
      lambda <- ctmaInitFit$statisticsList$lambda
    }

    # check match between cluster vector and n.studies
    if (!(is.null(cluster))) {
      if (length(cluster) != n.studies) {

        ErrorMsg <- "\nThe vector of cluster numbers does not match the number of primary studies.\nGood luck for the next try!"
        stop(ErrorMsg)
      }
    }

    # check moderator information
    {
      #if (!(is.null(ind.mod.number))) {
      if (length(ind.mod.number) == 1) { # CHD 30.8.2023
        if (ind.mod.number == 0) {  # CHD 16.8.2023
          ind.mod.number <- NULL
          n.ind.moderators <- 0
        }
      }
      n.ind.moderators <- length(ind.mod.number); n.ind.moderators
      if (n.ind.moderators > 0) {
        mod.number <- NULL
        mod.type=ind.mod.type
        mod.names <- NULL
      }

      if (n.ind.moderators == 0) { # proceed if only moderators at the study level are used
        n.moderators <- length(mod.number); n.moderators
        { # check if transfMod is as long as n.moderators
          if ( (!(is.null(transfMod))) ) {
            if ( length(transfMod) != n.moderators ) {

              ErrorMsg <- "More transformations for moderators (transfMod) provided than moderators."
              stop(ErrorMsg)
            }
          }
        }
        if (n.moderators > 0) {
          currentModerators <- matrix(as.numeric(unlist(lapply(ctmaInitFit$studyList, function(extract) extract$moderators[mod.number]))), ncol=n.moderators, byrow=TRUE); currentModerators
          if (!(is.null(primaryStudyList))) currentModerators <- matrix(as.numeric(unlist(lapply(primaryStudyList$moderators, function(extract) extract[mod.number]))), ncol=n.moderators, byrow=TRUE)
          # A last study without a valid value in any requested moderator is dropped.
          if (anyNA(currentModerators[nrow(currentModerators), ])) currentModerators <- currentModerators[-nrow(currentModerators), , drop = FALSE]

          if (any(is.na(currentModerators)) == TRUE) {

            ErrorMsg <- "\nAt least one of the primary studies does not have a valid value for the requested moderator. \nGood luck for the next try!"
            stop(ErrorMsg)
          }
          # Check each moderator on its own: var() of several columns is a matrix.
          if (any(apply(currentModerators, 2L, stats::var) == 0)) {

            ErrorMsg <- "\nModerator is constant across cases.\nGood luck for the next try!"
            stop(ErrorMsg)
          }
          # CHD ADDED 14. Jan 2025 (prevent error when plotting moderator effects)
          if (is.null(mod.names)) mod.names <- "unnamed moderator"
        }
      }

      if (n.ind.moderators > 0) { #
        n.moderators <- n.ind.moderators; n.moderators
        tmpMods <- lapply(ctmaInitFit$ind.mod.List, function(x) x)
        # CHD 15.1.2024
        validStudies <- unlist(lapply(tmpMods, function(x) !is.null(x))); validStudies
        if (any(validStudies == FALSE)) {

          ErrorMsg <- "\nIndividual level moderation model requested. At least one study has fewer individual level moderators (NULL?) in the
        raw data file than the number specified via ind.mod.number . Check your data, redo ctmaPrep and ctmaInit again. \nGood luck for the next try!"
          stop(ErrorMsg)
        }
        #
        if (is.data.frame(tmpMods[[1]])) {
          tmpMods <- do.call(rbind, tmpMods) # rbinds all data frames
        } else {
          if (!(is.matrix(tmpMods[[1]]))) tmpMods <- lapply(tmpMods, function(x) matrix(x, ncol=1))
          if (is.list(tmpMods)) {
            tmpModstmp <- matrix(unlist(tmpMods[[1]]), ncol=ncol(tmpMods[[1]]))
            for (t in 2:length(tmpMods)) tmpModstmp <- rbind(tmpModstmp, matrix(unlist(tmpMods[[t]]), ncol=ncol(tmpMods[[t]])))
            tmpMods <- as.matrix(tmpModstmp, ncol=1)
          }
          # the following might be skipped (until skip end)
          tmp1 <- unlist(lapply(tmpMods, function(x) {
            if (is.null(dim(x))) return(1) else return(ncol(x))
          } )); tmp1
          if (length(ind.mod.number) > min(tmp1)) {

            ErrorMsg <- "\nIndividual level moderation model requested. At least one study has fewer individual level moderators in the raw data file than the number
          specified via ind.mod.number . Check your data, redo ctmaPrep and ctmaInit again. \nGood luck for the next try!"
            stop(ErrorMsg)
          } # skip end
        }
        #
        if (!(is.null(primaryStudyList))) {
          if (length(primaryStudyList$deltas) > n.studies) { # CHD changed Aug 2023

            ErrorMsg <- "\nYou provided a list to the argument primaryStudyList. The number of studies in this list is not identical to the number of
          studies fitted with ctmaInit as provided in the argument ctmaInitFit. \nGood luck for the next try!"
            stop(ErrorMsg)
          }
        }
        currentModerators <- tmpMods
        colnames(currentModerators) <- paste0("mod", 1:dim(currentModerators)[2])
      }
    }
  }

  #######################################################################################################################
  ################################################# data preparation ####################################################
  #######################################################################################################################

  {
    # manifests & latent names
    if (n.manifest > n.latent) {
      manifestNames <- paste0("y", 1:n.manifest); manifestNames
      latentNames <- paste0("V", 1:n.latent); latentNames
    } else {
      manifestNames <- paste0("V", 1:n.latent); manifestNames
      latentNames <- paste0("V", 1:n.latent); latentNames
    }

    # combine synthesised pseudo raw data
    {
      if (n.moderators > 0) {
        if (n.ind.moderators != 0) {
          tmp <- ctmaCombPRaw(listOfStudyFits=ctmaInitFit)
          casesToDelete <- which(is.na(currentModerators[, ind.mod.number])); casesToDelete
          if (length(casesToDelete) > 0)  {
            currentModerators <- as.matrix(currentModerators[-casesToDelete,])
            tmp$groups <- tmp$groups[-casesToDelete]; length(tmp$alldata)
            tmp$alldata <- tmp$alldata[-casesToDelete,]; dim(tmp$alldata)
          }
          tmp$moderatorGroups <- currentModerators; dim(tmp$moderatorGroups)
        } else {
          tmp <- ctmaCombPRaw(listOfStudyFits=ctmaInitFit, moderatorValues= currentModerators)
        }
      } else {
        tmp <- ctmaCombPRaw(listOfStudyFits=ctmaInitFit)
      }
      datawide_all <- tmp$alldata
      groups <- tmp$groups # vector of study IDs
    }

    # delete cases with missing moderator values (does not apply for ind level mods because this is already done before )
    if (n.moderators > 0) {
      casesToDelete <- tmp$casesToDelete; casesToDelete
      if (!(is.null(casesToDelete))) {
        datawide_all <- datawide_all[-casesToDelete, ]
        groups <- groups[-casesToDelete]
        n.studies <- length(unique(groups))
        currentModerators <- currentModerators[-casesToDelete, , drop = FALSE]
      }
    }

    # make data matrix with moderators
    if (n.moderators > 0) {
      moderatorGroups <- tmp$moderatorGroups
      # CHD bugfix with no ide why it became necsessary
      if (is.data.frame(moderatorGroups)) moderatorGroups <- as.matrix(moderatorGroups)
      if (!(is.matrix(moderatorGroups))) moderatorGroups <- matrix(moderatorGroups, ncol=1)
      colnames(moderatorGroups) <- paste0("mod", 1:(dim(currentModerators)[2])); colnames(moderatorGroups)

      if (n.ind.moderators != 0 ) {
        tmp1 <- as.matrix(moderatorGroups[, ind.mod.number], ncol=1)
        colnames(tmp1) <- colnames(moderatorGroups)[1]
        moderatorGroups <- tmp1
        tmp$moderatorGroups <- moderatorGroups # CHD 31. AUG 2023
      }

      # Keep the moderator values as they entered ctmaFit(). The contrast
      # recoding below and a transfMod both change them, and the plot and table
      # layers need the mapping from input values to fitted values.
      moderatorInputValues <- moderatorGroups

      # change category values for making specific contrasts
      if (!(is.null(catsToCompare))) { # change category values to make the cats to compare the largest ones
        ### check if comparison of requested categories is possible
        tmp1 <- as.numeric(names(table(moderatorGroups))); tmp1
        counter <- 0
        for (c1 in catsToCompare) if (c1 %in% tmp1) counter <- counter + 1
        if (counter < length(catsToCompare)){

          ErrorMsg <- "\nAt least one of the categories that should be compared is not available in the data. \nGood luck for the next try!"
          stop(ErrorMsg)
        }
        # check if each requested moderators is available in more than 1 study
        for (c1 in catsToCompare) if (!(c1 %in% as.numeric(names(table(currentModerators))))) {

          ErrorMsg <- "\nOne of the categories that should be compared exists in a single primary study only. This model is not identified. Eliminate the primary study and redo ctmaPrep.. \nGood luck for the next try!"
          stop(ErrorMsg)
        }
        #
        for (c1 in 1:dim(moderatorGroups)[2]) {
          if (c1 %in% modsToCompare) {
            maxAbsModeratorGroups <- max(abs(moderatorGroups[, c1])) ; maxAbsModeratorGroups
            minAbsModeratorGroups <- min(abs(moderatorGroups[, c1])) ; minAbsModeratorGroups
            moderatorGroupsOffset <- maxAbsModeratorGroups + minAbsModeratorGroups; moderatorGroupsOffset
            for (c2 in catsToCompare) {
              moderatorGroups[moderatorGroups[ ,c1] == c2] <- moderatorGroups[moderatorGroups[ ,c1] == c2] - moderatorGroupsOffset
            }
          }
        }
      }  # END if (!(is.null(catsToCompare)))

    }

    # label group vectors
    names(groups) <- c("Study_No_"); groups
    groupsNamed <- (paste0("Study_No_", groups)); groupsNamed

    # augment synthesised pseudo raw data by group ID and moderators
    if (is.null(dim(groups))) groups <- matrix(groups,  ncol=1)
    if (n.moderators > 0) {
      dataTmp <- cbind(datawide_all, groups, moderatorGroups)
    } else {
      dataTmp <- cbind(datawide_all, groups)
    }

    # make TI out of group membership
    for (i in 1:(n.studies-1)) {
      tmp <- matrix(0, nrow=nrow(dataTmp)); tmp
      colnames(tmp) <- paste0("TI", i); tmp
      dataTmp <- cbind(dataTmp, tmp); dim(dataTmp)
      tmp <- which(dataTmp[,"groups"] == i); tmp
      dataTmp[tmp, ncol(dataTmp)] <- 1
      if (scaleTI == TRUE) dataTmp[ , ncol(dataTmp)] <- scale(dataTmp[ , ncol(dataTmp)])
    }
    targetCols <- which(colnames(dataTmp) == "groups"); targetCols
    dataTmp <- dataTmp[ ,-targetCols]

    # use weighted effect coding
    if (identical(studyCoding, "weighted")) {
      targetCols <- grep("TI", colnames(dataTmp)); targetCols
      targetRows <- which(apply(dataTmp[, targetCols], 1, sum) == 0); targetRows # reference group
      targetN <- length(targetRows); targetN
      for (i in 1:length(targetCols)) {
        #i <- 1
        targetRows2 <- which(dataTmp[, targetCols[i]] == 1); targetRows2
        targetSum <- length(targetRows2); targetSum
        dataTmp[targetRows, targetCols[i]] <- -targetSum/targetN
      }
    }

    # make TI out of moderators
    modTIstartNum <- n.studies; modTIstartNum
    if (n.moderators > 0) {
      # make TI predictors as replacements for each moderator
      if (mod.type=="cont") {
        tmp1 <- paste0("mod", 1:n.moderators); tmp1
        if (length(tmp1) == 1) tmp <- matrix(dataTmp[ , tmp1], ncol=length(tmp1)) else tmp <- dataTmp[ , tmp1]
        raw_moderators <- as.matrix(tmp)
        if (scaleMod == TRUE) tmp[ , 1:ncol(tmp)] <- scale(tmp[ , 1:ncol(tmp)])
        if (!(is.null(transfMod))) {
          tmp2 <- tmp #[ , 1:ncol(tmp)]
          for (t in 1:length(transfMod)) {
            x <- tmp2[, t]
            tmp2[, t] <- as.numeric(eval(parse(text=transfMod[t])))
          }
          tmp[ , 1:ncol(tmp)] <- tmp2
        }
        currentStartNumber <- modTIstartNum; currentStartNumber
        currentEndNumber <- currentStartNumber + n.moderators-1; currentEndNumber
        colnames(tmp) <- paste0("TI", currentStartNumber:currentEndNumber); tmp
        if (is.null(transfMod)) {
          centers <- if (scaleMod) colMeans(raw_moderators) else rep(0, ncol(tmp))
          spreads <- if (scaleMod) apply(raw_moderators, 2L, stats::sd) else rep(1, ncol(tmp))
          moderatorCoding <- .ctmaModeratorCoding(raw_moderators, as.list(colnames(tmp)),
            groups, mod.names, as.list(centers), as.list(spreads))
        } else {
          # transfMod replaces the standardisation (scaleMod is switched off
          # above), so the predictor enters the model on the transformed scale.
          # The coding therefore records the transformed values with center 0
          # and scale 1, and mod.values are expressed on that fitted scale. The
          # map keeps the input values reachable for plotting and tables.
          moderatorCoding <- .ctmaModeratorCoding(tmp, as.list(colnames(tmp)),
            groups, mod.names, as.list(rep(0, ncol(tmp))),
            as.list(rep(1, ncol(tmp))),
            categoryMap = .ctmaModeratorCategoryMap(moderatorInputValues, tmp))
        }
        dataTmp <- cbind(dataTmp, tmp); dim(dataTmp)
        dataTmp <- dataTmp[ ,-grep("mod", colnames(dataTmp))]
      }
      if ((mod.type=="cat") | (ind.mod.type=="cat")) {
        tmp1 <- paste0("mod", 1:n.moderators); tmp1
        if (length(tmp1) == 1) tmp <- matrix(dataTmp[ , tmp1], ncol=length(tmp1)) else tmp <- dataTmp[ , tmp1]

        # CHD 13.5.24
        if (!(is.null(transfMod))) {
          tmp2 <- tmp #[ , 1:ncol(tmp)]
          for (t in 1:length(transfMod)) {
            x <- tmp2[, t]
            tmp2[, t] <- as.numeric(eval(parse(text=transfMod[t])))
          }
          tmp[ , 1:ncol(tmp)] <- tmp2
        }

        if (n.moderators > 1) {
          unique.mod <- list()
          for (i in 1:n.moderators) unique.mod[[i]] <- sort(c(unique(tmp[,i])))
        } else {
          unique.mod <- sort(c(unique(tmp)))
        }

        # determine number of required dummies
        if (n.moderators > 1) {
          catCounter <- 0
          for (i in 1:length(unique.mod)) catCounter <- catCounter + length(unique.mod[[i]]) -1
        } else {
          catCounter <- length(unique.mod) -1
        }

        # create dummies
        tmpTI <- matrix(0, dim(tmp)[1], catCounter)
        counter <- 0
        if (n.moderators > 1) {
          for (i in 1:n.moderators) {
            for (j in 2:length(unique.mod[[i]])) {
              counter <- counter + 1
              tmp2 <- which(tmp[, i] == unique.mod[[i]][j]); tmp2
              tmpTI[tmp2, counter] <- 1
            }
          }
        } else {
          for (i in 2:length(unique.mod)) {
            counter <- counter + 1; counter
            tmp2 <- which(tmp == unique.mod[i]); tmp2
            tmpTI[tmp2, counter] <- 1
          }
        }

        centers <- if (scaleMod) colMeans(tmpTI) else rep(0, ncol(tmpTI))
        if (scaleMod == TRUE) tmpTI[ , 1:ncol(tmpTI)] <- scale(tmpTI[ , 1:ncol(tmpTI)], scale=FALSE)
        currentStartNumber <- modTIstartNum; currentStartNumber
        currentEndNumber <- currentStartNumber + ncol(tmpTI)-1; currentEndNumber
        colnames(tmpTI) <- paste0("TI", currentStartNumber:currentEndNumber)
        # The dummies are built from the values in tmp, which catsToCompare and
        # transfMod may have changed, so the coding always describes what the
        # model sees. The category map keeps the input values reachable for
        # plotting and for ctmaTables(moderatorProfiles = ...).
        levels <- if (n.moderators == 1L) list(unique.mod) else unique.mod
        moderator_index <- rep(seq_along(levels), lengths(levels)-1L)
        predictor_groups <- split(colnames(tmpTI), factor(moderator_index, levels=seq_along(levels)))
        center_groups <- split(centers, factor(moderator_index, levels=seq_along(levels)))
        moderatorCoding <- .ctmaModeratorCoding(as.matrix(tmp), predictor_groups,
          groups, mod.names, center_groups, as.list(rep(1, length(levels))), levels,
          categoryMap = .ctmaModeratorCategoryMap(moderatorInputValues, tmp))

        dataTmp <- cbind(dataTmp, tmpTI); dim(dataTmp)
        dataTmp <- dataTmp[ ,-grep("mod", colnames(dataTmp))]
      }
    } # END if (n.moderators > 0)

    # add clusters as dummy moderators
    if (!(is.null(cluster))) {
      # determine number of required dummies
      targetCluster <- which(table(cluster) > 1); targetCluster  # no cluster if only one study is included
      targetCluster <- names(targetCluster); targetCluster
      clusCounter <- length(targetCluster); clusCounter
      if (clusCounter == length(table(cluster))) clusCounter <- clusCounter -1 # if all cluster exits leave the last one as reference cluster
      # create dummies
      tmpTI <- matrix(0, dim(dataTmp)[1], clusCounter)
      for (i in 1:clusCounter) {
        targetGroups <- which(cluster == targetCluster[i]); targetGroups
        tmp2 <- which(groups %in% targetGroups); length(tmp2)
        tmpTI[tmp2, i] <- 1
      }
      if (scaleClus == TRUE) tmpTI[ , 1:ncol(tmpTI)] <- scale(tmpTI[ , 1:ncol(tmpTI)], scale=FALSE)
      cluster.weights <- cluster.sizes <- matrix(NA, nrow=ncol(tmpTI), ncol=2)
      for (l in 1:ncol(tmpTI)) {
        cluster.weights[l,] <- round(as.numeric(names(table(tmpTI[ , l]))), digits)
        cluster.sizes[l,] <- table(tmpTI[ , l])
      }
      rownames(cluster.weights) <- paste0(1:ncol(tmpTI), "_on_")
      colnames(cluster.weights) <- c("non Members", "Cluster Member")
      rownames(cluster.sizes) <- rep("N", ncol(tmpTI))
      colnames(cluster.sizes) <- c("non Members", "Cluster Member")
      cluster.note <- capture.output(cat("The weights represent standardized cluster dummies. They are used to multiply a cluster's TI effect ",
                                         "and this product is then added to the average effect shown in $estimates, which overall yields",
                                         "the effects within a cluster as shown in $cluster.specific.effect.",
                                         sep="\n"))
      currentStartNumber <- n.studies; currentStartNumber
      currentEndNumber <- currentStartNumber + clusCounter -1; currentEndNumber
      colnames(tmpTI) <- paste0("TI", currentStartNumber:currentEndNumber); colnames(tmpTI)
      dataTmp <- cbind(dataTmp, tmpTI); dim(dataTmp)
    } else {
      clusCounter <- 0
      cluster.weights <- c()
      cluster.sizes <- c()
      cluster.note <- c()
    }

    # params for ctsem model specification
    {
      tmp1 <- 0
      n.all.moderators <- 0
      if (n.moderators > 0) {
        if (mod.type == "cont") tmp1 <- n.moderators
        if (mod.type == "cat") tmp1 <- catCounter
        n.all.moderators <- tmp1
      }
      if (!(is.null(cluster))) tmp1 <- tmp1 + clusCounter
      #
      n.var <- max(n.manifest, n.latent); n.var
    }

    # possible subsample selection
    if (!(is.null(useSampleFraction))) {
      N <- dim(dataTmp)[1]; N
      stepwidth <- 100/useSampleFraction
      targetCases <- round(seq(1, N, stepwidth), 0); targetCases
      dataTmp <- dataTmp[targetCases, ]
    }

    # make long data format
    {
      dataTmp2 <- ctsem::ctWideToLong(dataTmp, Tpoints=maxTpoints, n.manifest=n.var, n.TIpred = (n.studies-1+tmp1),
                                      manifestNames=manifestNames)
      dataTmp3 <- suppressMessages(ctsem::ctDeintervalise(dataTmp2))
      dataTmp3[, "time"] <- dataTmp3[, "time"] * scaleTime
    }

    # eliminate rows where ALL latents are NA
    {
      if (n.manifest > n.latent) namePart <- "y" else namePart <- "V"
      dataTmp3 <- dataTmp3[, ][ apply(dataTmp3[, paste0(namePart, 1:n.var), drop=FALSE], 1, function(x) sum(is.na(x)) != n.var ), ]
      datalong_all <- dataTmp3
    }

    datalong_all <- as.data.frame(datalong_all)

    # TI-identifiers for groups, moderators, and clusters
    {
      #groupTIs <- paste0("TI", 1:(length(unique(groups))-1)); groupTIs
      n.TIpred <- (length(unique(groups))-1); n.TIpred
      groupTIs <- paste0("TI", 1:n.TIpred); groupTIs
      if (identical(studyCoding, "weighted") && isTRUE(WECnt)) {
        for (g in groupTIs) {
          posTI <- which(datalong_all[, g] > 0)
          negTI <- which(datalong_all[, g] < 0)
          newWeight <- -sum(datalong_all[posTI, g])/length(datalong_all[negTI, g])
          datalong_all[negTI, g] <- newWeight
          #sum(datalong_all[negTI, g])
          # added: Make max value per column = 1
          datalong_all[, g] <- datalong_all[, g]/max(abs(datalong_all[, g]))
        }
      }
      tmp1 <- (length(unique(groups))); tmp1
      if (n.moderators > 0) modTIs <- paste0("TI", tmp1:(tmp1+n.all.moderators-1))
      tmp1 <- (tmp1+n.all.moderators); tmp1
      if (!(is.null(cluster))) clusTIs <- paste0("TI", tmp1:(tmp1+clusCounter-1))
    }

  }


  #######################################################################################################################
  ############################################### Define Parameter Names ################################################
  #######################################################################################################################

  {
    # define Names (labels in compiled output) and Params (= labels for ctsem models)
    if (is.null(moderatedDrift) & ( (!(is.null(mod.number))) | (!(is.null(ind.mod.number)))) ) moderatedDrift <- "all" # will be changed by ctmaLabels

    namedCint <- .ctma_named_location(cint, latentNames, "cint")
    namedManifest <- .ctma_named_location(manifestMeans, manifestNames, "manifestMeans")
    namedT0 <- .ctma_named_location(T0means, latentNames, "T0means")
    if (!is.null(namedCint)) cint <- namedCint
    if (!is.null(namedManifest)) manifestMeans <- namedManifest
    if (!is.null(namedT0)) T0means <- namedT0
    location_specs <- .ctma_normalize_location_specs(
      cint, manifestMeans, n.latent, n.var)
    cint <- location_specs$cint
    manifestMeans <- location_specs$manifestMeans

    namesAndParams <- ctmaLabels(
      n.latent=n.latent,
      n.manifest=n.manifest,
      lambda=lambda,
      drift=drift,
      invariantDrift=invariantDrift,
      moderatedDrift=moderatedDrift,
      equalDrift=equalDrift,
      T0means=T0means,
      manifestMeans=manifestMeans,
      manifestVars=manifestVars)

    driftNames <- namesAndParams$driftNames; driftNames
    driftFullNames <- namesAndParams$driftFullNames; driftFullNames
    driftParams <- namesAndParams$driftParams; driftParams
    diffNames <- namesAndParams$diffNames; diffNames
    diffParams <- namesAndParams$diffParams; diffParams
    diffFullNames <- namesAndParams$diffFullNames; diffFullNames
    invariantDriftNames <- namesAndParams$invariantDriftNames; invariantDriftNames
    invariantDriftParams <- namesAndParams$invariantDriftParams; invariantDriftParams
    # CHD added 28.6.2023
    if (!(is.null(invariantDrift))) { # added 12.7.2023
      if ( (invariantDrift[1] == "none") | (invariantDrift[1] == "None") | (invariantDrift[1] == "NONE")  ) {
        invariantDriftNames <- invariantDriftParams <- 'none'
      }
      if ( (invariantDrift[1] == "all") | (invariantDrift[1] == "All") | (invariantDrift[1] == "ALL")  ){
        invariantDriftNames <- invariantDriftParams <- driftFullNames
      }
    }
    moderatedDriftNames <- namesAndParams$moderatedDriftNames; moderatedDriftNames
    equalDriftNames <- namesAndParams$equalDriftNames; equalDriftNames
    equalDriftParams <- namesAndParams$equalDriftParams; equalDriftParams
    lambdaParams <- namesAndParams$lambdaParams; lambdaParams
    manifestMeansParams <- namesAndParams$manifestMeansParams; manifestMeansParams
    T0meansParams <- namesAndParams$T0meansParams; T0meansParams
    manifestVarsParams <- namesAndParams$manifestVarsParams
    # CHD 9.6.2023
    T0VARParams <- T0var
    CINTParams <- cint

    if (is.null(invariantDriftNames)) invariantDriftNames <- driftNames
  }

  #######################################################################################################################
  ######################### All-invariant Model (used for calculation of statistical power) #############################
  #######################################################################################################################

  #if (allInvModel == TRUE) {
  #  allInvModelFit <- ctmaAllInvFit(ctmaInitFit=ctmaInitFit,
  #                                  activeDirectory=activeDirectory,
  #                                  digits=digits,
  #                                  drift=drift,
  #                                  coresToUse=coresToUse,
  #                                  scaleTime=scaleTime,
  #                                  optimize=optimize,
  #                                  priors=priors,
  #                                  finishsamples=finishsamples,
  #                                  iter=iter,
  #                                  chains=chains,
  #                                  verbose=verbose,
  #                                  indVarying = indVarying,
  #                                  indVaryingT0 = indVaryingT0,
  #                                  customPar = customPar)
  #  stanctModel <- allInvModelFit$ctModel
  #  fitStanctModel <- allInvModelFit$studyFitList[[1]]
  #  fitStanctModel_summary <- summary(fitStanctModel)
  #}

  #######################################################################################################################
  ################################################ CoTiMA Setup #########################################################
  #######################################################################################################################

  #if (allInvModel == FALSE) {
  n.TIpred <- (n.studies-1+n.all.moderators+clusCounter); n.TIpred
  driftParamsTmp <- driftParams; driftParamsTmp
  diffParamsTmp  <- diffParams
  meanLag <- mean(allDeltas, na.rm=TRUE); meanLag
  if (customPar == TRUE) {
    counter <- 0
    for (h in 1:(n.latent)) {
      for (j in 1:(n.latent)) {
        counter <- counter + 1
        if (h == j) {
          driftParamsTmp[counter] <- paste0(driftParamsTmp[counter], paste0("|-log1p_exp(-param *.1 -2)"))
          diffParamsTmp[counter] <- paste0(diffParamsTmp[counter], paste0("|log1p_exp(param *.1 +2)"))
        }
      }
    }
  }

  if ( (randomIntercepts != "CINT") & (randomIntercepts != "MANIFEST") ) {
    if (indVarying == 'CINT') {
      .ctmaSay("Individually varying intercepts model requested.", level = "note")

      .ctmaSay("T0means are set to 0. T0(co-)variances are modelled nested in primaries.", level = "note")
      T0meansParams <- 'auto'#0

      .ctmaSay("CT intercepts are set free.", level = "note")

      CINTParams <- c()
      for (c in 1:n.latent) {
        CINTParams <- c(CINTParams, paste0("cintV", c))
      }
    }

    if (indVarying == "MANIFEST")  {

      .ctmaSay("Individually varying manifest means model requested.", level = "note")

      .ctmaSay("T0means are set to 0. T0(co-)variances are modelled nested in primaries.", level = "note")
      T0meansParams <- 'auto' #0

      .ctmaSay("Manifest intercepts (MANIFESTMEANS, not CINT) are set free.", level = "note")

      manifestMeansParams <- 'auto'
    }
  }
  if (!(is.null(binaries.orig))) {
    # check if really cints rather than manifest means are modelled
    # set TIpredeffects on cints to TRUE
  }

    if (!is.null(namedCint)) CINTParams <- namedCint
    if (!is.null(namedManifest)) manifestMeansParams <- namedManifest
    if (!is.null(namedT0)) T0meansParams <- namedT0

  stanctModel <- (
    ctsem::ctModel(n.latent=n.latent, n.manifest=n.var,
                   manifestNames=manifestNames,
                   DIFFUSION=matrix(diffParamsTmp, nrow=n.latent, ncol=n.latent), #, byrow=TRUE),
                   DRIFT=matrix(driftParamsTmp, nrow=n.latent, ncol=n.latent),
                   LAMBDA=lambdaParams,
                   CINT=matrix(CINTParams, nrow=n.latent, ncol=1),
                   T0MEANS = matrix(T0meansParams, nrow=n.latent, ncol=1),
                   MANIFESTMEANS = matrix(manifestMeansParams, nrow=n.latent, ncol=1),
                   MANIFESTVAR=matrix(manifestVarsParams, nrow=n.var, ncol=n.var),
                   T0VAR = T0VARParams,
                   type = type,
                   n.TIpred = n.TIpred,
                   TIpredNames = paste0("TI", 1:n.TIpred),
                   # ctsem 4.0.0 changed this default to FALSE. The code below only switches
                   # effects off, so every free parameter has to start with TI effects.
                   tipredDefault = TRUE)
  )

  if ( (indVarying != "CINT") & (indVarying != "MANIFEST") ) {
    stanctModel$pars[stanctModel$pars$matrix %in% 'T0MEANS','indvarying'] <- FALSE
  } else {
    stanctModel$pars[stanctModel$pars$matrix %in% 'T0MEANS','indvarying'] <- TRUE
  }

  if (indVarying == 'CINT') {
    stanctModel$pars[stanctModel$pars$matrix %in% 'CINT','indvarying'] <- TRUE
  } else {
    stanctModel$pars[stanctModel$pars$matrix %in% 'CINT','indvarying'] <- FALSE
  }

  if (indVarying == "MANIFEST") {
    stanctModel$pars[stanctModel$pars$matrix %in% 'MANIFESTMEANS','indvarying'] <- TRUE
  } else {
    stanctModel$pars[stanctModel$pars$matrix %in% 'MANIFESTMEANS','indvarying'] <- FALSE
  }
  #stanctModel$pars[1:26, 1:8]

  # general setting for params
  stanctModel$pars[stanctModel$pars$matrix %in% 'T0MEANS',paste0(stanctModel$TIpredNames,'_effect')] <- FALSE
  stanctModel$pars[stanctModel$pars$matrix %in% 'DRIFT',paste0(stanctModel$TIpredNames[1:(n.studies-1)],'_effect')] <- FALSE
  stanctModel$pars[stanctModel$pars$matrix %in% 'LAMBDA',paste0(stanctModel$TIpredNames,'_effect')] <- FALSE
  stanctModel$pars[stanctModel$pars$matrix %in% 'CINT',paste0(stanctModel$TIpredNames,'_effect')] <- FALSE
  stanctModel$pars[stanctModel$pars$matrix %in% 'MANIFESTMEANS',paste0(stanctModel$TIpredNames,'_effect')] <- FALSE
  stanctModel$pars[stanctModel$pars$matrix %in% 'MANIFESTVAR',paste0(stanctModel$TIpredNames,'_effect')] <- FALSE

  studyEffectColumns <- paste0(
    stanctModel$TIpredNames[seq_len(n.studies - 1L)], '_effect'
  )
  stanctModel <- .ctma_apply_study_varying(
    model = stanctModel,
    study_effect_columns = studyEffectColumns,
    studyVarying = studyVarying,
    phantom_intercepts = FALSE
  )

  if (!(is.null(cluster))) {
    stanctModel$pars[stanctModel$pars$matrix %in% 'DRIFT',paste0(stanctModel$TIpredNames[(n.studies++n.all.moderators):(n.studies+n.all.moderators+clusCounter-1)],'_effect')] <- TRUE
  }

  if (n.moderators > 0) {
    tmp1 <- which(stanctModel$pars$matrix == "DRIFT"); tmp1
    tmp2 <- which((stanctModel$pars[tmp1, "param"] %in% moderatedDriftNames)); tmp2
    targetCols <- (n.studies):(n.studies-1+n.all.moderators); targetCols
    stanctModel$pars[ , paste0(stanctModel$TIpredNames[targetCols],'_effect')] <- FALSE
    stanctModel$pars[tmp1[tmp2] , paste0(stanctModel$TIpredNames[targetCols],'_effect')] <- TRUE
    # change model to allow for comparison of categories (-2ll is the only important result)
    if (!(is.null(catsToCompare))) {
      currentStartNumber <- modTIstartNum; currentStartNumber
      for (c1 in 1:modsToCompare) {
        if (n.moderators > 1) {
          targetCols2 <- c()
          for (c3 in 1:length(unique.mod)) {
            targetCols2 <- c(targetCols2, currentStartNumber:(currentStartNumber+length(catsToCompare)-2))
            currentStartNumber <- currentStartNumber + length(unique.mod[[c3]]) - 1
          }
        } else {
          targetCols2 <- currentStartNumber:(currentStartNumber+length(catsToCompare)-2); targetCols2
        }
      }
      if (is.null(driftsToCompare)) driftsToCompare <- driftFullNames
      targetRows2 <- which(stanctModel$pars[, "param"] %in% driftsToCompare); targetRows2
      targetCols3 <- c()
      for (c4 in targetCols2) targetCols3 <- c(targetCols3, grep(c4, colnames(stanctModel$pars)))
      stanctModel$pars[targetRows2, targetCols3] <- FALSE
    }
  }

  # CHD 23.3.2026
  if (allInvModel == TRUE) {
    targetCols <- paste0(stanctModel$TIpredNames,'_effect'); targetCols
    stanctModel$pars[ , targetCols] <- FALSE
  }
  #stanctModel$pars



  # the target effects
  tmp1 <- which(stanctModel$pars$matrix == "DRIFT"); tmp1
  tmp2 <- which(stanctModel$pars[tmp1, "param"] %in% invariantDriftParams); tmp2
  tmp3 <- which(is.na(stanctModel$pars[tmp1, "param"])); tmp3
  tmp4 <- sort(unique(c(tmp2, tmp3))); tmp4
  varyingDrifts <- tmp1[!(tmp1 %in% tmp1[tmp4])]; varyingDrifts

  driftStudyColumns <- paste0(
    stanctModel$TIpredNames[seq_len(n.studies - 1L)], '_effect'
  )
  stanctModel$pars[stanctModel$pars$matrix %in% "DRIFT", driftStudyColumns] <- FALSE
  if ("DRIFT" %in% studyVarying && length(varyingDrifts) > 0) {
    stanctModel$pars[varyingDrifts, driftStudyColumns] <- TRUE
  }

  # CHD 31. AUG 2023 (not really necessary)
  tmp1 <- which(is.na(stanctModel$pars$param)); tmp1
  tmp2 <- grep("_effect", colnames(stanctModel$pars)); tmp2
  stanctModel$pars[tmp1, tmp2] <- FALSE

  stanctModel$manifesttype <- binaries

  if ( (indVarying == 'CINT') & (!(is.null(binaries.orig))) ) {
    tmp1 <- grep("_effect", colnames(stanctModel$pars)); tmp1
    tmp2 <- which(binaries.orig == 1); tmp2
    stanctModel$pars[(stanctModel$pars$matrix %in% 'CINT'), ][tmp2, tmp1] <- TRUE
  }

  #if ((randomIntercepts == TRUE) | (randomIntercepts == "MANIFEST") ) {
  if ((randomIntercepts == "CINT") | (randomIntercepts == "MANIFEST") ) {
    if (isTRUE(pooledRandomIntercepts)) {
      .ctmaSay("Restricted RI model fitted (one pooled RI covariance).", level = "note")
    } else {
      .ctmaSay("Full RI model fitted (RI cov per study) instead of single RI cov matrix.", level = "note")
    }

    nullMat <- matrix(0, n.latent, n.latent); nullMat
    DIFFUSIONtmp <- matrix(diffParamsTmp, nrow=n.latent, ncol=n.latent); DIFFUSIONtmp
    DIFFUSIONtmp <- rbind(cbind(DIFFUSIONtmp, nullMat),
                          cbind(nullMat, nullMat)); DIFFUSIONtmp
    DRIFTtmp <- matrix(driftParamsTmp, nrow=n.latent, ncol=n.latent); DRIFTtmp
    DRIFTtmp <- rbind(cbind(DRIFTtmp, diag(n.latent)),
                      cbind(nullMat, nullMat)); DRIFTtmp
    if (randomIntercepts == "MANIFEST") {
      DRIFTtmp <- matrix(driftParamsTmp, nrow=n.latent, ncol=n.latent); DRIFTtmp
      DRIFTtmp <- rbind(cbind(DRIFTtmp, nullMat),
                        cbind(nullMat, nullMat)); DRIFTtmp
    }
    T0VARtmp = gsub("diff", "T0cov", matrix(diffParamsTmp, n.latent, n.latent)); T0VARtmp
    cint_cint_cov <- gsub("eta", "cint", T0VARtmp); cint_cint_cov
    cint_cint_cov <- gsub("T0c", "C", cint_cint_cov); cint_cint_cov
    T0eta_cint_cov <- matrix(NA, n.latent, n.latent); T0eta_cint_cov
    for (ii in 1:n.latent) {
      for (ll in 1:n.latent) {
        T0eta_cint_cov[ii, ll] <- paste0("Cov_T0eta", ll, "_cint", ii)
      }
    }
    T0VARtmp <- rbind(cbind(T0VARtmp, nullMat),
                      cbind(T0eta_cint_cov, cint_cint_cov)); T0VARtmp
    LAMBDAtmp <- cbind(lambdaParams, nullMat); LAMBDAtmp
    if (randomIntercepts == "MANIFEST") {
      LAMBDAtmp <- cbind(lambdaParams, lambdaParams); LAMBDAtmp
    }
    manifestNamesTmp <- manifestNames; manifestNamesTmp
    latentNamesTmp <- c(latentNames, paste0(latentNames, "_cint")); latentNamesTmp
    T0MEANStmp <- matrix(paste0("Mean", latentNamesTmp), n.latent*2, 1); T0MEANStmp
    if (!is.null(namedT0)) T0MEANStmp[seq_len(n.latent)] <- namedT0
    namedRandom <- if (randomIntercepts == "MANIFEST") namedManifest else namedCint
    if (!is.null(namedRandom)) {
      selected <- .ctma_select_phantom_intercepts(
        DRIFTtmp, LAMBDAtmp, T0VARtmp, T0MEANStmp,
        n.latent, randomIntercepts, namedRandom)
      DRIFTtmp <- selected$drift
      LAMBDAtmp <- selected$lambda
      T0VARtmp <- selected$covariance
      T0MEANStmp <- selected$means
    }
    TIpredNames <- paste0("TI", 1:n.TIpred); TIpredNames

    stanctModel <- (
      ctsem::ctModel(n.latent=n.latent*2,
                     n.manifest=n.var,
                     manifestNames=manifestNamesTmp,
                     latentNames = latentNamesTmp,
                     DIFFUSION=DIFFUSIONtmp,
                     DRIFT=DRIFTtmp,
                     LAMBDA=LAMBDAtmp,
                     CINT=matrix(0, nrow=n.latent*2, ncol=1),
                     T0MEANS = T0MEANStmp,
                     MANIFESTMEANS = matrix(manifestMeansParams, nrow=n.latent, ncol=1),
                     MANIFESTVAR=matrix(manifestVarsParams, nrow=n.var, ncol=n.var),
                     T0VAR = T0VARtmp,
                     type = type,
                     n.TIpred = n.TIpred,
                     TIpredNames = paste0("TI", 1:n.TIpred),
                     # ctsem 4.0.0 changed this default to FALSE. The code below only switches
                     # effects off, so every free parameter has to start with TI effects.
                     tipredDefault = TRUE)
    )
    stanctModel$pars$indvarying <- FALSE
    # general setting for params
    # not in this model stanctModel$pars[stanctModel$pars$matrix %in% 'T0MEANS',paste0(stanctModel$TIpredNames,'_effect')] <- FALSE
    stanctModel$pars[stanctModel$pars$matrix %in% 'DRIFT',paste0(stanctModel$TIpredNames[1:(n.studies-1)],'_effect')] <- FALSE
    stanctModel$pars[stanctModel$pars$matrix %in% 'LAMBDA',paste0(stanctModel$TIpredNames,'_effect')] <- FALSE
    stanctModel$pars[stanctModel$pars$matrix %in% 'CINT',paste0(stanctModel$TIpredNames,'_effect')] <- FALSE
    stanctModel$pars[stanctModel$pars$matrix %in% 'MANIFESTMEANS',paste0(stanctModel$TIpredNames,'_effect')] <- FALSE
    stanctModel$pars[stanctModel$pars$matrix %in% 'MANIFESTVAR',paste0(stanctModel$TIpredNames,'_effect')] <- FALSE

    studyEffectColumns <- paste0(
      stanctModel$TIpredNames[seq_len(n.studies - 1L)], '_effect'
    )
    stanctModel <- .ctma_apply_study_varying(
      model = stanctModel,
      study_effect_columns = studyEffectColumns,
      studyVarying = studyVarying,
      phantom_intercepts = TRUE
    )

    if (!(is.null(cluster))) {
      stanctModel$pars[stanctModel$pars$matrix %in% 'DRIFT',paste0(stanctModel$TIpredNames[(n.studies++n.all.moderators):(n.studies+n.all.moderators+clusCounter-1)],'_effect')] <- TRUE
    }
    if (n.moderators > 0) {
      tmp1 <- which(stanctModel$pars$matrix == "DRIFT"); tmp1
      tmp2 <- which((stanctModel$pars[tmp1, "param"] %in% moderatedDriftNames)); tmp2
      targetCols <- (n.studies):(n.studies-1+n.all.moderators); targetCols
      stanctModel$pars[ , paste0(stanctModel$TIpredNames[targetCols],'_effect')] <- FALSE
      stanctModel$pars[tmp1[tmp2] , paste0(stanctModel$TIpredNames[targetCols],'_effect')] <- TRUE

      # change model to allow for comparison of categories (-2ll is the only important result)
      if (!(is.null(catsToCompare))) {
        currentStartNumber <- modTIstartNum; currentStartNumber
        for (c1 in 1:modsToCompare) {
          if (n.moderators > 1) {
            targetCols2 <- c()
            for (c3 in 1:length(unique.mod)) {
              targetCols2 <- c(targetCols2, currentStartNumber:(currentStartNumber+length(catsToCompare)-2))
              currentStartNumber <- currentStartNumber + length(unique.mod[[c3]]) - 1
            }
          } else {
            targetCols2 <- currentStartNumber:(currentStartNumber+length(catsToCompare)-2); targetCols2
          }
        }
        if (is.null(driftsToCompare)) driftsToCompare <- driftFullNames
        targetRows2 <- which(stanctModel$pars[, "param"] %in% driftsToCompare); targetRows2
        targetCols3 <- c()
        for (c4 in targetCols2) targetCols3 <- c(targetCols3, grep(c4, colnames(stanctModel$pars)))
        stanctModel$pars[targetRows2, targetCols3] <- FALSE
      }
    }
    # the target effects
    tmp1 <- which(stanctModel$pars$matrix == "DRIFT"); tmp1
    tmp2 <- which(stanctModel$pars[tmp1, "param"] %in% invariantDriftParams); tmp2
    tmp3 <- which(is.na(stanctModel$pars[tmp1, "param"])); tmp3
    tmp4 <- sort(unique(c(tmp2, tmp3))); tmp4
    varyingDrifts <- tmp1[!(tmp1 %in% tmp1[tmp4])]; varyingDrifts
    driftStudyColumns <- paste0(
      stanctModel$TIpredNames[seq_len(n.studies - 1L)], '_effect'
    )
    stanctModel$pars[stanctModel$pars$matrix %in% "DRIFT", driftStudyColumns] <- FALSE
    if ("DRIFT" %in% studyVarying && length(varyingDrifts) > 0) {
      stanctModel$pars[varyingDrifts, driftStudyColumns] <- TRUE
    }

    # not really necessary
    tmp1 <- which(is.na(stanctModel$pars$param)); tmp1
    tmp2 <- grep("_effect", colnames(stanctModel$pars)); tmp2
    stanctModel$pars[tmp1, tmp2] <- FALSE
    if (isTRUE(pooledRandomIntercepts)) {
      stanctModel <- .ctma_pool_phantom_covariance(stanctModel, n.latent)
    }
    stanctModel$manifesttype <- binaries
    if ( (indVarying == 'CINT') & (!(is.null(binaries.orig))) ) {
      tmp1 <- grep("_effect", colnames(stanctModel$pars)); tmp1
      tmp2 <- which(binaries.orig == 1); tmp2
      stanctModel$pars[(stanctModel$pars$matrix %in% 'CINT'), ][tmp2, tmp1] <- TRUE
    }
  } # end if ((randomIntercepts == "CINT") | (randomIntercepts == "MANIFEST") )

  locationFixed <- stanctModel$pars$matrix %in% c("CINT", "MANIFESTMEANS", "T0MEANS") &
    is.na(stanctModel$pars$param)
  stanctModel$pars$indvarying[locationFixed] <- FALSE
    .ctma_check_binary_intercepts(
    stanctModel, binaries.orig,
    process_intercepts = randomIntercepts %in% c("CINT", "MANIFEST") ||
      indVarying %in% c("CINT", "MANIFEST")
  )

  .ctmaWarnStudySpecificTwoWaves(ctmaInitFit, randomInterceptStructure)

  stanctModel <- .ctmaApplyT0MeanVariation(stanctModel, indVaryingT0)
  if (isTRUE(determinedDiffusions)) {
    determined_study_columns <- if (n.studies > 1L)
      paste0(stanctModel$TIpredNames[seq_len(n.studies - 1L)], "_effect") else character()
    determined_study_names <- sub("_effect$", "", determined_study_columns)
    determined_study_design <- if (length(determined_study_names))
      as.matrix(datalong_all[, determined_study_names, drop = FALSE]) else NULL
    if (!identical(backend, "ctsemjulia") && any(vapply(
        grep("_effect$", names(stanctModel$pars), value = TRUE),
        function(v) any(stanctModel$pars[[v]][stanctModel$pars$matrix == "DIFFUSION"] %in% TRUE), logical(1))))
      stop("Study-specific determinedDiffusions is currently validated only for backend='ctsemjulia'. Common-process determined models retain their existing backend support.", call. = FALSE)
    stanctModel <- .ctmaDeterminedDiffusionModel(stanctModel, TRUE,
      study_effect_columns = determined_study_columns,
      study_design = determined_study_design, stationaryVariance = stationaryVariance)
  }


  if (!(optimize)) {
    customPar <- FALSE

    .ctmaSay("Bayesian sampling was selected, which does require appropriate scaling of time. See the end of the summary output.", level = "note")
  }
  #} # end if (allInvModel == FALSE)


  #######################################################################################################################
  ################################################## CoTiMA Fit #########################################################
  #######################################################################################################################

  #if (allInvModel == FALSE) {
  #fitStanctModel <- suppressMessages(ctsem::ctStanFit(

  if (.ctmaShouldShowNoFitBanner(fit, backend_fit_requested)) {
    .ctmaSay("No model is fitted, only data and code are generated.", level = "note")
  }

  hessianWarning <- FALSE
  if (fit == TRUE) {
    #CoTiMAStanctArgs$optimcontrol$bootstrapUncertainty <- NULL
    #fitStanctModel <- run_ctStanFit_logged(ctsem::ctStanFit( # CHD 15.7.2026
    fitStanctModel <- .ctmaCtFitCompat(
      fit=fit,
      datalong = datalong_all,
      #ctstanmodel = stanctModel, # CHD 15.7.2026
      model = stanctModel,
      sameInitialTimes=sameInitialTimes,
      savesubjectmatrices=CoTiMAStanctArgs$savesubjectmatrices,
      stanmodeltext=CoTiMAStanctArgs$stanmodeltext,
      iter=CoTiMAStanctArgs$iter,
      intoverstates=CoTiMAStanctArgs$intoverstates,
      binomial=CoTiMAStanctArgs$binomial,
      intoverpop=CoTiMAStanctArgs$intoverpop,
      stationary=CoTiMAStanctArgs$stationary,
      plot=CoTiMAStanctArgs$plot,
      optimize=CoTiMAStanctArgs$optimize,
      optimcontrol=CoTiMAStanctArgs$optimcontrol,
      nlcontrol=CoTiMAStanctArgs$nlcontrol,
      priors=CoTiMAStanctArgs$priors, # added Aug 2023
      chains=CoTiMAStanctArgs$chains,
      forcerecompile=CoTiMAStanctArgs$forcerecompile,
      savescores=CoTiMAStanctArgs$savescores,
      gendata=CoTiMAStanctArgs$gendata,
      control=CoTiMAStanctArgs$control,
      #verbose=CoTiMAStanctArgs$verbose,
      verbose=verbose,
      warmup=.ctmaStanWarmup(CoTiMAStanctArgs),
      cores=coresToUse,
      inits=inits)

    #hessianWarning <- list(warn_hessinv = fitStanctModel$warn_hessinv,
    #                       warnings = fitStanctModel$warnings,
    #                       error= fitStanctModel$error)

    if (is.null(fitStanctModel$standata$priors)) fitStanctModel$standata$priors <- FALSE # CHD added Sep 2023

    #if (is.na(fitStanctModel$error)) {
    #  fitStanctModel <- fitStanctModel$fit # to match former fitting results w/o error handling
    fitStanctModel_summary <- summary(fitStanctModel, digits=2*digits, parmatrices=TRUE, residualcov=FALSE)
    #if (!is.null(fitStanctModel$error)) { # CHD 20.7.2026
    #  fit <- FALSE
    #  .ctmaSay("Model could not be fitted, only data and code are returned.", level = "note")
    #  hessianWarning <- list(warn_hessinv = "There was fatal fitting error - no hessian computed.",
    #                         warnings = "There was fatal fitting error - no hessian computed.",
    #                         error= fitStanctModel$error)
    #}

  }
  #saveRDS(fitStanctModel, paste0(activeDirectory, "fitStanctModel.rds"))

  #######################################################################################################################
  ####################################### Extract estimates & statistics ################################################
  #######################################################################################################################

  if (fit == TRUE) { # CHD 16. Oct 2023 (end ~line 1900)
    # CHD 22.1.2024
    if ( ( (indVarying == "MANIFEST") | (indVarying == 'CINT') ) & ( (randomIntercepts != "CINT") | (randomIntercepts != "MANIFEST") ) ) {
      e <- ctsem::ctExtract(fitStanctModel)
      # CHD 12.6.2023
      model_popsd <- fitStanctModel_summary$popsd
      (dim(model_popsd)[1] != n.latent)
      if (dim(model_popsd)[1] != n.latent) {
        model_popsd <- fitStanctModel_summary$popsd
        model_popcov_m <- round(ctsem::ctCollapse(e$popcov, 1, mean), digits = digits)
        model_popcov_sd <- round(ctsem::ctCollapse(e$popcov, 1, stats::sd), digits = digits)
        model_popcov_T <- round(ctsem::ctCollapse(e$popcov, 1, mean)/ctsem::ctCollapse(e$popcov, 1, stats::sd), digits)
        model_popcov_025 <- ctsem::ctCollapse(e$popcov, 1, function(x) stats::quantile(x, .025))
        model_popcov_50 <- ctsem::ctCollapse(e$popcov, 1, function(x) stats::quantile(x, .50))
        model_popcov_975 <- ctsem::ctCollapse(e$popcov, 1, function(x) stats::quantile(x, .975))
        # convert to correlations and do the same (array to list then list to array)
        e$popcor <- lapply(seq(dim(e$popcov)[1]), function(x) e$popcov[x , ,])
        e$popcor <- lapply(e$popcor, stats::cov2cor)
        e$popcor <- array(unlist(e$popcor), dim=c(n.latent*2, n.latent*2, length(e$popcor)))
        model_popcor_m <- round(ctsem::ctCollapse(e$popcor, 3, mean), digits = digits)
        model_popcor_sd <- round(ctsem::ctCollapse(e$popcor, 3, stats::sd), digits = digits)
        model_popcor_T <- round(ctsem::ctCollapse(e$popcor, 3, mean)/ctsem::ctCollapse(e$popcor, 3, stats::sd), digits)
        model_popcor_025 <- ctsem::ctCollapse(e$popcor, 3, function(x) stats::quantile(x, .025))
        model_popcor_50 <- ctsem::ctCollapse(e$popcor, 3, function(x) stats::quantile(x, .50))
        model_popcor_975 <- ctsem::ctCollapse(e$popcor, 3, function(x) stats::quantile(x, .975))
      }
    }

    if ( (indVarying != "MANIFEST") & (indVarying != 'CINT') & (randomIntercepts != "CINT") & (randomIntercepts != "MANIFEST") ) {
      model_popsd <- "no random Intercepts estimated"
      model_popcov_m <- model_popcov_sd <- model_popcov_T <- model_popcov_025 <- model_popcov_50 <- model_popcov_975 <- "no random intercepts estimated"
      model_popcor_m <- model_popcor_sd <- model_popcor_T <- model_popcor_025 <- model_popcor_50 <- model_popcor_975 <- "no random intercepts estimated"
    }

    if ( (randomIntercepts == "CINT") | (randomIntercepts == "MANIFEST")  ) {
      # since getparnames is not exported, I took part fo the function and replicated it here # CHD 26.1.2024
      ms <- fitStanctModel$setup$matsetup
      indices <- ms$when %in% c(0, -1) & ms$param > 0 & ms$copyrow < 1
      pars <- data.frame(parnames = ms$parname[indices], parindices = ms$param[indices])
      pars <- pars[!duplicated(pars$parnames), ]
      pars <- pars[order(pars$parindices), ]
      parNames <- pars[pars$parindices > 0, 1]

      targetCols <- grep("ov", parNames); targetCols
      targetRaws <- fitStanctModel$stanfit$rawposterior[, targetCols]
      colnames(targetRaws) <- parNames[grep("ov", parNames)]
      rawT0varTmp <- targetRaws
      # tform T0variances = random intercept covariances - just as a check that this is identical to ctmaInit
      {
        T0COVCoeff <- T0COVCoeffMean <- T0COVCoeffSD <- list()
        n.mod.values.to.plot <- length(colnames(fitStanctModel$data$tipredsdata)[1:(n.studies-1)])+1; n.mod.values.to.plot
        modPos <- 1:(n.studies-1); modPos
        TIpred.values <- matrix(fitStanctModel$data$tipredsdata[, modPos], ncol=length(modPos))
        effectCodingWeights <- unique(TIpred.values); effectCodingWeights
        #
        tmp1 <- which(!(is.na(fitStanctModel$ctstanmodelbase$pars$param))); tmp1
        tmpPars <- fitStanctModel$ctstanmodelbase$pars[tmp1,]; tmpPars
        T0varPos <- which(tmpPars$matrix == "T0VAR"); T0varPos
        # CHD 3.1.2025 correction (in case some drift have identical names)
        tmp2 <- table(tmpPars$param[1:(T0varPos[1]-1)]); tmp2
        if (length(tmp2[tmp2 >1]) > 0) T0varPos <- T0varPos - length(tmp2[tmp2 >1])
        rawT0varTmp <- fitStanctModel$stanfit$rawposterior[ , T0varPos]
        #
        tmpNames <- paste0("RI Covriances for Study No ", unlist(lapply(ctmaInitFit$studyList, function(x) x$originalStudyNo)), "."); tmpNames
        #
        TIpredEffTmp <- fitStanctModel$stanfit$transformedparsfull$TIPREDEFFECT[,T0varPos, modPos]; TIpredEffTmp
        #  n.studies should be > 2 for regular computation because otherwise there are more effectCodingWeights
        for (d in 1:nrow(effectCodingWeights)) {
          if (n.studies == 2) {
            tmp2 <- apply(TIpredEffTmp %*% t(effectCodingWeights[d, ]), 1, sum); tmp2
          } else {
            tmp2 <- apply(TIpredEffTmp %*% effectCodingWeights[d, ], 1, sum); tmp2
          }
          tmp1 <- t(apply(rawT0varTmp, 1 , function(x) x+tmp2))
          T0COVCoeff[[tmpNames[d]]] <- tmp1
        }
        tmp1a <- fitStanctModel$ctstanmodelbase$pars[, "transform"]; tmp1a
        tmp1b <- fitStanctModel$ctstanmodelbase$pars[, "param"]; tmp1b
        tmp1c <- grep("ov_", tmp1b); tmp1c
        transforms <- tmp1a[tmp1c]; transforms
        # compute tformed T0COVCoeff
        for (k in 1:(length(T0COVCoeff))) {
          counter <- 0
          for (l in 1:(n.latent^2)) {
            for (m in 1:l) {
              counter <- counter + 1
              paramTmp <- T0COVCoeff[[k]][, counter]; paramTmp
              for (p in 1:length(paramTmp)) {
                param <- paramTmp[p]
                T0COVCoeff[[k]][p , counter] <- eval(parse(text=transforms[counter])); T0COVCoeff[[k]][p, counter]
              }
            }
          }
        }
        # do the same for the average covariance ()
        counter <- 0
        T0varMean <- matrix(NA, nrow=(n.latent*(n.latent+1)+n.latent^2), ncol=length(paramTmp)); dim(T0varMean)
        for (l in 1:(n.latent^2)) {
          for (m in 1:l) {
            counter <- counter + 1
            paramTmp <- rawT0varTmp[,counter]; param
            for (p in 1:length(paramTmp)) {
              param <- paramTmp[p]; param
              T0varMean[counter, p] <- eval(parse(text=transforms[counter]))
            }
          }
        }
        # make matrices out of vector
        for (k in 1:(length(T0COVCoeff))) {
          #k <- 1
          tmpMatMean <- tmpMatSD <- matrix(NA, n.latent^2, n.latent^2)
          counter <- 0
          for (l in 1:(n.latent^2)) {
            for (m in 1:l) {
              counter <- counter + 1
              tmpMatMean[l,m] <- mean(T0COVCoeff[[k]][, counter])
              tmpMatSD[l,m] <- sd(T0COVCoeff[[k]][, counter])
            }
          }
          tmpMatMean[upper.tri(tmpMatMean, diag = TRUE)] <- t(tmpMatMean)[upper.tri(tmpMatMean, diag = TRUE)]
          tmpMatSD[upper.tri(tmpMatSD, diag = TRUE)] <- t(tmpMatSD)[upper.tri(tmpMatSD, diag = TRUE)]
          T0COVCoeffMean[[k]] <- tmpMatMean
          T0COVCoeffSD[[k]] <- tmpMatSD
        }
        # do the same vor the average matrix
        counter <- 0
        tmpMatMean <- tmpMatSD <- matrix(NA, n.latent^2, n.latent^2)
        for (l in 1:(n.latent^2)) {
          for (m in 1:l) {
            counter <- counter + 1
            tmpMatMean[l,m] <- mean(T0varMean[counter, ])
            tmpMatSD[l,m] <- mean(T0varMean[counter, ])
          }
        }
        tmpMatMean[upper.tri(tmpMatMean, diag = TRUE)] <- t(tmpMatMean)[upper.tri(tmpMatMean, diag = TRUE)]
        tmpMatSD[upper.tri(tmpMatSD, diag = TRUE)] <- t(tmpMatSD)[upper.tri(tmpMatSD, diag = TRUE)]
        T0varMeanMean <- tmpMatMean
        T0varMeanSD <- tmpMatSD
      }
      #T0varMeanMean

      model_popsd <- "Random intercepts were estimated per primary study. It is recommended to compare them with ctmaInit results to ensure the present results are accurate. Currently, thes should correspond to the rawpopcovbase-slot in the ctsem fit object"
      model_popcov_m <- T0COVCoeffMean
      model_popcov_sd <- T0COVCoeffSD
    } # end if (randomIntercepts == TRUE)...

    fitStanctModel_summary <- .ctmaPointSummary(fitStanctModel_summary,
      fitStanctModel,pointEstimate,optimize,priors)
    # account for changes in ctsem 3.4.1
    if ("matrix" %in% colnames(fitStanctModel_summary$parmatrices)) ctsem341 <- TRUE else ctsem341 <- FALSE
    tmpMean <- match(.ctmaPointColumn(fitStanctModel_summary$parmatrices,pointEstimate,optimize),colnames(fitStanctModel_summary$parmatrices)); tmpMean
    tmpSd <- match(.ctmaStatColumn(fitStanctModel_summary$parmatrices,"sd"),colnames(fitStanctModel_summary$parmatrices)); tmpSd
    Tvalues <- .ctmaPointQuotient(fitStanctModel_summary$parmatrices,pointEstimate); Tvalues
    invariantDrift_Coeff <- cbind(fitStanctModel_summary$parmatrices, Tvalues); invariantDrift_Coeff
    invariantDrift_Coeff[, tmpMean:(dim(invariantDrift_Coeff)[2])] <- round(invariantDrift_Coeff[, tmpMean:(dim(invariantDrift_Coeff)[2])], digits); invariantDrift_Coeff

    # (create & ) re-label rownames
    {
      if (ctsem341 == TRUE) {
        tmp1 <- which(invariantDrift_Coeff[, "matrix"] == "DRIFT"); tmp1
        #if ( (randomIntercepts == TRUE) | (randomIntercepts == "MANIFEST") ) {
        if ( (randomIntercepts == "CINT") | (randomIntercepts == "MANIFEST") ) {
          tmp1 <- tmp1[which( (invariantDrift_Coeff[tmp1, "row"] <= n.latent) & (invariantDrift_Coeff[tmp1, "col"] <= n.latent) )]; tmp1
        }
        # replace row numbers by newly created names
        rownames(invariantDrift_Coeff) <- paste0(invariantDrift_Coeff[, c("matrix")], "_",
                                                 invariantDrift_Coeff[, c("row")], "_",
                                                 invariantDrift_Coeff[, c("col")])
      } else {
        tmp1 <- which(rownames(invariantDrift_Coeff) == "DRIFT"); tmp1
      }
      rownames(invariantDrift_Coeff)[tmp1] <- driftFullNames; invariantDrift_Coeff
      # relabel if param is invariant
      tmp2 <- which(rownames(invariantDrift_Coeff) %in% invariantDriftNames); tmp2
      tmp3 <- paste0("DRIFT ", rownames(invariantDrift_Coeff)[tmp2] , " (invariant)"); tmp3
      rownames(invariantDrift_Coeff)[tmp2] <- tmp3; invariantDrift_Coeff
      # relabel if param is equal
      tmp2b <- which(rownames(invariantDrift_Coeff) %in% equalDriftNames); tmp2b
      if (length(tmp2b) > 0) {
        tmp3b <- paste0("DRIFT ", rownames(invariantDrift_Coeff)[tmp2b] , " (equal)"); tmp3b
        rownames(invariantDrift_Coeff)[tmp2b] <- tmp3b; invariantDrift_Coeff
      }

      tmp4 <- tmp1[which(!(tmp1 %in% tmp2))]; tmp4 # change to "DRIFT " for later extraction
      rownames(invariantDrift_Coeff)[tmp4] <- paste0("DRIFT ", driftFullNames[which(!(tmp1 %in% tmp2))]); invariantDrift_Coeff

      if (allInvModel == TRUE) {
        tmp5 <- (grep("DIFFUSIONcov", rownames(invariantDrift_Coeff))); tmp5
        tmp6 <- (grep("asymDIFFUSIONcov", rownames(invariantDrift_Coeff))); tmp6
        targetRows <- tmp5[which(!(tmp5 %in% tmp6))]; targetRows
        rownames(invariantDrift_Coeff)[targetRows] <- paste0(rownames(invariantDrift_Coeff)[targetRows], " (invariant)")

        targetRows <- (grep("T0cov", rownames(invariantDrift_Coeff))); targetRows
        rownames(invariantDrift_Coeff)[targetRows] <- paste0(rownames(invariantDrift_Coeff)[targetRows], " (invariant)")

        targetRows <- (grep("T0MEANS", rownames(invariantDrift_Coeff))); targetRows
        rownames(invariantDrift_Coeff)[targetRows] <- paste0(rownames(invariantDrift_Coeff)[targetRows], " (invariant)")

        targetRows <- (grep("MANIFESTMEANS", rownames(invariantDrift_Coeff))); targetRows
        rownames(invariantDrift_Coeff)[targetRows] <- paste0(rownames(invariantDrift_Coeff)[targetRows], " (invariant)")
      }

    }

    # extract fit
    invariantDrift_Minus2LogLikelihood  <- -2*fitStanctModel_summary$loglik; invariantDrift_Minus2LogLikelihood
    invariantDrift_estimatedParameters  <- fitStanctModel_summary$npars; invariantDrift_estimatedParameters
    invariantDrift_df <- "deprecated"

    # extract params
    {
      #model_Drift_Coef <- invariantDrift_Coeff[(grep("DRIFT ", rownames(invariantDrift_Coeff))), tmpMean]; model_Drift_Coef
      model_Drift_Coef <- invariantDrift_Coeff[(grep("DRIFT ", rownames(invariantDrift_Coeff))), tmpMean, drop=FALSE]; model_Drift_Coef
      if (!is.null(dim(model_Drift_Coef))) model_Drift_Coef <- model_Drift_Coef[,1]
      tmp <- grep("DRIFT ", rownames(invariantDrift_Coeff)); tmp
      names(model_Drift_Coef) <- rownames(invariantDrift_Coeff)[tmp]; model_Drift_Coef

      model_Diffusion_Coef <- invariantDrift_Coeff[(rownames(invariantDrift_Coeff) == "DIFFUSIONcov"), tmpMean]; model_Diffusion_Coef
      if (length(model_Diffusion_Coef) < 1) {
        model_Diffusion_Coef <- invariantDrift_Coeff[invariantDrift_Coeff[, "matrix"] == "DIFFUSIONcov",  tmpMean, drop=FALSE]; model_Diffusion_Coef
      } else {
        model_Diffusion_Coef <- c(OpenMx::vech2full(model_Diffusion_Coef)); model_Diffusion_Coef
      }
      if (!is.null(dim(model_Diffusion_Coef))) model_Diffusion_Coef <- model_Diffusion_Coef[,1]
      #model_Diffusion_Coef

      #if ( (randomIntercepts == TRUE) |  (randomIntercepts == "MANIFEST") ) {
      if ( (randomIntercepts == "CINT") |  (randomIntercepts == "MANIFEST") ) {
        tmp <- which(model_Diffusion_Coef != 0)
        model_Diffusion_Coef <- model_Diffusion_Coef[tmp]
        names(model_Diffusion_Coef) <- diffFullNames[tmp]; model_Diffusion_Coef
      } else {
        names(model_Diffusion_Coef) <- diffFullNames; model_Diffusion_Coef
      }

      model_T0var_Coef <- invariantDrift_Coeff[(rownames(invariantDrift_Coeff) == "T0VAR"), 3]; model_T0var_Coef
      if (length(model_T0var_Coef) < 1) {
        model_T0var_Coef <- invariantDrift_Coeff[invariantDrift_Coeff[, "matrix"] == "T0cov",  tmpMean, drop=FALSE]; model_T0var_Coef
      } else {
        model_T0var_Coef <- c(OpenMx::vech2full(model_T0var_Coef)); model_T0var_Coef
      }
      if (!is.null(dim(model_T0var_Coef))) model_T0var_Coef <- model_T0var_Coef[,1]

      if ( (randomIntercepts == "CINT") |  (randomIntercepts == "MANIFEST") ) model_T0var_Coef <- c(T0varMean[1:n.latent, 1:n.latent])
      names(model_T0var_Coef) <- driftFullNames; model_T0var_Coef
    }


    ## moderator effects
    modTI_Coeff <- NULL
    if (n.moderators > 0) {
      rows <- .ctmaTipredSummaryRows(rownames(fitStanctModel_summary$tipreds), modTIs)
      modTI_Coeff <- fitStanctModel_summary$tipreds[rows, , drop = FALSE]
      Tvalues <- .ctmaPointQuotient(modTI_Coeff,pointEstimate)
      modTI_Coeff <- round(cbind(modTI_Coeff, Tvalues), digits)

      # re-label
      # CHD 13.1.2025
      if(is.null(mod.names)) mod.names <- "unnamed moderator"
      if (mod.type == "cont") {
        counter <- 0
        for (i in modTIs) {
          counter <- counter + 1
          targetNamePart <- paste0("^tip_", modTIs[counter], "(?=_)")
          rownames(modTI_Coeff) <- sub(targetNamePart, paste0(mod.names[counter], "_on_"),
                                       rownames(modTI_Coeff), perl = TRUE)
        }
      }

      if (mod.type == "cat") {
        counter <- 0
        modNameCounter <- 1
        for (j in modTIs) {
          if (n.moderators == 1) unique.mod.tmp <- unique.mod else unique.mod.tmp <- unique.mod[[counter+1]]
          if (!(is.null(catsToCompare))) {
            origCats <- c(unique.mod.tmp[1:2] + moderatorGroupsOffset, unique.mod.tmp[-c(1:2)]); origCats
          } else {
            origCats <- unique.mod.tmp
          }
          for (i in 1:(length(unique.mod.tmp)-1)) {
            counter <- counter + 1; counter
            current.mod.names <- mod.names[modNameCounter]; current.mod.names
            targetNamePart <- paste0("^tip_", modTIs[i], "(?=_)")
            rownames(modTI_Coeff) <- sub(targetNamePart,
              paste0(origCats[counter+1], "  (category value) of ", mod.names[modNameCounter], "_on"),
              rownames(modTI_Coeff), perl = TRUE)
          }
          counter <- 0
          modNameCounter <- modNameCounter + 1
        }
      }
      #}
      # eliminate z
      modTI_Coeff[, "z"] <- NULL; modTI_Coeff
    }

    ## cluster effects
    if (!(is.null(cluster))) {
      cluster.specific.effect <- matrix(NA, clusCounter, n.latent^2)
      tmp <- grep("DRIFT ", rownames(invariantDrift_Coeff)); tmp
      colnames(cluster.specific.effect) <- rownames(invariantDrift_Coeff)[tmp]; cluster.specific.effect
      rownames(cluster.specific.effect) <- paste0("Cluster No. ", seq(1,clusCounter, 1)); cluster.specific.effect
      rows <- .ctmaTipredSummaryRows(rownames(fitStanctModel_summary$tipreds), clusTIs)
      clusTI_Coeff <- fitStanctModel_summary$tipreds[rows, , drop = FALSE]
      Tvalues <- .ctmaPointQuotient(clusTI_Coeff,pointEstimate)
      clusTI_Coeff <- round(cbind(clusTI_Coeff, Tvalues), digits)
      # re-label
      targetCluster <- which(table(cluster) > 1); targetCluster
      for (i in 1:clusCounter) {
        #i <- 2
        targetNamePart <- paste0("^tip_", clusTIs[i], "(?=_)")
        rownames(clusTI_Coeff) <- sub(targetNamePart, paste0("Cluster_", targetCluster[i], "_on_"),
                                      rownames(clusTI_Coeff), perl = TRUE)
        for (j in 1:length(driftNames)) {
          if (driftNames[j] != 0) {
            tmp0 <- driftNames[j]; tmp0
            tmp0 <- gsub(" \\(invariant\\)", "", tmp0); tmp0
            tmp1 <- grep(tmp0, rownames((clusTI_Coeff))); tmp1
            tmp2 <- grep(tmp0, names((model_Drift_Coef))); tmp2
            # CHD changed 7.6.2023
            cluster.specific.effect[i,j] <- round(model_Drift_Coef[tmp2] + clusTI_Coeff[tmp1[i], 1] * cluster.weights[i, 2], digits)
          }
        }
      }
    } else {
      clusTI_Coeff <- NULL
    }

    if (ctsem341 == TRUE) invariantDrift_Coeff[, "matrix"] <- NULL

    ### Numerically compute Optimal Time lag sensu Dormann & Griffin (2015)
    if (ctsem341 == TRUE) {
      driftMatrix <- matrix(model_Drift_Coef, n.latent, n.latent, byrow=TRUE); driftMatrix # byrow set because order is different compared to mx model
    } else {
      driftMatrix <- matrix(model_Drift_Coef, n.latent, n.latent, byrow=FALSE); driftMatrix # byrow set because order is different compared to mx model
    }

    if (length(invariantDriftNames) == length(driftNames)) {
      if (is.list(driftMatrix)) {
        tmpDriftMatrix <- matrix(unlist(driftMatrix) * scaleTime, n.latent, n.latent)
      } else {
        tmpDriftMatrix <- driftMatrix * scaleTime
      }
      # One numerical core for both backends: the native path calls the same
      # helper (R/ctmaNativeOTL.R), so the two rules cannot drift apart. The
      # latent names label the cells of the returned matrices.
      point <- .ctmaOptimalTimeLag(tmpDriftMatrix, usedTimeRange, n.latent, digits,
                                   latentNames = latentNames)
      optimalCrossLag <- point$optimalCrossLag
      maxCrossEffect <- point$maxCrossEffect
    } else {
      optimalCrossLag <- "Drift Matrix is only partially invariant. (Generalizable) optimal intervall cannot be computed."
      maxCrossEffect <- "Drift Matrix is only partially invariant. (Generalizable) Largest effects cannot be computed."
    }

    # CHD 12.7.23
    if (length(invariantDriftNames) == length(driftNames))  {
      optimalCrossLag_scaledTime <- optimalCrossLag * scaleTime
    } else {
      optimalCrossLag_scaledTime <- 'Not available for this model.'
    }

    #######################################################################################################################


    meanDeltas <- mean(ctmaInitFit$statisticsList$allDeltas, na.rm=TRUE); meanDeltas
    largeDelta <- which(ctmaInitFit$statisticsList$allDeltas >= meanDeltas); largeDelta
    tmp1 <- table(ctmaInitFit$statisticsList$allDeltas[largeDelta]); tmp1
    tmp2 <- which(names(tmp1) == (max(as.numeric(names(tmp1))))); tmp2
    suggestedScaleTime <- as.numeric(names(tmp1[tmp2])); suggestedScaleTime
    suggestedScaleTime <- round(suggestedScaleTime, digits); suggestedScaleTime
    message <- c()
    if ((meanDeltas * scaleTime) > 3) { #
      tmp2 <- paste0("Mean time interval was ", meanDeltas, "."); tmp2
      tmp3 <- paste0("scaleTime=1/", suggestedScaleTime); tmp3
      tmp4 <- paste0("It is recommended to fit the model again using the arguments ", tmp3, " and customPar=FALSE. "); tmp4
      message <- paste(tmp2, tmp4, "If the model fit (-2ll) is better (lower), continue using, e.g.,", tmp3, "in all subsequent models.", collapse="\n"); message
    }



    if (ctsem341 == TRUE) { # new 8.7.2022
      tmp1 <- grep("CINT", fitStanctModel_summary$parmatrices[,"matrix"]); tmp1
      tmp2 <- grep("asym", fitStanctModel_summary$parmatrices[,"matrix"]); tmp2
      tmp3 <- grep("dt", fitStanctModel_summary$parmatrices[,"matrix"]); tmp3
      tmp4 <- tmp1[(tmp1 %in% c(tmp2, tmp3)) == FALSE]; tmp4
      model_Cint_Coef <- fitStanctModel_summary$parmatrices[tmp4, 4]; model_Cint_Coef
    } else {
      tmp1 <- grep("CINT", rownames(fitStanctModel_summary$parmatrices)); tmp1
      tmp2 <- grep("asym", rownames(fitStanctModel_summary$parmatrices)); tmp2
      tmp3 <- grep("dt", rownames(fitStanctModel_summary$parmatrices)); tmp3
      tmp4 <- tmp1[(tmp1 %in% c(tmp2, tmp3)) == FALSE]; tmp4
      model_Cint_Coef <- fitStanctModel_summary$parmatrices[tmp4, 3]; model_Cint_Coef
    }

    if (!(is.null(cluster))) {
      clus.effects=list(effects=clusTI_Coeff, weights=cluster.weights, sizes=cluster.sizes,
                        cluster.specific.effect=cluster.specific.effect, note=cluster.note)
    } else {
      clus.effects <- NULL
    }

    if (is.null(primaryStudyList)) primaryStudies <- ctmaInitFit$primaryStudyList else primaryStudies <- primaryStudyList

    if (is.null(scaleTime)) scaleTime2 <- 1 else scaleTime2 <- scaleTime

    if (!(is.null(scaleTime))) {
      model_Drift_Coef_original_time_scale <- model_Drift_Coef * scaleTime
      model_Diffusion_Coef_original_time_scale <- model_Diffusion_Coef * scaleTime
      if (!(is.null(modTI_Coeff))) {
        modTI_Coeff_original_time_scale <- modTI_Coeff * scaleTime
        modTI_Coeff_original_time_scale[, "Tvalues"] <- modTI_Coeff[, "Tvalues"]
      } else {
        modTI_Coeff_original_time_scale <- NULL
      }
      if (!(is.null(clusTI_Coeff))) {
        clusTI_Coeff_original_time_scale <- clusTI_Coeff * scaleTime
        clusTI_Coeff_original_time_scale[, "Tvalues"] <- clusTI_Coeff[, "Tvalues"]
      } else {
        clusTI_Coeff_original_time_scale <- NULL
      }
      tmp1<- invariantDrift_Coeff
      tmp2 <- grep("toV", rownames(tmp1))
      tmp3 <- grep("DIFFUSIONcov", rownames(tmp1))
      tmp4 <- grep("asym", rownames(tmp1))
      tmp3 <- tmp3[!(tmp3%in% tmp4)]
      tmp1 <- tmp1[c(tmp2, tmp3),]
      tmp1[, c("Mean", "sd", "2.5%", "50%", "97.5%")] <- tmp1[, c("Mean", "sd", "2.5%", "50%", "97.5%")] * scaleTime
      estimates_original_time_scale <- tmp1
      mod_effects_original_time_scale <- modTI_Coeff_original_time_scale
      if (!(is.null(clusTI_Coeff))) {
        clus_effects_original_time_scale <- round(clusTI_Coeff_original_time_scale, digits)
      } else {
        clus_effects_original_time_scale <- NULL
      }
    } else {
      model_Drift_Coef_original_time_scale <- round(model_Drift_Coef, digits); model_Drift_Coef_original_time_scale
      model_Diffusion_Coef_original_time_scale <- round(model_Diffusion_Coef, digits); model_Diffusion_Coef_original_time_scale
      if (!(is.null(modTI_Coeff))) { # new 9.7.20222
        modTI_Coeff_original_time_scale <- round(modTI_Coeff, digits)
        mod_effects_original_time_scale <- round(modTI_Coeff, digits)  # doubled (why?)
      } else {
        modTI_Coeff_original_time_scale <- NULL
        mod_effects_original_time_scale <- NULL
      }

      { # new 8.7.2022
        tmp1<- invariantDrift_Coeff
        tmp2 <- grep("toV", rownames(tmp1))
        tmp3 <- grep("DIFFUSIONcov", rownames(tmp1))
        tmp4 <- grep("asym", rownames(tmp1))
        tmp3 <- tmp3[!(tmp3%in% tmp4)]
        tmp1 <- tmp1[c(tmp2, tmp3),]
        tmp1[, c("Mean", "sd", "2.5%", "50%", "97.5%")] <- tmp1[, c("Mean", "sd", "2.5%", "50%", "97.5%")] * 1
        estimates_original_time_scale <- round(tmp1, digits)
      }
      clus_effects_original_time_scale <- NULL
      if (!(is.null(clusTI_Coeff))) {
        clusTI_Coeff_original_time_scale <- round(clusTI_Coeff, digits)
      } else {
        clusTI_Coeff_original_time_scale <- NULL
      }
    }

    # new 18.12.2023
    DRIFTCoeff <- list()
    DRIFTCoeffMean <- DRIFTCoeffSD <- DRIFTCoeff025 <- DRIFTCoeff500 <- DRIFTCoeff975 <- list()
    WEC_estimates_original_time_scale <- list()
    if (identical(studyCoding, "weighted") && "DRIFT" %in% studyVarying) {
      n.mod.values.to.plot <- length(colnames(fitStanctModel$data$tipredsdata)[1:(n.studies-1)])+1; n.mod.values.to.plot
      modPos <- 1:(n.studies-1); modPos
      TIpred.values <- matrix(fitStanctModel$data$tipredsdata[, modPos], ncol=length(modPos))
      effectCodingWeights <- unique(TIpred.values); effectCodingWeights
      #
      tmp1 <- which(!(is.na(fitStanctModel$ctstanmodelbase$pars$param))); tmp1
      tmpPars <- fitStanctModel$ctstanmodelbase$pars[tmp1,]; tmpPars
      driftPos <- which(tmpPars$matrix == "DRIFT"); driftPos
      rawDriftTmp <- fitStanctModel$stanfit$rawposterior[ , driftPos]
      #
      tmpNames <- paste0("Drift for Study No ", unlist(lapply(ctmaInitFit$studyList, function(x) x$originalStudyNo)), "."); tmpNames
      #
      TIpredEffTmp <- fitStanctModel$stanfit$transformedparsfull$TIPREDEFFECT[,driftPos, modPos]; TIpredEffTmp

      # CHD 28.8.2025 use raw TIpredEffects: determine which drift-related TI effects are TRUE
      skip <- 1
      if (skip == 1) {
        #fitStanctModel$ctstanmodelbase$pars
        tmp3 <- length(which(!(is.na(fitStanctModel$ctstanmodelbase$pars$param)) == TRUE)); tmp3 #
        tmp3b <- length(which(fitStanctModel$ctstanmodelbase$pars$indvarying == TRUE)); tmp3b #
        targetCols <- grep("_eff", colnames(fitStanctModel$ctstanmodelbase$pars)); targetCols
        tmpMat1 <- fitStanctModel$ctstanmodelbase$pars[which(!(is.na(fitStanctModel$ctstanmodelbase$pars$param)) == TRUE),
                                                       c(4, targetCols)]; tmpMat1
        targetEffects <- c()
        counter <- 0
        for (r in 1:nrow(tmpMat1)) { # col 1 is param name and left out
          for (c in 2:ncol(tmpMat1)) {
            counter <- counter + 1
            if ((tmpMat1[r,c] == TRUE) & # if TI effect is estimate
                (length(grep("to", tmpMat1[r,1])) > 0) & # if it is for drift
                (c <= n.studies)  # if it not for moderators - only for study dummies
            ) targetEffects <- c(targetEffects, counter)
            if (tmpMat1[r,c] == FALSE) counter <- counter - 1
          }
        }
        targetEffects + tmp3 + (tmp3b*(tmp3b-1))/2
        targetEffects <- targetEffects + tmp3 + (tmp3b*(tmp3b-1))/2 + 0; targetEffects
        TIpredEffAllTmp <- fitStanctModel$stanfit$rawposterior[,targetEffects]

        tmp <- array(NA, dim = c(nrow(TIpredEffAllTmp), n.latent^2, ncol(TIpredEffAllTmp)/(n.latent^2)))
        for (i1 in 1:dim(tmp)[2]) {
          #i1 <- 1
          startPoint <- (i1-1) * (n.studies-1) + 1; startPoint
          endPoint <- startPoint + (n.studies-1) - 1; endPoint
          tmp[ ,i1,] <- TIpredEffAllTmp[, startPoint:endPoint]
        }
        TIpredEffAllTmp <- tmp
      }

      if (skip == 0) {
        for (d in 1:nrow(effectCodingWeights)) {
          tmp2 <- apply(TIpredEffTmp %*% effectCodingWeights[d, ], 1, sum); tmp2
          tmp1 <- t(apply(rawDriftTmp , 1 , function(x) x + tmp2))
          DRIFTCoeff[[tmpNames[d]]] <- tmp1
        }
      }

      if (skip == 1) {
        for (d in 1:nrow(effectCodingWeights)) {
          tmp2 <- apply(TIpredEffAllTmp, 1, function(x) x %*% effectCodingWeights[d, ])
          if (!is.null(dim(tmp2))) {
            tmp2 <- aperm(tmp2, c(2,1))
            tmp1 <- tmp2 + rawDriftTmp
            DRIFTCoeff[[tmpNames[d]]] <- tmp1
          } else {
            tmp1 <- tmp2 + rawDriftTmp
            # CHD changes 10.8.26
            tmp1 <- matrix(tmp1, ncol=1); str(tmp1)
            DRIFTCoeff[[tmpNames[d]]] <- tmp1
          }
        }
      }

      #
      tmp1a <- fitStanctModel$ctstanmodelbase$pars[, "transform"]; tmp1a
      tmp1b <- fitStanctModel$ctstanmodelbase$pars[, "param"]; tmp1b
      tmp1c <- tmp1b %in% driftNames; tmp1c
      transforms <- tmp1a[tmp1c]; transforms
      #
      # compute tformed drift effects
      # DRIFTCoeffBackup <- DRIFTCoeff
      for (k in 1:(length(DRIFTCoeff))) {
        #k < 1
        counter <- 0
        for (l in 1:(n.latent)) {
          #l <- 1
          for (m in 1:(n.latent)) {
            #m <- 1
            counter <- counter + 1
            #paramTmp <- DRIFTCoeff[[k]][, counter]; paramTmp
            #(!is.null(dim(DRIFTCoeff[[k]])))
            if (!is.null(dim(DRIFTCoeff[[k]]))) {
              #str(DRIFTCoeff[[k]])
              paramTmp <- DRIFTCoeff[[k]][, counter]; paramTmp
              for (p in 1:length(paramTmp)) {
                param <- paramTmp[p]; param
                eval(parse(text=transforms[counter]))
                DRIFTCoeff[[k]][p , counter] <- eval(parse(text=transforms[counter]))
              }
              DRIFTCoeff[[k]][, counter] <- DRIFTCoeff[[k]][ ,counter] * scaleTime2
            } else {
              paramTmp <- DRIFTCoeff[[k]][counter]; paramTmp
              param <- paramTmp
              DRIFTCoeff[[k]][counter] <- eval(parse(text=transforms[counter]))
            }
          }
        }
      }
      #mean(DRIFTCoeff[[1]])

      for (p in 1:length(DRIFTCoeff)) {
        #p <- 1
        WEC_estimates_original_time_scale[[p]] <- estimates_original_time_scale[1:(n.latent^2),]
        WEC_estimates_original_time_scale[[p]][, 3:8] <- NA

        #str(DRIFTCoeff[[p]])
        if (!is.matrix(DRIFTCoeff[[p]])) DRIFTCoeff[[p]] <- matrix(DRIFTCoeff[[p]], nrow=length(DRIFTCoeff[[p]]), ncol=1)
        #apply(DRIFTCoeff[[p]], 2, mean)

        DRIFTCoeffMean[[p]] <- matrix(apply(DRIFTCoeff[[p]], 2, mean), n.latent, n.latent, byrow=T)
        DRIFTCoeffSD[[p]] <- matrix(apply(DRIFTCoeff[[p]], 2, sd), n.latent, n.latent, byrow=T)
        #model_popcov_025 <- ctsem::ctCollapse(e$popcov, 1, function(x) stats::quantile(x, .025))
        DRIFTCoeff025[[p]] <- matrix(apply(DRIFTCoeff[[p]], 2, function(x) stats::quantile(x, .025)), n.latent, n.latent, byrow=T)
        DRIFTCoeff500[[p]] <- matrix(apply(DRIFTCoeff[[p]], 2, function(x) stats::quantile(x, .500)), n.latent, n.latent, byrow=T)
        DRIFTCoeff975[[p]] <- matrix(apply(DRIFTCoeff[[p]], 2, function(x) stats::quantile(x, .975)), n.latent, n.latent, byrow=T)

        #print(round(c(DRIFTCoeffMean[[p]]), digits))

        WEC_estimates_original_time_scale[[p]][, 3] <- round(c(t(DRIFTCoeffMean[[p]])), digits)
        WEC_estimates_original_time_scale[[p]][, 4] <- round(c(t(DRIFTCoeffSD[[p]])), digits)
        WEC_estimates_original_time_scale[[p]][, 5] <- round(c(t(DRIFTCoeff025[[p]])), digits)
        WEC_estimates_original_time_scale[[p]][, 6] <- round(c(t(DRIFTCoeff500[[p]])), digits)
        WEC_estimates_original_time_scale[[p]][, 7] <- round(c(t(DRIFTCoeff975[[p]])), digits)
        WEC_estimates_original_time_scale[[p]][, 8] <- round(c(t(DRIFTCoeffMean[[p]])) / c(t(DRIFTCoeffSD[[p]])), digits)

      }
    } # end weighted DRIFT reconstruction

    if ( (randomIntercepts == "CINT") | (randomIntercepts == "MANIFEST") ) {
      randomIntercepts <- list(popsd=model_popsd,
                               popcov_mean=model_popcov_m,
                               popcov_sd=model_popcov_sd)
      # move T0Means of phantom latents to cints
      tmp1 <- grep("T0MEAN", rownames(invariantDrift_Coeff)); tmp1
      tmp1 <- tmp1[(n.latent+1):(n.latent^2)]; tmp1
      tmp1 <- invariantDrift_Coeff[tmp1, ]; tmp1
      tmp2 <- grep("CINT", rownames(invariantDrift_Coeff)); tmp2
      invariantDrift_Coeff[tmp2[1:n.latent],] <- tmp1
      # delete irrelevant rows
      toDelete <- c()
      for (i in (n.latent+1):(n.latent^2)) {
        toDelete <- c(toDelete, grep(i, rownames(invariantDrift_Coeff)))
      }
      invariantDrift_Coeff <- invariantDrift_Coeff[-toDelete, ]
      toDelete <- c()
      for (i in (n.latent+1):(n.latent^2)) {
        toDelete <- c(toDelete, grep(i, rownames(estimates_original_time_scale)))
      }
      estimates_original_time_scale <- estimates_original_time_scale[-toDelete, ]
    } else {
      if ( (indVarying == 'CINT') | (indVarying == "MANIFEST")  | (indVarying != FALSE)){
        randomIntercepts <- list(note1="Covariances are time-scaled, correlations are unaffected by time scale.",
                                 note2="Undo time-scaling by multiplying the LR parts by (1/scaleTime)^2, and the LL and UR part by (1/scaleTime).",
                                 popsd=model_popsd,
                                 popcov_mean=model_popcov_m, model_popcov_sd=model_popcov_sd,
                                 model_popcov_T=model_popcov_T, model_popcov_025=model_popcov_025,
                                 model_popcov_50=model_popcov_50, model_popcov_975=model_popcov_975,
                                 popcor_mean=model_popcor_m, model_popcor_sd=model_popcor_sd,
                                 model_popcor_T=model_popcor_T, model_popcor_025=model_popcor_025,
                                 model_popcor_50=model_popcor_50, model_popcor_975=model_popcor_975)
      } else {
        randomIntercepts <- "Not estimated."
      }
    }

    results <- list(
      plot.type="drift",  model.type=type,
      n.studies=1,
      n.latent=n.latent,
      n.moderators=length(mod.number),
      studyList=ctmaInitFit$studyList,
      studyFitList=fitStanctModel,
      data=datalong_all,
      statisticsList=ctmaInitFit$statisticsList,
      argumentList=list(ctmaInitFit=ctmaInitFitName,
                        primaryStudyList=primaryStudies,
                        cluster=cluster,
                        activeDirectory=activeDirectory,

                        digits=digits,
                        drift=drift,
                        invariantDrift=invariantDrift,
                        moderatedDrift=moderatedDrift,
                        equalDrift=equalDrift,
                        ind.mod.names=ind.mod.names,
                        ind.mod.number=ind.mod.number,
                        ind.mod.type=ind.mod.type,
                        mod.number=mod.number,
                        mod.type=mod.type,
                        mod.names=mod.names,
                        indVarying=indVaryingSettings,
                        coresToUse=coresToUse,
                        scaleTI=scaleTI,
                        scaleMod=scaleMod,
                        transfMod=transfMod,
                        sameInitialTimes=sameInitialTimes,
                        scaleClus=scaleClus,
                        scaleTime=scaleTime,
                        optimize=optimize,
                        #nopriors=nopriors,
                        finishsamples=finishsamples,
                        iter=iter,
                        chains=chains,
                        verbose=verbose,
                        allInvModel=allInvModel,
                        customPar=customPar,
                        inits=inits,
                        modsToCompare=modsToCompare,
                        catsToCompare=catsToCompare,
                        driftsToCompare=driftsToCompare,
                        useSampleFraction=useSampleFraction,
                        T0means=T0means,
                        manifestMeans=manifestMeans,
                        manifestVars=manifestVarsParams,
                        WEC=WEC,
                        studyCoding=studyCoding,
                        studyVarying=studyVarying,
                        randomIntercepts=randomInterceptsSettings,
                        randomInterceptStructure=randomInterceptStructure,
                        CoTiMAStanctArgs=CoTiMAStanctArgs,
                        backend=backend,
                        backendArgs=resolved_backend_args,
                        T0var=T0var,
                        priors=priors,
                        binaries=binaries,
                        T0var=T0var,
                        cint=cint,
                        indVaryingT0=indVaryingT0,
                        fit=fit
      ),
      modelResults=list(DRIFToriginal_time_scale=model_Drift_Coef_original_time_scale,
                        DIFFUSIONoriginal_time_scale=model_Diffusion_Coef_original_time_scale,
                        T0VAR=model_T0var_Coef,
                        CINT=model_Cint_Coef,
                        MOD=modTI_Coeff_original_time_scale,
                        CLUS=clusTI_Coeff_original_time_scale,
                        DRIFT=model_Drift_Coef, DIFFUSION=model_Diffusion_Coef,
                        DRIFTCoeffViaWECMean=DRIFTCoeffMean,
                        DRIFTCoeffViaWECSD=DRIFTCoeffSD),
      ctModel = fitStanctModel$ctstanmodelbase,
      parameterNames=ctmaInitFit$parameterNames,
      invariantDrift=invariantDrift,
      summary=list(model="Model name not specified", # paste(invariantDrift, "unequal but invariant across samples", collapse=" "),
                   scaledTime=scaleTime2,
                   estimates=invariantDrift_Coeff,
                   # changed 17. Aug. 2022
                   randomIntercepts=randomIntercepts,
                   minus2ll= invariantDrift_Minus2LogLikelihood,
                   n.parameters = invariantDrift_estimatedParameters,
                   opt.lag.orig.time = optimalCrossLag,
                   opt.lag.scaled.time = optimalCrossLag_scaledTime,
                   max.effects = maxCrossEffect,
                   clus.effects=clus.effects,
                   mod.effects=modTI_Coeff,
                   message=message,
                   estimates_original_time_scale =estimates_original_time_scale,
                   mod_effects_original_time_scale=mod_effects_original_time_scale,
                   clus_effects_original_time_scale=clus_effects_original_time_scale,
                   WEC_estimates_original_time_scale=WEC_estimates_original_time_scale)#,
                   #ProblemWithHessianEstimation=hessianWarning)
      # excel workbook is added later
    )

  } #end if (fit == TRUE)


  if (fit == FALSE) {
    #if (hessianWarning[[1]] == FALSE) {
      results <- list(summary=c(
                        "No model was fitted, only data and code were generated. See $data, $ctModel, and $ctModelText.",
                        "To reconstruct the model from the generated R code, use eval(parse(text = your_result$ctModelText))."
                      ),
                      data = datalong_all,
                      ctModel = stanctModel,
                      ctModelText = .ctmaModelText(stanctModel),
                      studyList = ctmaInitFit$studyList,
                      emprawList = ctmaInitFit$emprawList,
                      # The interval and sample-size metadata must reach the
                      # caller for backend fits as well. ctmaPlot() derives the
                      # discrete-time axis from it, and without it a pooled
                      # backend fit could not be plotted at all.
                      statisticsList = ctmaInitFit$statisticsList,
                      argumentList = list(
                        ctmaInitFit = ctmaInitFitName,
                        primaryStudyList = if (is.null(primaryStudyList)) {
                          ctmaInitFit$primaryStudyList
                        } else {
                          primaryStudyList
                        },
                        cluster = cluster,
                        activeDirectory = activeDirectory,

                        digits = digits,
                        drift = drift,
                        invariantDrift = invariantDrift,
                        moderatedDrift = moderatedDrift,
                        equalDrift = equalDrift,
                        ind.mod.names = ind.mod.names,
                        ind.mod.number = ind.mod.number,
                        ind.mod.type = ind.mod.type,
                        mod.number = mod.number,
                        mod.type = mod.type,
                        mod.names = mod.names,
                        indVarying = indVaryingSettings,
                        coresToUse = coresToUse,
                        scaleTI = scaleTI,
                        scaleMod = scaleMod,
                        transfMod = transfMod,
                        fit = FALSE,
                        sameInitialTimes = sameInitialTimes,
                        scaleClus = scaleClus,
                        scaleTime = scaleTime,
                        optimize = optimize,
                        finishsamples = finishsamples,
                        iter = iter,
                        chains = chains,
                        verbose = verbose,
                        allInvModel = allInvModel,
                        customPar = customPar,
                        inits = inits,
                        modsToCompare = modsToCompare,
                        catsToCompare = catsToCompare,
                        driftsToCompare = driftsToCompare,
                        useSampleFraction = useSampleFraction,
                        T0means = T0means,
                        manifestMeans = manifestMeans,
                        manifestVars = manifestVarsParams,
                        WEC = WEC,
                        studyCoding = studyCoding,
                        studyVarying = studyVarying,
                        randomIntercepts = randomInterceptsSettings,
                        randomInterceptStructure = randomInterceptStructure,
                        T0var = T0var,
                        priors = priors,
                        binaries = binaries,
                        cint = cint,
                        indVaryingT0 = indVaryingT0,
                        CoTiMAStanctArgs = CoTiMAStanctArgs,
                        backend = backend,
                        backendArgs = resolved_backend_args
                      ))
    #} else {
    #  results <- list(summary = list(message=c("No model was fitted, only data and code were generated. See $data & $ctModel section."),
    #                                 error=hessianWarning),
    #                  data = datalong_all,
    #                  ctModel = stanctModel)

    #}
  }

  results$moderatorCoding <- moderatorCoding
  class(results) <- "CoTiMAFit"
  results$argumentList$pointEstimate <- pointEstimate
  results$argumentList$referenceStudy <- referenceStudy
  results$referenceSelection <- reference_selection$selection
  if (isTRUE(fit) && is.list(results$summary))
    results$summary <- .ctmaPointSummary(results$summary,results,pointEstimate,optimize,priors)

  #######################################################################################################################
  ####################################### Excel Workbook with several sheets ############################################
  #######################################################################################################################


  if (fit == TRUE) {
    {
      wb <- openxlsx::createWorkbook()
      sheet1 <- openxlsx::addWorksheet(wb, sheetName="model")
      sheet2 <- openxlsx::addWorksheet(wb, sheetName="modelResults")
      sheet3 <- openxlsx::addWorksheet(wb, sheetName="estimates")
      sheet7 <- openxlsx::addWorksheet(wb, sheetName="mod.effects")
      sheet4 <- openxlsx::addWorksheet(wb, sheetName="clus.effects")
      sheet5 <- openxlsx::addWorksheet(wb, sheetName="randomEffects")
      sheet6 <- openxlsx::addWorksheet(wb, sheetName="stats")
      openxlsx::writeData(wb, sheet1, results$summary$model)

      ### modelResults
      # DRIFT
      startCol <- 2; startCol
      startRow <- 1; startRow
      openxlsx::writeData(wb, sheet2, startCol=startCol, startRow = startRow, matrix(driftNames, nrow=1), colNames = FALSE)
      startCol <- 2; startCol
      startRow <- 2; startRow
      openxlsx::writeData(wb, sheet2, startCol=startCol, startRow = startRow, colNames = FALSE,
                          t(c(t(matrix(unlist(results$modelResults$DRIFT),
                                       nrow=n.latent, ncol=n.latent)))))
      startCol <- 1; startCol
      startRow <- 2; startRow
      openxlsx::writeData(wb, sheet2, startCol=startCol, startRow = startRow, colNames = FALSE,
                          matrix("Aggregated Drift Effects", ncol=1))
      # DIFFUSION
      offset <-  1 + 1
      startCol <- 2; startCol
      startRow <- 2 + offset; startRow
      openxlsx::writeData(wb, sheet2, startCol=startCol, startRow = startRow,
                          matrix(names(results$modelResults$DIFFUSION), nrow=1), colNames = FALSE)
      startCol <- 2; startCol
      startRow <- 2 + offset + 1# offset; startRow
      openxlsx::writeData(wb, sheet2, startCol=startCol, startRow = startRow, colNames = FALSE,
                          matrix(results$modelResults$DIFFUSION,
                                 nrow=1, byrow=TRUE))
      results$modelResults$DIFFUSION
      startCol <- 1; startCol
      startRow <- 2 + offset + 1; startRow
      openxlsx::writeData(wb, sheet2, startCol=startCol, startRow = startRow, colNames = FALSE,
                          matrix("Diffusion Population Means (not aggregated)", nrow=1, byrow=TRUE))
      # T0Var
      offset <-  offset + 1 + 2
      startCol <- 2; startCol
      startRow <- 2 + offset; startRow
      openxlsx::writeData(wb, sheet2, startCol=startCol, startRow = startRow,
                          matrix(names(results$modelResults$T0VAR), nrow=1), colNames = FALSE)
      startCol <- 2; startCol
      startRow <- 2 + offset + 1# offset; startRow
      openxlsx::writeData(wb, sheet2, startCol=startCol, startRow = startRow, colNames = FALSE,
                          matrix(unlist(results$modelResults$T0VAR), nrow=1, byrow=TRUE))
      startCol <- 1; startCol
      startRow <- 2 + offset + 1; startRow
      openxlsx::writeData(wb, sheet2, startCol=startCol, startRow = startRow, colNames = FALSE,
                          matrix("T0VAR Population Mean (not aggregated)", nrow=1, byrow=TRUE))
      ### estimates
      startCol <- 2; startCol
      startRow <- 1; startRow
      openxlsx::writeData(wb, sheet3, startCol=startCol, startRow = startRow + 1,
                          rownames(results$summary$estimates), colNames = FALSE)
      openxlsx::writeData(wb, sheet3, startCol=startCol+1, startRow = startRow, results$summary$estimates,
                          colNames = TRUE)
      ### moderator Effects
      startCol <- 1; startCol
      startRow <- 1; startRow
      results$summary$mod.effects
      openxlsx::writeData(wb, sheet7, startCol=startCol, startRow = startRow + 1,
                          results$summary$mod.effects, colNames = TRUE, rowNames = TRUE)

      ### cluster Effects
      if (!(is.null(cluster))) {
        startCol <- 2; startCol
        startRow <- 1; startRow
        tmp1 <- dim(results$summary$clus.effects$effects); tmp1
        openxlsx::writeData(wb, sheet4, startCol=startCol, startRow = startRow + 1,
                            rownames(results$summary$clus.effects$effects), colNames = FALSE)
        openxlsx::writeData(wb, sheet4, startCol=startCol+1, startRow = startRow, results$summary$clus.effects$effects,
                            colNames = TRUE)
        openxlsx::writeData(wb, sheet4, startCol=startCol+1, startRow = startRow+tmp1[1] + 2,
                            results$summary$clus.effects$cluster.specific.effect,
                            colNames = TRUE, rowNames = TRUE)
      }
      ### random Effects
      startCol <- 2; startCol
      startRow <- 1; startRow
      openxlsx::writeData(wb, sheet5, startCol=startCol, startRow = startRow, results$summary$randomEffects, colNames = FALSE)
      ### stats
      startCol <- 2; startCol
      startRow <- 1; startRow
      tmp <- cbind("-2ll = ", results$summary$minus2ll, "Number of Parameters = ", results$summary$n.parameters)
      openxlsx::writeData(wb, sheet6, startCol=startCol, startRow = startRow, t(tmp), colNames = FALSE)
    }

    results$excelSheets <- wb
  } #end if (fit == TRUE) {

  if (!is.null(re_backend_args)) {
    re_result <- .ctmaFitExistingOtherBackend(
      results, NULL, backend, re_backend_args, optimize, priors, requested_fit,
      coresToUse, chains, iter, inits, verbose, cotima_call)
    re_result$referenceSelection <- results$referenceSelection
    return(invisible(re_result))
  }

  if (julia_fit_requested) {
    if (!is.null(inits)) resolved_backend_args$inits <- inits
    if (!is.null(finishsamples)) {
      resolved_backend_args$transformed_draws <- as.integer(finishsamples)
    }
    if (!is.null(iter)) {
      if (identical(requested_estimation, "ML")) {
        resolved_backend_args$maxiters <- as.integer(iter)
      } else {
        resolved_backend_args$warmup <- as.integer(iter %/% 2L)
        resolved_backend_args$samples <- as.integer(iter - iter %/% 2L)
      }
    }
    if (!is.null(chains) && identical(requested_estimation, "Bayes")) {
      resolved_backend_args$chains <- as.integer(chains)
    }
    julia_result <- .ctmaJuliaFitFromSetup(
      setup = results,
      estimation = requested_estimation,
      backend_args = resolved_backend_args
    )
    julia_result <- .ctmaFinalizeJuliaCoTiMAFit(
      fit = julia_result,
      setup = results,
      cotima_call = cotima_call,
      backend_args = resolved_backend_args
    )
    julia_result$referenceSelection <- results$referenceSelection
    julia_result$coreSelection <- resource_resolution$selection
    return(invisible(julia_result))
  }

  if (ctsemjulia_fit_requested) {
    core_selection <- resource_resolution$selection
    if (.ctmaIsAutoCores(resource_resolution$requested)) {
      # coresToUse = "auto": ML keeps the heuristic, now with the real number
      # of subjects; Bayes refines it by timed trials with the real model.
      n_units <- .ctmaAutoCoresUnits(results$data)
      if (identical(requested_estimation, "Bayes")) {
        auto_chains <- .ctmaAutoCoresChains("Bayes", chains,
          resolved_backend_args$sampleControl)
        core_selection <- .ctmaAutoCoresTrial(core_selection,
          trial = .ctmaAutoCoresCtsemJuliaTrial(results, resolved_backend_args,
            inits = inits, priors = priors, estimation = requested_estimation),
          chains = auto_chains, workflow = "ctmaFit")
      } else {
        core_selection <- .ctmaAutoCores(backend, workflow = "ctmaFit",
          chains = 1L, n_units = n_units)
      }
      coresToUse <- core_selection$chosen
    }
    native_result <- .ctmaFitCtsemJuliaBackend(
      setup = results,
      backend_args = resolved_backend_args,
      cores = coresToUse,
      cotima_call = cotima_call,
      inits = inits,
      priors = priors,
      verbose = verbose,
      estimation = requested_estimation,
      compute = compute
    )
    native_result <- .ctmaWrapPooledJuliaFit(native_result, results)
    native_result$coreSelection <- core_selection
    return(invisible(.ctmaStationaryResult(native_result, stationary, determinedDiffusions, stationaryVariance)))
  }

  if (isTRUE(fit)) results <- .ctmaStoreOriginalTime(results)
  results$coreSelection <- resource_resolution$selection
  invisible(.ctmaStationaryResult(results, stationary, determinedDiffusions, stationaryVariance))

} ### END function definition

.ctmaTipredSummaryRows <- function(labels, predictors) {
  labels <- as.character(labels)
  unlist(lapply(predictors, function(predictor) {
    which(startsWith(labels, paste0("tip_", predictor, "_")))
  }), use.names = FALSE)
}
