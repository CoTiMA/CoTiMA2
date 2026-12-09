public_re_fixture <- function() {
  set.seed(22)
  k <- 6L; n <- 12L
  dat <- data.frame(id=rep(seq_len(n),each=3),time=rep(0:2,n),
    y1=rnorm(n*3),y2=rnorm(n*3))
  for (j in 1:5) dat[[paste0('TI',j)]] <- as.numeric(rep(rep(1:k,each=2),each=3)==j+1L)
  m <- ctsem::ctModel(LAMBDA=diag(2),manifestNames=c('y1','y2'),
    latentNames=c('TP','OCB'),TIpredNames=paste0('TI',1:5),
    MANIFESTMEANS=matrix(c('mu1','mu2'),2),MANIFESTVAR=diag(.1,2))
  m$pars$indvarying <- m$pars$matrix=='MANIFESTMEANS'
  list(data=dat,ctModel=m,argumentList=list(sameInitialTimes=TRUE))
}

test_that('public model route prepares independent study drift and retains person variation', {
  skip_if_not_installed('ctsem','4.0.0')
  base <- public_re_fixture()
  controls <- list(study_random_effects='DRIFT',study_covariance='independent',
    study_dummy_ti=paste0('TI',1:5),intoverpop='none',sampleControl=list(sampler='nuts',seed=12))
  before <- serialize(base,NULL)
  preflight <- ctmaFit(model=base, backend='ctsemjulia',optimize=FALSE,
    priors=TRUE,fit=FALSE,chains=4,iter=2000,backendArgs=controls)
  expect_s3_class(preflight,'ctJuliaModel')
  expect_identical(preflight$study_covariance,'independent')
  p <- preflight$ctsemjulia_prepared
  expect_length(p$selected_parameters,4)
  expect_length(p$selected_subject_parameters,2)
  expect_length(p$study_labels,6)
  expect_true(all(p$model$pars$indvarying == base$ctModel$pars$indvarying))
  drift <- p$model$pars$matrix=='DRIFT'
  expect_true(all(p$model$pars$indvarying_study[drift]))
  expect_true(all(!as.logical(unlist(p$model$pars[drift,paste0('TI',1:5,'_effect')]))))
  expect_identical(serialize(base,NULL),before)
  expect_error(ctmaFit(model=base,backend='ctsemjulia',indVarying='MANIFEST'), 'construction settings')
  expect_error(ctmaFit(model=base,backend='unknown'), 'arg')
  expect_error(ctmaFit(model=base,backend='ctsemjulia',backendArgs=list(study_covariance='typo'),fit=FALSE), 'arg')
})

test_that('both public routes forward independent study blocks to the native engine', {
  captured <- NULL
  local_mocked_bindings(
    .ctmaRequireCtsemJuliaLaplace=function(...) TRUE,
    .ctmaPrepareCtsemJuliaLaplace=function(...) list(selected_parameters=c('a','b','c','d')),
    .ctmaFitCtsemJuliaLaplace=function(prepared,cores,...) {
      captured <<- list(...);list()
    }, .package='CoTiMA2')
  args <- ctmaBackendDefaults('ctsemjulia','Bayes','ctmaFit')
  args$study_random_effects <- 'DRIFT'
  args$study_covariance <- 'independent'
  args$intoverpop <- 'none'
  .ctmaFitCtsemJuliaBackend(list(argumentList=list(sameInitialTimes=TRUE)),args,
    cores=4,estimation='Bayes',fit=FALSE)
  expect_length(captured$popblocks$study,4)
  expect_equal(vapply(captured$popblocks$study,`[[`,integer(1),'rank'),rep(1L,4))
  expect_identical(vapply(captured$popblocks$study,`[[`,character(1),'effects'),c('a','b','c','d'))
  expect_true(captured$sameInitialTimes)
  expect_false(captured$optimize)
  args$study_covariance <- 'full'
  .ctmaFitCtsemJuliaBackend(list(argumentList=list()),args,cores=4,estimation='Bayes',fit=FALSE)
  expect_null(captured$popblocks)
})

test_that('Stan and bundled Julia prepare RE internally through the public entry', {
  skip_if_not_installed('ctsem','4.0.0')
  base <- public_re_fixture()
  args <- list(study_random_effects='DRIFT',study_covariance='independent',
    study_dummy_ti=paste0('TI',1:5))
  for (backend in c('stan','julia')) {
    p <- ctmaFit(model=base,backend=backend,optimize=FALSE,priors=TRUE,
      backendArgs=args,fit=FALSE)
    expect_s3_class(p,'ctmaStudyREModel')
    expect_equal(nrow(p$specification),4)
    expect_identical(p$covariance,'independent')
    expect_true(all(p$CoTiMASetup$ctModel$pars$indvarying == base$ctModel$pars$indvarying))
  }
  expect_error(ctmaFit(model=base,backend='julia',optimize=FALSE,priors=TRUE,
    backendArgs=args), 'needs fitted starting values')
  expect_error(ctmaFit(model=base,backend='julia',optimize=TRUE,backendArgs=args),
    'Bayesian estimation only')
  args$study_covariance <- 'full'
  expect_error(ctmaFit(model=base,backend='julia',optimize=FALSE,priors=TRUE,
    backendArgs=args,fit=FALSE), "requires study_covariance")
  plain <- ctmaFit(model=base,backend='stan',fit=FALSE)
  expect_false(is.null(plain$stanmodeltext))
})

test_that('public Stan RE fit dispatches internally without user preparation calls', {
  base <- public_re_fixture()
  captured <- NULL
  local_mocked_bindings(ctmaReFit=function(prepared,backend,estimation,cores,
      chains,iter,init,backendArgs,seed=1234,...) {
    captured <<- list(prepared=prepared,backend=backend,estimation=estimation,
      chains=chains,iter=iter,seed=seed);list()
  },.package='CoTiMA2')
  result <- ctmaFit(model=base,backend='stan',optimize=FALSE,priors=TRUE,
    chains=3,iter=300,backendArgs=list(study_random_effects='DRIFT',
      study_covariance='independent',study_dummy_ti=paste0('TI',1:5),
      reFit=list(seed=19)))
  expect_s3_class(captured$prepared,'ctmaStudyREModel')
  expect_identical(captured$backend,'stan')
  expect_identical(captured$estimation,'bayes')
  expect_equal(captured$chains,3)
  expect_equal(captured$iter,300)
  expect_equal(captured$seed,19)
  expect_identical(result$source_object$data,base$data)
})

test_that('ctmaInitFit construction route also prepares Stan study effects', {
  e <- new.env()
  ctmaLoadExamples('CoTiMAInitFit_3',envir=e)
  p <- ctmaFit(ctmaInitFit=e$CoTiMAInitFit_3,backend='stan',
    indVarying='MANIFEST',fit=FALSE,optimize=FALSE,priors=TRUE,
    activeDirectory=paste0(tempdir(),'/'),
    backendArgs=list(study_random_effects='DRIFT',study_covariance='independent'))
  expect_s3_class(p,'ctmaStudyREModel')
  expect_equal(nrow(p$specification),4)
})


test_that('bundled Julia uses internal RE fit dispatch when initialization exists', {
  base <- public_re_fixture()
  captured <- NULL
  local_mocked_bindings(
    ctmaRePrep=function(model,covariance,reDRIFT,reDIFFUSION,reT0VAR,
        study_dummy_ti,parameterization,...) {
      structure(list(init_template=list(unconstrained_base=0),
        specification=data.frame(type=1L)),class='ctmaStudyREModel')
    },
    ctmaReFit=function(prepared,backend,estimation,cores,chains,iter,init,backendArgs,...) {
      captured <<- list(backend=backend,estimation=estimation,engine=backendArgs)
      list()
    },.package='CoTiMA2')
  ctmaFit(model=base,backend='julia',optimize=FALSE,priors=TRUE,
    backendArgs=list(study_random_effects='DRIFT',study_covariance='independent',
      study_dummy_ti=paste0('TI',1:5)))
  expect_identical(captured$backend,'julia')
  expect_identical(captured$estimation,'bayes')
  expect_true(captured$engine$initialize)
})
