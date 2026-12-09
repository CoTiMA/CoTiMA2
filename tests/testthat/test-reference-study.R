test_that('reference selectors move the chosen study last and preserve other order', {
  init <- list(studyList=lapply(1:3,function(i)list(originalStudyNo=i,
    sampleSize=c(100,50,80)[i],timePoints=c(2,6,3)[i])),n.latent=1)
  for (choice in list('N','t','NT',2,'2')) {
    expect_message(x <- .ctmaSelectReference(init,choice), 'selected')
    expected <- if(identical(choice,'N')) c(2,3,1) else c(1,3,2)
    expect_equal(as.numeric(x$selection$studyOrder),expected)
  }
  expect_identical(.ctmaSelectReference(init)$init,init)
  expect_error(.ctmaSelectReference(init,'unknown'),'not among')
  expect_error(.ctmaSelectReference(init,'N',inits=1:3),'raw inits')
  expect_message(.ctmaSelectReference(init,'N',weighted=TRUE),'omitted WEC')
  init$studyList[[2]]$sampleSize <- 100
  expect_message(x <- .ctmaSelectReference(init,'N'),'selected')
  expect_identical(x$selection$study,'1')
})
test_that('info fails transparently without usable saved uncertainty', {
  init <- list(studyList=list(list(originalStudyNo=1)), studyFitList=list(list()),n.latent=1)
  expect_error(.ctmaSelectReference(init,'info'),'No eligible.*native')
})
test_that('info uses joint cached ML drift covariance and rejects repairs', {
  local_mocked_bindings(ctExtract=function(...)list(pop_DRIFT=array(c(-1,-2,-3,-4),c(4,1,1))),.package='ctsem')
  fit <- structure(list(args=list(resolved=list(optimize=TRUE,priors=FALSE)),
    optim=list(converged=TRUE),identifiability=list(nweak=0),
    transformedpars=list(cached=TRUE),estimate=list(rawposterior=matrix(1:4),cov=diag(1))),class='ctJuliaFit')
  flags <- c('infoNearPD','usedNullProjection','usedNearPD','usedGinv','covNearPD','covRidgeApplied')
  attr(fit$estimate$cov,'ctOptimCovFromHessian') <- setNames(as.list(rep(FALSE,6)),flags)
  expect_equal(.ctmaReferenceInfo(fit,1),-log(var(1:4)))
  attr(fit$estimate$cov,'ctOptimCovFromHessian')$usedNullProjection <- TRUE
  expect_error(.ctmaReferenceInfo(fit,1),'repaired')
  fit$args$resolved$priors <- TRUE
  expect_error(.ctmaReferenceInfo(fit,1),'unpenalized')
})
