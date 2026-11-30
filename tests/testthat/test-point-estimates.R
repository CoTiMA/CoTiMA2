point_table <- function() data.frame(matrix="DRIFT",row=1,col=1,
  Mean=-.8,sd=.2,`2.5%`=-1.2,`50%`=-.75,`97.5%`=-.4,mode=-.7,check.names=FALSE)

test_that("mode ordering preserves all draw summaries and diagnostics", {
  x<-point_table()
  answer<-.ctmaPointSummary(list(parmatrices=x),list(),optimize=TRUE,priors=FALSE)
  expect_identical(names(answer$parmatrices)[4:6],c("mode","Mean","sd"))
  expect_identical(answer$parmatrices$Mean,x$Mean)
  expect_identical(answer$parmatrices$sd,x$sd)
  expect_identical(answer$pointEstimate$selected,"mode")
  expect_match(answer$pointEstimateNote,"ML point estimates",fixed=TRUE)
})

test_that("Bayesian reporting uses draws and never invents a mode", {
  x<-point_table();x$mode<-NULL
  a<-.ctmaPointSummary(list(parmatrices=x),list(sample=list(chains=4)))
  expect_identical(a$pointEstimate$selected,"mean")
  expect_false("mode"%in%names(a$parmatrices))
  expect_match(a$pointEstimateNote,"posterior draws",fixed=TRUE)
})

test_that("legacy mean ratios remain explicit and no mode Wald is constructed", {
  x<-point_table()
  expect_identical(.ctmaPointColumn(x),"mode")
  expect_identical(.ctmaPointColumn(x,"mean"),"Mean")
  expect_true(is.na(.ctmaPointQuotient(x)))
  expect_equal(.ctmaPointQuotient(x,"mean"),-4)
  expect_error(.ctmaPointColumn(x[,-9],"mode"),"No optimized")
})

test_that("old objects receive a package-name-independent migration notice", {
  old<-structure(list(argumentList=list(optimize=TRUE,priors=FALSE)),class="CoTiMAFit")
  expect_match(.ctmaLegacyPointNotice(old),"pointEstimate = 'mean'",fixed=TRUE)
  old$argumentList$pointEstimate<-"auto"
  expect_null(.ctmaLegacyPointNotice(old))
})

test_that("effective backend priors take priority over caller fallbacks", {
  f<-list(args=list(resolved=list(optimize=TRUE,priors=TRUE)))
  expect_identical(.ctmaPointMethod(f,optimize=TRUE,priors=FALSE),"MAP")
})

test_that("mixed ML and Bayesian tables label the shared point estimate honestly", {
  a<-structure(list(summary=list(parmatrices=point_table()),argumentList=list(
    optimize=TRUE,priors=FALSE,pointEstimate="auto")),class="CoTiMAFit")
  b<-a;b$summary$parmatrices$mode<-NULL;b$argumentList$optimize<-FALSE
  out<-ctmaTables(list(a,b),parameters="drift",statistics="estimate",
    modelNames=c("ML","Bayes"),format="none",interactive=FALSE)
  expect_true("estimate"%in%names(out$data))
  expect_equal(out$data$estimate,c(-.7,-.8))
})

test_that("moderator profiles evaluate ML points and retain draw intervals", {
  testthat::local_mocked_bindings(.ctBackendPopArrays=function(fit,samples,tipreds) {
    list(pop_DRIFT=array(-exp(samples[,1]+tipreds[1]),c(nrow(samples),1,1)))
  },.package="ctsem")
  model<-list(n.latent=1L,TIpredNames="TI1",pars=data.frame(matrix="DRIFT",row=1,col=1,param="d"))
  fit<-structure(list(estimate=list(raw=log(.4),rawposterior=matrix(log(c(.5,.7,1)),ncol=1)),
    model_spec=list(model=model),argumentList=list(optimize=TRUE,priors=FALSE,pointEstimate="auto")),class="ctJuliaFit")
  profiles<-matrix(c(0,1),ncol=1,dimnames=list(c("A","B"),"TI1"))
  a<-ctmaTables(fit,parameters="drift",moderatorProfiles=profiles,format="none")
  expect_equal(a$data$estimate,c(-.4,-.4*exp(1)))
  b<-ctmaTables(fit,parameters="drift",moderatorProfiles=profiles,statistics="mean",format="none")
  expect_equal(b$data$estimate[1],-mean(c(.5,.7,1)))
  expect_equal(a$data$lower,b$data$lower)
})

test_that("new ctsem summaries evaluate the optimum without relabelling medians", {
  x<-point_table();x$mode<-NULL
  x$matrix<-"DIFFUSIONcov"
  f<-structure(list(estimate=list(raw=c(.2,.3),rawposterior=matrix(1:6,3,2)),
    argumentList=list(optimize=TRUE,priors=FALSE)),class="ctJuliaFit")
  before<-f
  calls<-0L
  testthat::local_mocked_bindings(.ctBackendSummary=function(object,...) {
    calls<<-calls+1L
    expect_null(object$estimate$rawposterior)
    expect_identical(object$estimate$raw,before$estimate$raw)
    expect_equal(list(...)$timeinterval,.25)
    p<-x;p$Mean<--.6
    list(parmatrices=p,popsd=data.frame(mean=c(.4,.3),row.names=c("b","a")))
  },.package="ctsem")
  widths<-data.frame(mean=c(.35,.45),sd=c(.1,NA_real_),
    `50%`=c(.32,.42),row.names=c("a","b"),check.names=FALSE)
  a<-.ctmaPointSummary(list(parmatrices=x,popsd=widths),f,timeinterval=.25)
  expect_equal(a$parmatrices$mode,-.6)
  expect_identical(a$parmatrices$`50%`,x$`50%`)
  expect_identical(a$parmatrices$Mean,x$Mean)
  expect_identical(a$parmatrices$sd,x$sd)
  expect_equal(a$popsd$mode,c(.3,.4))
  expect_identical(a$popsd$sd,widths$sd)
  expect_identical(f,before)
  expect_identical(calls,1L)
  a<-.ctmaPointSummary(list(popsd=widths),f,timeinterval=.25)
  expect_equal(a$popsd$mode,c(.3,.4))
  expect_identical(calls,2L)
  b<-.ctmaPointSummary(list(parmatrices=x),f,"mean")
  expect_false("mode"%in%names(b$parmatrices))
  expect_identical(calls,2L)
  f$sample<-list(chains=4)
  b<-.ctmaPointSummary(list(parmatrices=x),f)
  expect_false("mode"%in%names(b$parmatrices))
  expect_identical(calls,2L)
})

test_that("Stan point extraction uses the internal unlisting helper", {
  testthat::local_mocked_bindings(
    stan_constrainsamples=function(...) list(),
    ctSummaryMatrices=function(fit,calcfunc,calcfuncargs,timeinterval) {
      expect_equal(fit$stanfit$rawposterior,matrix(.2,nrow=1))
      expect_equal(timeinterval,.25)
      list(DRIFT=matrix(-.43,1,1))
    },.package="ctsem")
  f<-structure(list(stanfit=list(rawest=.2),stanmodel=list(),standata=list(),
    argumentList=list(optimize=TRUE,priors=FALSE)),class="ctStanFit")
  x<-point_table();x$mode<-NULL
  a<-.ctmaPointSummary(list(parmatrices=x),f,timeinterval=.25)
  expect_equal(a$parmatrices$mode,-.43)
  expect_identical(a$parmatrices$Mean,x$Mean)
})
