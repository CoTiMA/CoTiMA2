.native_plot_fixture <- function(scale=.25) {
 A<-matrix(c(-.4,.12,-.08,-.6),2)
 model<-list(n.latent=2,pars=data.frame(matrix=rep('DRIFT',4),param=c('V1toV1','V1toV2','V2toV1','V2toV2'),indvarying=FALSE,TI1_effect=FALSE))
 native<-structure(list(model_spec=list(model=model),ctsemjulia_diagnostics=list(population_matrices=list(DRIFT=A))),class='ctJuliaFit')
 out<-structure(list(studyFitList=native,ctModel=model,argumentList=list(scaleTime=scale,activeDirectory=tempdir()),studyList=list(list(originalStudyNo=1,delta_t=4,sampleSize=100))),class=c('CoTiMAPooledJuliaFit','CoTiMAFit'))
 list(fit=out,A=A)
}
test_that('native plotting restores dimensions, matrices and original time units without touching fit',{
 z<-.native_plot_fixture(); before<-z$fit
 x<-suppressMessages(.ctmaPlotCompatible(z$fit))
 expect_identical(x$n.latent,2L);expect_identical(x$n.studies,1L)
 # row-wise, the order of every stored CoTiMA DRIFT vector
 expect_equal(matrix(x$modelResults$DRIFT,2,byrow=TRUE),z$A)
 expect_equal(matrix(x$modelResults$DRIFToriginal_time_scale,2,byrow=TRUE),z$A*.25)
 expect_identical(x$parameterNames$DRIFT,c('V1toV1','V2toV1','V1toV2','V2toV2'))
 expect_identical(x$summary$scaledTime,.25)
 expect_identical(z$fit,before)
})
test_that('native plotting does not silently replace predictor or random drift',{
 z<-.native_plot_fixture();z$fit$ctModel$pars$TI1_effect[2]<-TRUE
 expect_error(.ctmaPlotCompatible(z$fit),'conditional curves')
 z<-.native_plot_fixture();z$fit$ctModel$pars$indvarying[1]<-TRUE
 expect_error(.ctmaPlotCompatible(z$fit),'conditional curves')
})
test_that('determined-diffusion auxiliary drift dependencies are checked',{
 z<-.native_plot_fixture(); p<-z$fit$ctModel$pars
 p$matrix<-'PARS'
 q<-p;q$matrix<-'DRIFT';q$param<-paste0('1*',p$param);q$TI1_effect<-FALSE
 z$fit$ctModel$pars<-rbind(p,q)
 expect_silent(suppressMessages(.ctmaPlotCompatible(z$fit)))
 z$fit$ctModel$pars$TI1_effect[1]<-TRUE
 expect_error(.ctmaPlotCompatible(z$fit),'conditional curves')
})

## A native categorical fit carries no summary$mod.effects, so ctmaPlot() used
## to fall back to mod.values = -2:2 and drew five curves per effect, i.e.
## extrapolated far beyond the two fitted categories. The stored moderator
## coding records the categories, and the -999 sentinel that the Stan branch
## uses for the comparison group must never reach the native evaluator.

.native_cat_plot_fixture <- function() {
 z <- .native_plot_fixture()
 z$fit$ctModel$pars$TI1_effect[2] <- TRUE
 z$fit$moderatorCoding <- list(list(name='Burnout Measure', predictors='TI1',
   center=.5, scale=1, categories=c(1,2), reference=c(1,1,2,2,1,1), study_level=TRUE))
 z$fit$argumentList$mod.type <- 'cat'
 z$fit$argumentList$mod.number <- 1
 z
}

test_that('native categorical defaults come from the stored moderator coding',{
 z <- .native_cat_plot_fixture()
 expect_equal(.ctmaPlotNativeCategoryValues(z$fit,1),c(1,2))
 expect_identical(.ctmaPlotNativeCategoryValues(z$fit,2),numeric())
 expect_identical(.ctmaPlotNativeCategoryValues(z$fit,NA),numeric())
 expect_identical(.ctmaPlotNativeCategoryValues(list(),1),numeric())
 # Continuous moderators record no categories.
 z$fit$moderatorCoding[[1]]$categories <- NULL
 expect_identical(.ctmaPlotNativeCategoryValues(z$fit,1),numeric())
})

test_that('categorical mod.values are translated to the centred dummy coding',{
 coding <- list(list(predictors='TI1',center=.5,categories=c(1,2)))
 translate <- .ctmaPlotNativeTranslator(coding,'TI1')
 expect_equal(translate(1),-.5)   # reference category: dummy zero, centred
 expect_equal(translate(2),.5)    # other category: dummy one, centred
 # The Stan sentinel and arbitrary values must not reach the engine.
 expect_error(translate(-999),'fitted categories')
 expect_error(translate(5),'fitted categories')
 # Continuous moderators keep their fitted-unit values.
 expect_null(.ctmaPlotNativeTranslator(
   list(list(predictors='TI1',center=0,categories=NULL)),'TI1'))
 # Three categories set both dummies of the moderator together.
 three <- list(list(predictors=c('TI1','TI2'),center=c(.2,.3),categories=c(1,2,3)))
 translate <- .ctmaPlotNativeTranslator(three,c('TI1','TI2'))
 expect_equal(translate(1),c(-.2,-.3))
 expect_equal(translate(3),c(-.2,.7))
 # A single dummy of that moderator does not identify a category.
 expect_null(.ctmaPlotNativeTranslator(three,'TI1'))
})

test_that('a native categorical fit does not extrapolate its default mod.values',{
 z <- .native_cat_plot_fixture()
 seen <- NULL
 z$fit$modelResults <- list(MODconditional=function(values) {
   seen <<- values
   lapply(values,function(value) matrix(c(-.4,.12,-.08,-.6),2))
 })
 status <- try(suppressMessages(ctmaPlot(ctmaFitObject=z$fit,plot.type='drift',
   activeDirectory=tempdir())),silent=TRUE)
 expect_false(inherits(status,'try-error'),info=as.character(status))
 # Exactly the two fitted categories, neither -2:2 nor the -999 sentinel.
 expect_equal(seen,c(1,2))
})
