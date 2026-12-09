lcs_fixture <- function() {
  n<-2L; nd<-3L
  p<-do.call(rbind,lapply(c('DRIFT','LAMBDA','T0VAR','T0MEANS','CINT','MANIFESTMEANS'),function(m) {
    g<-expand.grid(row=1:2,col=seq_len(if(m %in% c('T0MEANS','CINT','MANIFESTMEANS'))1 else 2))
    data.frame(matrix=m,g,param=NA_character_,value=0,indvarying=FALSE)
  }))
  p$value[p$matrix=='LAMBDA']<-c(1,0,0,1)
  ix<-which(p$matrix %in% c('T0MEANS','CINT'));p$param[ix]<-c('x1','x2','b1','b2');p$value[ix]<-NA;p$indvarying[ix]<-TRUE
  arr<-function(m)array(rep(m,each=nd),c(nd,nrow(m),ncol(m)))
  A<-matrix(c(-.4,.1,-.2,-.7),2)
  S<-tcrossprod(matrix(c(1,.2,.3,.1,0,1,.1,.4,0,0,.8,.2,0,0,0,.7),4))
  order<-c(4,1,3,2)
  cov<-arr(S[order,order]);dimnames(cov)<-list(NULL,c('x1','x2','b1','b2')[order],c('x1','x2','b1','b2')[order])
  list(ctstanmodelbase=list(n.latent=n,n.manifest=n,latentNames=c('a','b'),manifestNames=c('a','b'),pars=p,manifesttype=c(0,0)),
       stanfit=list(transformedpars=list(pop_DRIFT=arr(A),pop_LAMBDA=arr(diag(2)),
         pop_T0MEANS=arr(matrix(c(2,3),2)),pop_CINT=arr(matrix(c(.4,.8),2)),
         pop_MANIFESTMEANS=arr(matrix(0,2)),popcov=cov)),argumentList=list(scaleTime=.1))
}

test_that('full forward and reverse moments match analytical blocks', {
 A<-matrix(c(-.4,.1,-.2,-.7),2);S<-tcrossprod(matrix(seq_len(16)/20,4))+diag(4);m<-c(1,2,3,4)
 z<-.ctmaLCSConvertMoments(A,m,S,'ri_to_cint');B<-solve(A)
 expect_equal(z$mean,c(m[1:2]+m[3:4],-A%*%m[3:4]))
 expect_equal(z$covariance[3:4,3:4],A%*%S[3:4,3:4]%*%t(A))
 T<-rbind(cbind(diag(2),diag(2)),cbind(matrix(0,2,2),-A))
 expect_equal(z$covariance,T%*%S%*%t(T))
 back<-.ctmaLCSConvertMoments(A,z$mean,z$covariance,'cint_to_ri')
 expect_equal(back$mean,m);expect_equal(back$covariance,S)
 C<-S[1:2,3:4];Q<-S[3:4,3:4]
 reverse<-.ctmaLCSConvertMoments(A,m,S,'cint_to_ri')
 expect_equal(reverse$covariance[1:2,3:4],-C%*%t(B)-B%*%Q%*%t(B))
 expect_equal(reverse$covariance[1:2,1:2],S[1:2,1:2]+C%*%t(B)+B%*%t(C)+B%*%Q%*%t(B))
})

test_that('public explicit route maps labels, transforms draws and respects time', {
 f<-lcs_fixture();before<-serialize(f,NULL)
 a<-ctmaLCS(f,interceptConversion='cint_to_ri',undoTimeScaling=FALSE)
 b<-ctmaLCS(f,interceptConversion='cint_to_ri',undoTimeScaling=TRUE,interval=10)
 expect_identical(serialize(f,NULL),before)
 expect_equal(attr(a,'convertedDraws'),attr(b,'convertedDraws'),tolerance=1e-10)
 expect_identical(colnames(a),c('est','SD','LL','UL'))
 e<-f$stanfit$transformedpars;S<-e$popcov[1,c(2,4,3,1),c(2,4,3,1)]
 z<-.ctmaLCSConvertMoments(e$pop_DRIFT[1,,],c(2,3,.4,.8),S,'cint_to_ri')
 expect_equal(unname(attr(a,'convertedDraws')$covariance[1,,]),z$covariance)
 expect_equal(unname(attr(a,'convertedDraws')$mean[1,]),z$mean)
 f$stanfit$transformedpars$pop_DRIFT[2,,]<-e$pop_DRIFT[2,,]*2
 c<-ctmaLCS(f,interceptConversion='cint_to_ri',undoTimeScaling=FALSE)
 d<-attr(c,'convertedDraws');expect_equal(d$mean[2,3:4],d$mean[1,3:4]/2)
 expect_equal(unname(c['Mean_ManifestRI_a','est']),round(mean(d$mean[,3]),4))
 expect_equal(unname(c['Mean_ManifestRI_a','LL']),round(quantile(d$mean[,3],.025,names=FALSE),4))
 # Exact affine interval constant differs from the continuous-time b.
 expect_equal(unname(attr(a,'convertedDraws')$lcsConstantChange[1,]),
  drop(solve(e$pop_DRIFT[1,,])%*%(OpenMx::expm(e$pop_DRIFT[1,,])-diag(2))%*%c(.4,.8)))
})

test_that('fixed coordinates and metadata ordering are handled explicitly', {
 f<-lcs_fixture();p<-f$ctstanmodelbase$pars
 j<-which(p$param %in% 'b2');p$indvarying[j]<-FALSE;p$param[j]<-NA;p$value[j]<-.8
 f$ctstanmodelbase$pars<-p
 f$stanfit$transformedpars$popcov<-f$stanfit$transformedpars$popcov[,2:4,2:4,drop=FALSE]
 expect_silent(ctmaLCS(f,interceptConversion='cint_to_ri'))
 f<-lcs_fixture();dimnames(f$stanfit$transformedpars$popcov)<-NULL
 expect_error(ctmaLCS(f,interceptConversion='cint_to_ri'),'ordering')
 f$setup<-list(matsetup=data.frame(param=1:4,parname=c('b2','x1','b1','x2'),copyrow=0))
 f$standata<-list(indvaryingindex=1:4)
 expect_silent(ctmaLCS(f,interceptConversion='cint_to_ri'))
})

test_that('unsupported and noninvertible inputs fail without dropping draws', {
 f<-lcs_fixture();f$stanfit$transformedpars$pop_DRIFT[2,,]<-matrix(0,2,2)
 expect_error(ctmaLCS(f,interceptConversion='cint_to_ri'),'Draw 2.*nonsingular')
 f$stanfit$transformedpars$pop_DRIFT[2,,]<-diag(c(-1,-1e-12))
 expect_error(ctmaLCS(f,interceptConversion='cint_to_ri'),'well-conditioned')
 f$stanfit$transformedpars$pop_DRIFT[2,,]<-diag(c(1,-1))
 expect_warning(ctmaLCS(f,interceptConversion='cint_to_ri'),'not attracting')
 for(field in c('pop_LAMBDA','pop_MANIFESTMEANS')) {
  f<-lcs_fixture();f$stanfit$transformedpars[[field]][1,1,1]<-2
  expect_error(ctmaLCS(f,interceptConversion='cint_to_ri'),if(field=='pop_LAMBDA')'identity' else 'both contribute')
 }
 f<-lcs_fixture();f$ctstanmodelbase$pars$indvarying[1]<-TRUE
 expect_error(ctmaLCS(f,interceptConversion='cint_to_ri'),'varying drift')
 f<-lcs_fixture();f$ctstanmodelbase$n.manifest<-3L
 expect_error(ctmaLCS(f,interceptConversion='cint_to_ri'),'one indicator')
 f<-lcs_fixture();f$ctstanmodelbase$pars$value[f$ctstanmodelbase$pars$matrix=='T0VAR']<-1
 expect_error(ctmaLCS(f,interceptConversion='cint_to_ri'),'zero T0VAR')
 expect_error(ctmaLCS(lcs_fixture(),interceptConversion='cint_to_ri',interval=0),'interval')
})

test_that('explicit forward conversion uses the same full matrix formula', {
 f<-lcs_fixture();p<-f$ctstanmodelbase$pars
 p$matrix[p$matrix=='CINT']<-'TEMP';p$matrix[p$matrix=='MANIFESTMEANS']<-'CINT';p$matrix[p$matrix=='TEMP']<-'MANIFESTMEANS'
 f$ctstanmodelbase$pars<-p
 e<-f$stanfit$transformedpars;e$pop_MANIFESTMEANS<-e$pop_CINT;e$pop_CINT[]<-0;f$stanfit$transformedpars<-e
 ans<-ctmaLCS(f,interceptConversion='ri_to_cint',undoTimeScaling=FALSE)
 S<-e$popcov[1,c(2,4,3,1),c(2,4,3,1)]
 z<-.ctmaLCSConvertMoments(e$pop_DRIFT[1,,],c(2,3,.4,.8),S,'ri_to_cint')
 expect_equal(unname(attr(ans,'convertedDraws')$mean[1,]),z$mean)
 expect_equal(unname(attr(ans,'convertedDraws')$covariance[1,,]),z$covariance)
})

test_that('legacy default matches the pre-extension golden table', {
 fixture<-readRDS(test_path('fixtures','lcs-legacy-fixture.rds'))
 env<-new.env(parent=asNamespace('CoTiMA2'))
 env$ctExtract<-function(...)fixture$draws
 env$summary<-function(...)list(loglik=-12,npars=8)
 fun<-ctmaLCS;environment(fun)<-env
 expect_warning(actual<-fun(fixture$fit),'number of rows');expect_identical(actual,fixture$expected)
 expect_warning(actual<-fun(fixture$fit,interceptConversion='legacy'),'number of rows');expect_identical(actual,fixture$expected)
})


test_that('forward scaling, scalar algebra and zero means do not need heuristics', {
 A<-matrix(-.5,1);S<-matrix(c(2,.3,.3,4),2)
 z<-.ctmaLCSConvertMoments(A,c(0,0),S,'ri_to_cint')
 expect_equal(z$covariance,matrix(c(6.6,2.15,2.15,1),2))
 expect_equal(.ctmaLCSConvertMoments(A,z$mean,z$covariance,'cint_to_ri')$covariance,S)
 expect_equal(.ctmaLCSConvertMoments(matrix(0,1),c(0,0),S,'ri_to_cint')$covariance[2,2],0)
 expect_error(.ctmaLCSConvertMoments(A,c(NA,0),S,'cint_to_ri'),'finite')
 f<-lcs_fixture();f$ctstanmodelbase$pars$param[1]<-'b1'
 expect_error(ctmaLCS(f,interceptConversion='cint_to_ri'),'untied')
})


test_that('existing covariance helper agrees in both directions', {
 A<-matrix(c(-.4,.1,-.2,-.7),2);S<-diag(4)+tcrossprod(1:4/10)
 z<-.ctmaLCSConvertMoments(A,1:4,S,'ri_to_cint')
 old<-ctmaMMtoCINT(mmCov=S,drift=A,digits=12)
 expect_equal(old$CINTpopcov_mean,z$covariance,tolerance=1e-10)
 old<-ctmaMMtoCINT(cintCov=z$covariance,drift=A,digits=12)
 expect_equal(old$MMpopcov_mean,S,tolerance=1e-10)
 f<-lcs_fixture();f$ctstanmodelbase$continuoustime<-FALSE
 expect_error(ctmaLCS(f,interceptConversion='cint_to_ri'),'continuous-time')
})


julia_lcs_fixture <- function() {
 f<-lcs_fixture();f$modelbase<-f$ctstanmodelbase
 f$modelbase$subjectIDname<-'id';f$modelbase$groupIDnames<-character()
 f$modelbase$pars$transform<-'10 * param'
 f$ctstanmodelbase<-NULL
 f$estimate<-list(rawposterior=matrix(0,3,4))
 class(f)<-c('ctJuliaFit','ctFit');f
}

test_that('native Julia and Stan physical draws give identical converted moments', {
 f<-julia_lcs_fixture();e<-f$stanfit$transformedpars;f$stanfit<-NULL
 calls<-0L
 local_mocked_bindings(ctExtract=function(object,subjectMatrices,cores) {
   calls<<-calls+1L;expect_false(subjectMatrices);expect_identical(cores,1L);e
 },.package='ctsem')
 a<-ctmaLCS(f,interceptConversion='cint_to_ri')
 b<-ctmaLCS(lcs_fixture(),interceptConversion='cint_to_ri')
 expect_equal(attr(a,'convertedDraws'),attr(b,'convertedDraws'))
 expect_identical(attr(a,'conversion')$backend,'ctsemjulia')
 wrapped<-list(studyFitList=f,argumentList=list(scaleTime=.1))
 expect_equal(ctmaLCS(wrapped,interceptConversion='cint_to_ri'),a)
 expect_equal(calls,2L)
 # No invented precision for an optimized fit without uncertainty draws.
 f$estimate$rawposterior<-NULL
 e<-lapply(e,function(x)if(length(dim(x))==3L)x[1,,,drop=FALSE] else x)
 point<-ctmaLCS(f,interceptConversion='cint_to_ri')
 expect_true(all(is.na(point[,c('SD','LL','UL')])))
 expect_false(attr(point,'conversion')$uncertaintyAvailable)
})

test_that('Julia rejects ambiguous levels, nonlinear transforms and lost draws', {
 f<-julia_lcs_fixture();e<-f$stanfit$transformedpars;f$stanfit<-NULL
 local_mocked_bindings(ctExtract=function(...) e,.package='ctsem')
 bad<-f;bad$modelbase$groupIDnames<-'study'
 expect_error(ctmaLCS(bad,interceptConversion='cint_to_ri'),'grouping levels')
 for(tf in c('exp(param)','-param','param * param')) {
  bad<-f;bad$modelbase$pars$transform[bad$modelbase$pars$indvarying]<-tf
  expect_error(ctmaLCS(bad,interceptConversion='cint_to_ri'),'positive affine')
 }
 bad<-f;bad$estimate$rawposterior<-matrix(0,4,4)
 expect_error(ctmaLCS(bad,interceptConversion='cint_to_ri'),'number of saved draws')
 e$popcov.person<-e$popcov
 expect_error(ctmaLCS(f,interceptConversion='cint_to_ri'),'population covariance levels')
})

test_that('real ctsem Julia extraction converts a cached physical fixture', {
 skip_if_not(exists('.ctBackendPopulationArrays',asNamespace('ctsem'),inherits=FALSE))
 f<-julia_lcs_fixture();e<-f$stanfit$transformedpars;f$stanfit<-NULL
 mats<-e[setdiff(names(e),'popcov')]
 nr<-vapply(mats,function(x)dim(x)[2L],integer(1))
 nc<-vapply(mats,function(x)dim(x)[3L],integer(1))
 layout<-list(matrix=sub('^pop_','',names(mats)),nrow=unname(nr),ncol=unname(nc),
   offset=c(0L,head(cumsum(nr*nc),-1L)))
 flat<-do.call(rbind,lapply(mats,function(x)matrix(aperm(x,c(2,3,1)),ncol=3)))
 nm<-dimnames(e$popcov)[[2L]]
 popsd<-t(vapply(1:3,function(k)sqrt(diag(e$popcov[k,,])),numeric(4)))
 f$model_spec<-list(nlatent=2L,nlatent_augmented=2L)
 f$transformedpars<-list(samples=f$estimate$rawposterior,layout=layout,flat=flat,
   cells=data.frame(matrix=character(),row=integer(),col=integer(),
     param=character(),parnumber=integer(),randomeffect=logical(),stated=logical()),
   populations=list(list(level='id',param=nm,parnumber=1:4,covariance=e$popcov/100)),
   randomeffectlevels=list(list(level='id',popsd=popsd)),t0population=NULL)
 # A complete ctsem cache: the public extraction method runs, no fitted engine
 # or substituted extractor is involved. 10*param maps raw S/100 back to S.
 a<-ctmaLCS(f,interceptConversion='cint_to_ri')
 b<-ctmaLCS(lcs_fixture(),interceptConversion='cint_to_ri')
 expect_equal(attr(a,'convertedDraws'),attr(b,'convertedDraws'))
})
