joint_praw_fixture <- function() {
  set.seed(71);n<-90L;z<-rnorm(n)
  d<-data.frame(id=9000+seq_len(n))
  for(k in 0:2){x<-z+rnorm(n,sd=.4);state<-c(-1,.5,2)[as.integer(cut(x,breaks=c(-Inf,-.4,.6,Inf)))];d[[paste0('x_T',k)]]<-x;d[[paste0('state_T',k)]]<-state;d[[paste0('retired_T',k)]]<-as.numeric(state==2)}
  d$age<-round(45+8*z);d$gender<-rep(0:1,length.out=n);d$dT1<-1;d$dT2<-2
  tv<-grep('_T',names(d),value=TRUE)
  d[1:2,tv]<-NA;d[2,c('age','gender')]<-NA
  d[3,c('x_T0','x_T2')]<-NA;d[4:12,grep('_T1$',names(d),value=TRUE)]<-NA
  dir<-tempfile('joint');dir.create(dir);saveRDS(d,file.path(dir,'source.rds'))
  args<-list(primaryRawData='source.rds',activeDirectory=dir,binaries=c(0,0,1),
    includeTIPreds=c('age','gender'),method='joint',categorical=list(state=c(-1,.5,2)),
    constraints=list(preserveJoint=list(c('state','retired'))),seed=22)
  list(data=d,dir=dir,args=args)
}

joint_praw_mask <- function(x)sort(apply(!is.na(x),1,paste0,collapse=''))

test_that('joint synthesis retains rare/all-missing rows, exact N, levels and valid tuples', {
  skip_if_not_installed('Rcpp')
  f<-joint_praw_fixture();set.seed(99);rng<-.Random.seed
  ans<-do.call(ctmaPRaw,c(f$args,list(synthesisControl=list(proposals=2000L))))
  expect_identical(.Random.seed,rng)
  original<-as.matrix(f$data[,names(ans$data)]);storage.mode(original)<-'double'
  expect_equal(nrow(ans$data),nrow(f$data))
  expect_identical(ans$N,crossprod(1*!is.na(original)))
  expect_identical(ans$N,ans$original_N)
  expect_identical(joint_praw_mask(original),joint_praw_mask(ans$data))
  for(j in seq_len(ncol(original)))expect_identical(sort(original[,j],na.last=TRUE),sort(ans$data[[j]],na.last=TRUE))
  for(k in 0:2){st<-ans$data[[paste0('state_T',k)]];r<-ans$data[[paste0('retired_T',k)]];expect_equal(r,ifelse(is.na(st),NA,as.numeric(st==2)))}
  expect_true(all(ans$constraintChecks$valid))
  expect_true(ans$calibration$final_loss<=ans$calibration$initial_loss+1e-8)
  expect_identical(ans$method,'joint');expect_true(ans$missingnessChecks$all_input_rows_retained)
  expect_false('id' %in% names(ans$data))
  expect_true(all(is.na(ans$correlation[grep('state',rownames(ans$correlation)),])))
  again<-do.call(ctmaPRaw,c(f$args,list(synthesisControl=list(proposals=2000L))))
  expect_identical(ans$data,again$data)
  expect_identical(ans$calibration,again$calibration)
})

test_that('zero-proposal initialization does not load a compiler and exports a fixed grid', {
  local_mocked_bindings(.ctmaPRawJointEngine=function(...)stop('must not compile'),.package='CoTiMA2')
  f<-joint_praw_fixture()
  ans<-do.call(ctmaPRaw,c(f$args,list(synthesisControl=list(proposals=0L),export='wide.rds',includeTimePoints=TRUE,includeTimeIntervals=TRUE)))
  out<-readRDS(file.path(f$dir,'wide.rds'))
  expect_equal(out[,names(ans$data)],ans$data)
  expect_equal(nrow(out),90L)
  expect_equal(out$T0,rep(0,90));expect_equal(out$T1,rep(1,90));expect_equal(out$T2,rep(3,90))
  expect_equal(out$dT1,rep(1,90));expect_equal(out$dT2,rep(2,90))
  expect_equal(ans$calibration$proposals,0L)
  expect_error(do.call(ctmaPRaw,c(f$args,list(synthesisControl=list(proposals=0L),export='long.rds',exportFormat='long'))),'no observed time-varying')
  expect_false(file.exists(file.path(f$dir,'long.rds')))
})

test_that('joint declarations and unsupported configurations fail explicitly', {
  f<-joint_praw_fixture();run<-function(...) {args<-f$args; extra<-list(...); args[names(extra)]<-extra; do.call(ctmaPRaw,args)}
  expect_error(ctmaPRaw(empCovMat=diag(2),empN=30,method='joint'),'requires primaryRawData')
  expect_error(ctmaPRaw(empCovMat=diag(2),empN=30,categorical='x'),'require method')
  expect_error(run(empCovMat=diag(2)),'cannot be combined')
  expect_error(run(binaries=c(0,1,1)),'both binary and categorical')
  expect_error(run(categorical=list(state=c(-1,2))),'Unlisted observed category')
  expect_error(run(categorical=list(unknown=NULL)),'Unknown categorical')
  expect_error(run(constraints=list(derive='x')),'only.*preserveJoint')
  expect_error(run(constraints=list(preserveJoint=list(c('state','retired'),c('x','state')))),'must not overlap')
  expect_error(run(constraints=list(preserveJoint=list(c('state','gender')))),'cannot mix')
  expect_error(run(synthesisControl=list(unknown=1)),'Unknown synthesisControl')
  expect_error(run(synthesisControl=list(missingness='approximate')),'preserve')
  expect_error(run(synthesisControl=list(proposals=-1)),'proposals')
  expect_error(run(synthesisControl=list(maxFeatures=1)),'maxFeatures')
})

test_that('the generalized engine handles more than four numeric and three nominal families', {
  skip_if_not_installed('Rcpp');set.seed(41);n<-35;d<-data.frame(id=seq_len(n))
  for(k in 0:1)for(j in 1:5){d[[paste0('x',j,'_T',k)]]<-rnorm(n);d[[paste0('g',j,'_T',k)]]<-sample(c(.1,.2,.3),n,TRUE)}
  dir<-tempfile('joint');dir.create(dir);saveRDS(d,file.path(dir,'d.rds'))
  ans<-ctmaPRaw(primaryRawData='d.rds',activeDirectory=dir,method='joint',categorical=paste0('g',1:5),seed=6,synthesisControl=list(proposals=150L))
  expect_equal(nrow(ans$data),n)
  expect_true(all(ans$N==n));expect_true(all(ans$constraintChecks$valid))
  for(v in grep('^g',names(ans$data),value=TRUE))expect_true(all(ans$data[[v]] %in% c(.1,.2,.3)))
})

test_that('joint handles nominal-only, constant and entirely empty data', {
  dir<-tempfile('joint');dir.create(dir)
  d<-data.frame(a_T0=c(1,2,1,2,NA),b_T0=c(3,4,3,4,NA));saveRDS(d,file.path(dir,'d.rds'))
  a<-ctmaPRaw(primaryRawData='d.rds',activeDirectory=dir,method='joint',categorical=c('a','b'),seed=1,synthesisControl=list(proposals=0L))
  expect_equal(nrow(a$data),5);expect_true(all(is.na(a$correlation)))
  saveRDS(data.frame(a_T0=c(NA_real_,NA_real_),a_T1=c(NA_real_,NA_real_)),file.path(dir,'empty.rds'))
  b<-ctmaPRaw(primaryRawData='empty.rds',activeDirectory=dir,method='joint',seed=1,synthesisControl=list(proposals=0L))
  expect_equal(nrow(b$data),2);expect_true(all(is.na(b$data)));expect_true(all(b$N==0))
})

test_that('legacy remains the default and new arguments are appended', {
  old<-c('empCovMat','empNMat','empN','studyNumber','empMeanVector','empVarVector','binaries',
    'matrixType','seed','timeout','maxBinary','tolerance','countTolerance','patternSummaries',
    'minGroupN','activeDirectory','primaryRawData','missingIn','missingOut','includeTIPreds',
    'delta_t','export','exportFormat','includeTimePoints','includeTimeIntervals',
    'keepIntegerVariables','keepIntegerTime','keepRangeOfVariables')
  expect_identical(head(names(formals(ctmaPRaw)),length(old)),old)
  expect_identical(tail(names(formals(ctmaPRaw)),4),c('method','categorical','constraints','synthesisControl'))
  S<-matrix(c(1,.3,.3,1),2)
  set.seed(10);a<-ctmaPRaw(S,empN=40)
  set.seed(10);b<-ctmaPRaw(S,empN=40,method='legacy')
  expect_identical(a,b)
  expect_false(withVisible(ctmaPRaw(S,empN=40))$visible)
  set.seed(10);abbreviated<-ctmaPRaw(S,empN=40,co=1e-6)
  expect_identical(a,abbreviated)
  expect_error(ctmaPRaw(S,empN=40,meth='joint'),'Unused argument')
})
