test_that('raw preparation retains TI-only and fully empty persons', {
  dir<-tempfile('raw');dir.create(dir)
  d<-data.frame(x_T0=c(rep(NA_real_,4),1:20),x_T1=c(rep(NA_real_,4),21:40),
    age=c(40,41,NA,NA,rep(50,20)))
  saveRDS(d,file.path(dir,'d.rds'))
  p<-CoTiMA2:::.ctmaPRawPrepareRawData('d.rds',paste0(dir,'/'),NA,'age',0,NULL)
  expect_equal(sum(vapply(p$patternSummaries,`[[`,numeric(1),'N')),nrow(d))
  expect_equal(p$N['age','age'],22)
  expect_true(any(vapply(p$patternSummaries,function(g)length(g$columns)==0,logical(1))))
  # The legacy moment engine can retain empty rows without inventing values.
  r<-suppressMessages(ctmaPRaw(primaryRawData='d.rds',activeDirectory=dir,
    includeTIPreds='age',minGroupN=3,seed=1,export='out.rds'))
  expect_equal(sum(rowSums(!is.na(r$data))==0),2)
  expect_equal(nrow(readRDS(file.path(dir,'out.rds'))),nrow(r$data))
  # The two TI-only rows remain subject to the documented minGroupN rule.
  expect_true(any(r$audit$status=='below minGroupN'))
})

test_that('wide export never changes wave labels or silently drops rows', {
  X<-data.frame(x_T0=c(NA,1,NA),x_T1=c(NA_real_,NA_real_,NA_real_),x_T2=c(7,8,NA),age=c(45,50,NA))
  layout<-list(tvNames=c('x_T0','x_T1','x_T2'),tiNames='age',vars='x',n.var=1L,Tpoints=3L,delta_t=c(2,3),columnOrder=1:4)
  out<-CoTiMA2:::.ctmaPRawExportData(X,layout,'wide',TRUE,TRUE)
  expect_equal(out[,names(X)],X)
  expect_equal(out$T0,c(0,0,0));expect_equal(out$T1,c(2,2,2));expect_equal(out$T2,c(5,5,5))
  expect_equal(out$dT1,c(2,2,2));expect_equal(out$dT2,c(3,3,3))
  expect_error(CoTiMA2:::.ctmaPRawExportData(X,layout,'long',FALSE,TRUE),'Long export cannot represent')
  long<-CoTiMA2:::.ctmaPRawExportData(X[1:2,],layout,'long',FALSE,TRUE)
  expect_equal(long$time,c(5,0,5));expect_equal(long$dT,c(0,0,5))
  expect_equal(long$x,c(7,1,8))
})

test_that('fully empty raw data retain their rows in legacy wide output', {
  dir<-tempfile('raw');dir.create(dir)
  saveRDS(data.frame(x_T0=rep(NA_real_,3),x_T1=rep(NA_real_,3)),file.path(dir,'d.rds'))
  r<-suppressMessages(ctmaPRaw(primaryRawData='d.rds',activeDirectory=dir,export='out.rds',seed=1))
  expect_equal(nrow(r$data),3);expect_true(all(is.na(r$data)))
  expect_equal(nrow(readRDS(file.path(dir,'out.rds'))),3)
  expect_true(all(r$N==0))
})
