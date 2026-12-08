make_data<-function(n=120,k=6) {
  B<-matrix(rbinom(n*k,1,.35),n,k)
  C<-B*.8+matrix(rnorm(n*k),n,k)
  X<-matrix(NA_real_,n,2*k)
  X[,seq(1,2*k,2)]<-C; X[,seq(2,2*k,2)]<-B
  colnames(X)<-as.vector(rbind(paste0('C',1:k),paste0('B',1:k)))
  X
}
test_that('six-wave mixed sample matches all empirical moments',{
 skip_if_not_installed('lpSolve')
 set.seed(91); X<-make_data()
 r<-ctmaPRaw(cov(X),empN=nrow(X),empMeanVector=colMeans(X),binaries=c(0,1),seed=44,timeout=5)
 Y<-as.matrix(r$data)
 expect_equal(colMeans(Y),colMeans(X),tolerance=1e-8)
 expect_equal(cov(Y),cov(X),tolerance=1e-8)
 expect_equal(cor(Y),cor(X),tolerance=1e-8)
 expect_true(all(Y[,seq(2,12,2)] %in% c(0,1)))
 expect_equal(crossprod(Y[,seq(2,12,2)]),crossprod(X[,seq(2,12,2)]))
 expect_identical(r$diagnostics$solver,'lpSolve')
 expect_equal(r$data,ctmaPRaw(cov(X),empN=nrow(X),empMeanVector=colMeans(X),binaries=c(0,1),seed=44,timeout=5)$data)
 cat('\nSix-wave max errors: ',r$diagnostics$max_mean_error,r$diagnostics$max_covariance_error,r$diagnostics$max_correlation_error,'\n')
})
test_that('direct small cases, correlation input and constant N matrix work',{
 for(k in 1:2) {
  set.seed(k); X<-make_data(100,k)
  r<-ctmaPRaw(cor(X),empNMat=matrix(100,2*k,2*k),empMeanVector=colMeans(X),
      empVarVector=diag(cov(X)),binaries=c(0,1),matrixType='correlation',seed=2)
  expect_equal(cov(r$data),cov(X),tolerance=1e-8)
  expect_identical(r$diagnostics$solver,'direct')
 }
})
test_that('singular binary and continuous targets are supported',{
 set.seed(3); X<-make_data(50,2); X[,4]<-X[,2]; X[,3]<-2*X[,1]+X[,2]
 r<-ctmaPRaw(cov(X),empN=50,empMeanVector=colMeans(X),binaries=c(0,1),seed=3)
 expect_equal(cov(r$data),cov(X),tolerance=1e-8)
})
test_that('all-binary targets work and failures are explicit',{
 set.seed(9); X<-make_data(100,2)[,c(2,4)]
 r<-ctmaPRaw(cov(X),empN=100,empMeanVector=colMeans(X),binaries=1)
 expect_equal(cov(r$data),cov(X),tolerance=1e-8)
 expect_error(ctmaPRaw(cov(X),empN=100,empMeanVector=colMeans(X),binaries=c(1,0,1)),'length')
 expect_error(ctmaPRaw(cov(X),empN=100,empNMat=matrix(c(100,99,99,100),2),empMeanVector=colMeans(X),binaries=1),'listwise')
 expect_error(ctmaPRaw(cov(X),empN=101,empMeanVector=colMeans(X),binaries=1),'noninteger')
 expect_error(ctmaPRaw(cor(X),empN=100,empMeanVector=c(0,.3),binaries=1),'constant')
 expect_error(ctmaPRaw(diag(18),empN=100,empMeanVector=rep(.5,18),binaries=c(0,1)),'limit')
 # Three balanced binaries with pairwise disjoint sets of 5 ones cannot fit in 10 rows.
 S<-matrix(-.25*10/9,3,3);diag(S)<-.25*10/9
 expect_error(ctmaPRaw(S,empN=10,empMeanVector=rep(.5,3),binaries=1),'positive semidefinite')
 skip_if_not_installed('lpSolve')
 # PSD and pairwise-feasible is insufficient: each of 3 margins is 10/20,
 # each joint count is 3, but these totals have no joint binary distribution.
 S<-matrix(-2/19,3,3);diag(S)<-5/19
 err<-tryCatch(ctmaPRaw(S,empN=20,empMeanVector=rep(.5,3),binaries=1,timeout=2),error=identity)
 expect_s3_class(err,'ctma_synthesis_error')
 expect_identical(err$status,'infeasible_joint_distribution')
})
test_that('several six-wave targets are matched with a full family vector',{
 skip_if_not_installed('lpSolve')
 for(seed in 1:4) {
  set.seed(seed);X<-make_data(150,6)
  r<-ctmaPRaw(cov(X),empN=150,empMeanVector=colMeans(X),binaries=rep(c(0,1),6),seed=seed,timeout=3)
  expect_equal(cov(r$data),cov(X),tolerance=1e-8)
 }
})
test_that('seed is local and legacy Gaussian path is identical',{
 set.seed(77); X<-make_data(40,1); before<-.Random.seed
 invisible(ctmaPRaw(cov(X),empN=40,empMeanVector=colMeans(X),binaries=c(0,1),seed=10))
 expect_identical(.Random.seed,before)
 set.seed(1); old<-ctmaPRaw(empCovMat=diag(2),empN=30)
 set.seed(1); new<-ctmaPRaw(empCovMat=diag(2),empN=30,binaries=c(0,0))
 expect_identical(new,old)
})

test_that('mixed synthesis validates controls and restores RNG after errors', {
  x <- cbind(C=seq_len(40), B=rep(0:1,20))
  run <- function(...) ctmaPRaw(cov(x), empN=40, empMeanVector=colMeans(x),
                                binaries=c(0,1), ...)
  expect_error(run(tolerance=NA_real_), 'tolerances')
  expect_error(run(countTolerance=.2), 'tolerances')
  expect_error(run(timeout=0), 'timeout')
  expect_error(run(maxBinary=1.5), 'limit')
  expect_error(run(empNMat=matrix(41,2,2)), 'disagree')
  expect_error(ctmaPRaw(cor(x), empN=40, empMeanVector=colMeans(x),
                       binaries=c(0,1), matrixType='correlation'), 'empVarVector')
  set.seed(82); before <- .Random.seed
  s <- matrix(-2/19,3,3); diag(s) <- 5/19
  try(ctmaPRaw(s, empN=20, empMeanVector=rep(.5,3), binaries=1, seed=10), silent=TRUE)
  expect_identical(.Random.seed,before)
})
