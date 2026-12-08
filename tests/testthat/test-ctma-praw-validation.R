praw_pattern_call <- function(x, seed=NULL, ...) {
  ix <- split(seq_len(nrow(x)), apply(!is.na(x),1,paste0,collapse=''))
  groups <- lapply(ix, function(rows) {
    cols <- which(!is.na(x[rows[1],]))
    z <- x[rows,cols,drop=FALSE]
    list(N=length(rows), columns=cols, mean=colMeans(z), covariance=cov(z))
  })
  ctmaPRaw(suppressWarnings(cor(x,use='pairwise.complete.obs')),
           empNMat=crossprod(1L*!is.na(x)), binaries=rep(c(0,1),length.out=ncol(x)),
           matrixType='correlation', patternSummaries=groups, seed=seed, ...)
}

test_that('mixed moment matching is invariant to continuous measurement units', {
  withr::local_seed(17)
  b <- rep(0:1,20)
  x <- cbind(C=rnorm(40)+b, B=b, C2=rnorm(40), B2=rev(b))
  for (scales in list(c(1e-8,1,1e8,1), c(1e8,1,1e-8,1))) {
    z <- sweep(x,2,scales,'*')
    ans <- ctmaPRaw(cov(z),empN=40,empMeanVector=colMeans(z),binaries=c(0,1),seed=3)
    expect_equal(cor(ans$data),cor(z),tolerance=1e-8)
    expect_equal(sweep(cov(ans$data),1,scales,'/') / rep(scales,each=4),cov(x),tolerance=1e-8)
    ans <- praw_pattern_call(z,seed=3)
    expect_equal(ans$correlation,cor(z),tolerance=1e-8)
    expect_equal(unname(ans$N),matrix(40,4,4))
    expect_true(all(ans$audit$status=='retained'))
  }
})

test_that('Gaussian-only patterns retain tiny variances and correlations', {
  withr::local_seed(28)
  x <- cbind(C=rnorm(40)*1e-9, B=rep(1,40), C2=rnorm(40)*1e9, B2=rep(0,40))
  ans <- praw_pattern_call(x,seed=5)
  expect_equal(cor(ans$data[c(1,3)]),cor(x[,c(1,3)]),tolerance=1e-8)
  expect_equal(sd(ans$data$C)/sd(x[,1]),1,tolerance=1e-8)
  expect_true(all(ans$data$B==1 & ans$data$B2==0))
})

test_that('only explicit seeds restore the RNG, including initially absent RNG state', {
  withr::local_preserve_seed()
  x <- cbind(C=1:40, B=rep(0:1,20))
  set.seed(11); before <- .Random.seed
  a <- praw_pattern_call(x)
  expect_false(identical(.Random.seed,before))
  b <- praw_pattern_call(x)
  expect_false(identical(a$data,b$data))
  before <- .Random.seed
  a <- praw_pattern_call(x,seed=11)
  expect_identical(.Random.seed,before)
  expect_identical(a$data,praw_pattern_call(x,seed=11)$data)
  rm('.Random.seed',envir=.GlobalEnv)
  invisible(praw_pattern_call(x,seed=11))
  expect_false(exists('.Random.seed',envir=.GlobalEnv,inherits=FALSE))
  invisible(ctmaPRaw(cov(x),empN=40,empMeanVector=colMeans(x),binaries=c(0,1),seed=11))
  expect_false(exists('.Random.seed',envir=.GlobalEnv,inherits=FALSE))
})

test_that('binary support, rare counts, permutations and minimum sample size work', {
  for (n in c(2,3,20,101)) {
    b <- c(1,rep(0,n-1))
    x <- cbind(B=b, C=seq_len(n), B2=1-b)
    ans <- ctmaPRaw(cov(x),empN=n,empMeanVector=colMeans(x),binaries=c(1,0,1),seed=8)
    expect_equal(cov(ans$data),cov(x),tolerance=1e-8)
    expect_equal(crossprod(as.matrix(ans$data[c(1,3)])),crossprod(x[,c(1,3)]))
  }
  x <- matrix(rep(0:1,20),ncol=1,dimnames=list(NULL,'only'))
  ans <- ctmaPRaw(cor(x),empN=40,empMeanVector=colMeans(x),binaries=1,matrixType='correlation')
  expect_equal(cov(ans$data),cov(x),tolerance=1e-8)
})

test_that('solver failures are explicit and pairwise failures are audited', {
  skip_if_not_installed('lpSolve')
  withr::local_seed(10)
  x <- cbind(C=rnorm(40),B=rep(0:1,20),C2=rnorm(40),B2=rep(c(0,0,1,1),10),
             C3=rnorm(40),B3=rep(c(0,0,0,0,1,1,1,1),5))
  testthat::local_mocked_bindings(lp=function(...) list(status=7L), .package='lpSolve')
  err <- tryCatch(ctmaPRaw(cov(x),empN=40,empMeanVector=colMeans(x),binaries=c(0,1)),error=identity)
  expect_s3_class(err,'ctma_synthesis_error')
  expect_identical(err$status,'timeout')
  err <- tryCatch(praw_pattern_call(x),error=identity)
  expect_identical(err$status,'no_groups')
  expect_match(err$audit$status,'synthesis failure')
  expect_equal(err$audit$N_synthetic,0)
})


test_that('mixed synthesis is exported and correlation diagonals are checked', {
  expect_true('ctmaPRaw' %in% getNamespaceExports('CoTiMA2'))
  x <- cbind(C=1:40,B=rep(0:1,20))
  g <- list(list(N=40,columns=1:2,mean=colMeans(x),covariance=cov(x)))
  r <- cor(x); r[1,1] <- .5
  expect_error(ctmaPRaw(r,empNMat=matrix(40,2,2),binaries=c(0,1),
    matrixType='correlation',patternSummaries=g),'diagonal')
})


test_that('one-binary-predictor logistic estimates are preserved exactly', {
  cells <- expand.grid(B=0:1, X=0:1)
  x <- cells[rep(seq_len(4),c(60,20,30,50)),]
  out <- ctmaPRaw(cov(x),empN=nrow(x),empMeanVector=colMeans(x),binaries=1,seed=5)
  original <- glm(B~X,data=x,family=binomial())
  synthetic <- glm(B~X,data=out$data,family=binomial())
  expect_equal(coef(synthetic),coef(original),tolerance=1e-10)
  expect_equal(vcov(synthetic),vcov(original),tolerance=1e-10)
  expect_equal(deviance(synthetic),deviance(original),tolerance=1e-10)
})
