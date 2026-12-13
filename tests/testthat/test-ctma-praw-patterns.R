test_that('pattern synthesis preserves moments, caps N and audits omissions', {
set.seed(42)
X <- cbind(C=rnorm(100), S=rbinom(100,1,.4), C2=rnorm(100), S2=rbinom(100,1,.5))
X[61:80,3:4] <- NA
X[81:100,1:2] <- NA
groups <- split(seq_len(nrow(X)), apply(!is.na(X),1,paste0,collapse=''))
summaries <- lapply(groups,function(rows) {
  ix <- which(!is.na(X[rows[1],])); b <- X[rows,ix,drop=FALSE]
  list(N=length(rows),columns=ix,mean=colMeans(b),covariance=cov(b))
})
N <- crossprod(1L*!is.na(X)); R <- cor(X,use='pairwise.complete.obs')
a <- ctmaPRaw(R, empNMat=N, binaries=c(0,1), matrixType="correlation", patternSummaries=summaries, minGroupN=20)
stopifnot(all(a$N==N),max(abs(a$correlation-R))<1e-8,
          all(na.omit(unlist(a$data[c(2,4)])) %in% c(0,1)))
b <- ctmaPRaw(R, empNMat=N, binaries=c(0,1), matrixType="correlation", patternSummaries=summaries, minGroupN=21)
stopifnot(all(b$N<=N),any(b$N<N),nrow(b$data)==60)
bad <- N; bad[1,1] <- bad[1,1]+1
stopifnot(inherits(try(ctmaPRaw(R, empNMat=bad, binaries=c(0,1), matrixType="correlation", patternSummaries=summaries),silent=TRUE),'try-error'))
# A binary column constant within a pattern must remain binary and constant.
Z <- cbind(C=rnorm(30),S=rep(1,30))
c <- ctmaPRaw(suppressWarnings(cor(Z)), empNMat=matrix(30,2,2),
  binaries=c(0,1), matrixType="correlation",
  patternSummaries=list(list(N=30,columns=1:2,mean=colMeans(Z),covariance=cov(Z))))
stopifnot(all(c$data$S==1),abs(var(c$data$C)-var(Z[,1]))<1e-8)

# An unsuccessful group is audited and its observations are not replenished.
broken <- summaries
broken[[1]]$covariance[1,1] <- -1
failed <- ctmaPRaw(R, empNMat=N, binaries=c(0,1), matrixType="correlation",
                   patternSummaries=broken)
expect_true(all(failed$N <= N))
expect_true(any(grepl("synthesis failure", failed$audit$status)))
expect_equal(failed$lostN, N-failed$N)
expect_error(ctmaPRaw(R, empNMat=N, binaries=c(0,1), matrixType="correlation",
  patternSummaries=summaries, minGroupN=1000), "No groups")
broken <- summaries; broken[[1]]$columns[1] <- 1.5
expect_error(ctmaPRaw(R, empNMat=N, binaries=c(0,1), matrixType="correlation",
  patternSummaries=broken), "group definition")

})

test_that('pattern synthesis handles singleton, constant and unobserved columns', {
  g <- list(list(N=30, columns=1L, mean=.4, covariance=matrix(30/29*.4*.6)),
            list(N=20, columns=2L, mean=3, covariance=matrix(0)),
            list(N=2, columns=integer(), mean=numeric(), covariance=matrix(numeric(),0,0)))
  n <- diag(c(30,20,0)); r <- matrix(NA_real_,3,3); r[1,1] <- 1
  set.seed(31); before <- .Random.seed
  a <- ctmaPRaw(r,empNMat=n,binaries=c(1,0,0),matrixType='correlation',
                patternSummaries=g,seed=8)
  expect_identical(.Random.seed,before)
  expect_equal(unname(a$N),n)
  expect_true(all(na.omit(a$data$V1) %in% 0:1))
  expect_true(all(na.omit(a$data$V2)==3))
  expect_true(all(is.na(a$data$V3)))
  # since the 2026-12-13 row fix, an empty pattern is retained as all-NA rows
  expect_equal(a$audit$N_synthetic,c(30,20,2))
  expect_identical(nrow(a$data), 52L)
  err <- tryCatch(ctmaPRaw(r,empNMat=n,binaries=c(1,0,0),matrixType='correlation',
                           patternSummaries=g,minGroupN=100),error=identity)
  expect_s3_class(err,'ctma_synthesis_error')
  expect_equal(nrow(err$audit),3)
  expect_true(all(err$audit$N_synthetic==0))
})
