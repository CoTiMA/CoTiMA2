# Internal exact mixed-moment synthesis, adapted from the HAN prototype.
.ctmaPRawMixed <- function(empCovMat, empN = NULL, empNMat = matrix(0,0,0),
  empMeanVector, empVarVector = NULL, binaries = c(0,1),
  matrixType = c("covariance", "correlation"), seed = NULL,
  timeout = 30L, maxBinary = 8L, tolerance = 1e-8, countTolerance = 1e-6) {
  abort <- function(message, status = "invalid_input") {
    stop(structure(list(message = message, call = NULL, status = status),
                   class = c("ctma_synthesis_error", "error", "condition")))
  }
  if (!is.numeric(tolerance) || length(tolerance)!=1L || !is.finite(tolerance) || tolerance<=0 ||
      !is.numeric(countTolerance) || length(countTolerance)!=1L || !is.finite(countTolerance) ||
      countTolerance<=0 || countTolerance>=0.1) abort("Invalid numeric tolerances.")
  matrixType <- match.arg(matrixType)
  M <- as.matrix(empCovMat)
  if (!is.numeric(M) || nrow(M) < 1L || nrow(M) != ncol(M) ||
      any(!is.finite(M)) || !isSymmetric(M, tol = tolerance))
    abort("Supply a finite symmetric numeric matrix.")
  p <- ncol(M)
  if (!length(binaries) || anyNA(binaries) || any(!binaries %in% c(0,1)) ||
      p %% length(binaries) != 0L)
    abort("binaries must contain 0/1 and its length must divide the matrix dimension.")
  families <- rep(binaries, length.out = p)
  b <- which(families == 1); cc <- which(families == 0); k <- length(b)
  if (!k) abort("Use the ctmaPRaw wrapper for an all-Gaussian request.")
  if (!is.numeric(maxBinary) || length(maxBinary)!=1L || !is.finite(maxBinary) || maxBinary<1 || maxBinary>12 || maxBinary!=round(maxBinary) ||
      k > maxBinary) abort("Binary pattern limit exceeded; no scalable fallback is implemented.", "unsupported")
  if (!is.numeric(timeout) || length(timeout)!=1L || !is.finite(timeout) || timeout<1 || timeout!=round(timeout) || timeout>.Machine$integer.max)
    abort("timeout must be a positive integer number of seconds.")
  if (length(empNMat)) {
    if (!is.matrix(empNMat) || !is.numeric(empNMat) ||
        !identical(dim(empNMat),c(p,p)) || any(!is.finite(empNMat)) ||
        length(unique(as.vector(empNMat))) != 1L)
      abort("Binary synthesis requires a constant listwise N matrix, not pairwise Ns; supply patternSummaries and matrixType = correlation.")
    nm <- empNMat[1,1]
    if (!is.null(empN) && (length(empN)!=1L || is.na(empN) || empN != nm))
      abort("empN and empNMat disagree.")
    empN <- nm
  }
  if (!is.numeric(empN) || length(empN)!=1L || !is.finite(empN) || empN<2 || empN!=round(empN))
    abort("Supply integer listwise empN >= 2.")
  n <- empN
  mu <- as.numeric(empMeanVector)
  if (length(mu)!=p || any(!is.finite(mu))) abort("Supply one finite mean per column.")
  if (any(mu[b]<=0 | mu[b]>=1))
    abort("Binary prevalences must be strictly between 0 and 1; remove constant columns.")
  integer_counts <- function(x) {
    if (any(abs(x-round(x)) > countTolerance))
      abort("Targets imply noninteger binary counts; use full-precision, same-sample moments.",
            "infeasible_counts")
    round(x)
  }
  counts <- integer_counts(n*mu[b])
  binary_var <- n/(n-1)*mu[b]*(1-mu[b]) # SAMPLE variance, denominator N-1.
  S <- M
  if (matrixType == "correlation") {
    if (max(abs(diag(M)-1))>tolerance || any(abs(M)>1+tolerance))
      abort("Invalid correlation matrix.")
    if (is.null(empVarVector)) {
      if (length(cc)) abort("Supply empVarVector for continuous columns when using correlations.")
      variances <- binary_var
    } else variances <- as.numeric(empVarVector)
    if (length(variances)!=p || any(!is.finite(variances)) || any(variances<=0))
      abort("empVarVector must contain positive sample variances for every column.")
    S <- M * outer(sqrt(variances),sqrt(variances))
  } else if (!is.null(empVarVector)) {
    if (length(empVarVector)!=p || any(!is.finite(empVarVector)) ||
        max(abs(empVarVector-diag(S)))>tolerance*max(1,max(abs(diag(S)))))
      abort("empVarVector disagrees with covariance diagonal.")
  }
  if (any(diag(S)<=0)) abort("Remove zero/negative variance columns.")
  if (max(abs(diag(S)[b]-binary_var))>tolerance*max(1,max(binary_var)))
    abort("Binary sample variance disagrees with prevalence and N.", "infeasible_moments")
  # Work in unit continuous variances so rank decisions do not depend on units.
  target_covariance <- S
  target_means <- mu
  scales <- rep(1, p)
  scales[cc] <- sqrt(diag(S)[cc])
  S <- S / outer(scales, scales)
  mu[cc] <- 0
  es <- eigen(S,symmetric=TRUE,only.values=TRUE)$values
  if (min(es) < -tolerance*max(1,max(es))) abort("Covariance matrix is not positive semidefinite.","infeasible_moments")
  pairs <- if(k>1) utils::combn(k,2) else matrix(integer(),2,0)
  joints <- if(ncol(pairs)) vapply(seq_len(ncol(pairs)),function(i) {
    a<-pairs[1,i]; z<-pairs[2,i]
    integer_counts((n-1)*S[b[a],b[z]] + n*mu[b[a]]*mu[b[z]])
  },numeric(1)) else numeric()
  if (length(joints)) {
    low<-pmax(0,counts[pairs[1,]]+counts[pairs[2,]]-n)
    high<-pmin(counts[pairs[1,]],counts[pairs[2,]])
    if(any(joints<low | joints>high)) abort("Binary joint counts violate feasible bounds.","infeasible_counts")
  }
  if (!is.null(seed)) {
    old_exists <- exists(".Random.seed",.GlobalEnv,inherits=FALSE)
    if(old_exists) old_seed<-get(".Random.seed",.GlobalEnv)
    on.exit(if(old_exists) assign(".Random.seed",old_seed,.GlobalEnv) else
      if(exists(".Random.seed",.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv),add=TRUE)
    set.seed(seed)
  }
  patterns <- as.matrix(expand.grid(rep(list(0:1),k)))
  if(k==1) {
    pattern_counts<-c(n-counts,counts); solver<-"direct"
  } else if(k==2) {
    pattern_counts<-c(n-counts[1]-counts[2]+joints,counts[1]-joints,
                      counts[2]-joints,joints); solver<-"direct"
  } else {
    if(!requireNamespace("lpSolve",quietly=TRUE))
      abort("Install the optional lpSolve package for three or more binary columns.","missing_dependency")
    A <- rbind(rep(1,nrow(patterns)),t(patterns),
      t(vapply(seq_len(ncol(pairs)),function(i)
        patterns[,pairs[1,i]]*patterns[,pairs[2,i]],numeric(nrow(patterns)))))
    rhs<-c(n,counts,joints)
    fit<-lpSolve::lp("min", rep(0,nrow(patterns)),A,rep("=",nrow(A)),rhs,
                     all.int=TRUE,timeout=as.integer(timeout))
    if(fit$status!=0L) abort(paste("Integer solver ended with status",fit$status),
      if(fit$status==2L) "infeasible_joint_distribution" else if(fit$status==7L) "timeout" else "solver_failure")
    pattern_counts<-round(fit$solution)
    if(any(pattern_counts<0) || max(abs(A%*%pattern_counts-rhs))>countTolerance)
      abort("Integer solution failed independent count validation.","validation_failed")
    solver<-"lpSolve"
  }
  B<-patterns[rep(seq_len(nrow(patterns)),pattern_counts),,drop=FALSE]
  B<-B[sample.int(n),,drop=FALSE]
  B0<-sweep(B,2,colMeans(B),"-")
  Y<-matrix(NA_real_,n,p); Y[,b]<-B
  if(length(cc)) {
    SB<-crossprod(B0)/(n-1)
    eb<-eigen(SB,symmetric=TRUE)
    keep<-eb$values>tolerance*max(1,max(eb$values))
    V<-eb$vectors[,keep,drop=FALSE]
    inv<-if(any(keep)) V%*%diag(1/eb$values[keep],sum(keep))%*%t(V) else matrix(0,k,k)
    A<-inv%*%S[b,cc,drop=FALSE]
    if(max(abs(SB%*%A-S[b,cc,drop=FALSE]))>tolerance*max(1,max(abs(S))))
      abort("Cross-covariances incompatible with binary block rank.","infeasible_moments")
    E<-S[cc,cc,drop=FALSE]-crossprod(A,SB%*%A)
    ee<-eigen((E+t(E))/2,symmetric=TRUE)
    if(min(ee$values)< -tolerance*max(1,max(abs(S))))
      abort("Residual covariance is not positive semidefinite.","infeasible_moments")
    positive<-ee$values>tolerance*max(1,max(abs(ee$values)))
    r<-sum(positive)
    Qb<-if(any(keep)) B0%*%V%*%diag(1/sqrt((n-1)*eb$values[keep]),sum(keep)) else matrix(0,n,0)
    Q<-cbind(rep(1/sqrt(n),n),Qb)
    if(n-ncol(Q)<r) abort("N leaves insufficient residual dimensions.","insufficient_rank")
    residual<-matrix(0,n,length(cc))
    if(r) {
      G<-matrix(stats::rnorm(n*r),n,r)
      G<-G-Q%*%crossprod(Q,G)
      qrG<-qr(G,tol=tolerance)
      if(qrG$rank<r) abort("Random residual basis lost rank; try another seed.","numerical_failure")
      U<-qr.Q(qrG)[,seq_len(r),drop=FALSE]
      residual<-sqrt(n-1)*U%*%diag(sqrt(ee$values[positive]),r)%*%t(ee$vectors[,positive,drop=FALSE])
    }
    Y[,cc]<-sweep(B0%*%A+residual,2,mu[cc],"+")
  }
  if (length(cc))
    Y[,cc] <- sweep(sweep(Y[,cc,drop=FALSE], 2, scales[cc], "*"),
                    2, target_means[cc], "+")
  S <- target_covariance
  mu <- target_means
  labs<-colnames(M); if(is.null(labs)) labs<-paste0("V",seq_len(p))
  colnames(Y)<-labs
  achieved_cov<-stats::cov(Y); target_cor<-stats::cov2cor(S)
  diagnostics<-list(status="exact_within_tolerance",solver=solver,N=n,
    binaries=families, max_mean_error=max(abs(colMeans(Y)-mu)),
    max_covariance_error=max(abs(achieved_cov-S)),
    max_correlation_error=max(abs(stats::cor(Y)-target_cor)),
    max_binary_count_error=max(abs(colSums(Y[,b,drop=FALSE])-counts)),
    countTolerance=countTolerance,tolerance=tolerance)
  if(diagnostics$max_mean_error>tolerance*max(1,max(abs(mu))) ||
     diagnostics$max_covariance_error>tolerance*max(1,max(abs(S))) ||
     diagnostics$max_correlation_error>tolerance*10 ||
     diagnostics$max_binary_count_error!=0)
    abort("Generated data failed final moment verification.","validation_failed")
  list(data=as.data.frame(Y),problems=NULL,lostN=matrix(0,p,p),overallLostN=0,
       relativeLostN=0,diagnostics=diagnostics,
       binary_patterns=data.frame(patterns,count=pattern_counts),
       target=list(covariance=S,means=mu,N=n))
}
