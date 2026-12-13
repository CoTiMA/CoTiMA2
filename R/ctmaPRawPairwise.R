# Internal synthesis from aggregate missingness-pattern moments.
.ctmaPRawPairwise <- function(summaries, empNMat, empCorMat,
                            binaries=c(0,1), minGroupN=20L, seed=NULL,
                            timeout=30L, maxBinary=8L, tolerance=1e-8, countTolerance=1e-6) {
  scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!scalar(tolerance) || tolerance <= 0 || !scalar(countTolerance) ||
      countTolerance <= 0 || countTolerance >= 0.1) stop('Invalid numeric tolerances.')
  if (!scalar(timeout) || timeout < 1 || timeout != round(timeout) || timeout > .Machine$integer.max)
    stop('timeout must be a positive integer number of seconds.')
  if (!scalar(maxBinary) || maxBinary < 1 || maxBinary > 12 || maxBinary != round(maxBinary))
    stop('maxBinary must be an integer between 1 and 12.')
  if (!is.matrix(empCorMat) || !is.numeric(empCorMat) ||
      nrow(empCorMat) < 1L || nrow(empCorMat) != ncol(empCorMat) ||
      !isSymmetric(empCorMat) || any(is.infinite(empCorMat)) ||
      any(abs(empCorMat[is.finite(empCorMat)]) > 1 + tolerance))
    stop('Invalid target correlations.')
  if (any(abs(diag(empCorMat)[is.finite(diag(empCorMat))] - 1) > tolerance))
    stop('Finite target correlation diagonal entries must equal one.')
  p <- ncol(empCorMat)
  column_names <- colnames(empCorMat)
  if (is.null(column_names)) column_names <- paste0('V', seq_len(p))
  if (!is.list(summaries) || !length(summaries)) stop('Supply a nonempty list of pattern summaries.')
  if(!length(binaries) || anyNA(binaries) || any(!binaries %in% c(0,1)) ||
     p%%length(binaries)!=0) stop('Invalid binaries family vector.')
  fam<-rep(binaries,length.out=p)
  if(!is.matrix(empNMat) || !is.numeric(empNMat) || !identical(dim(empNMat),c(p,p)) ||
     any(!is.finite(empNMat)) || any(empNMat<0 | empNMat!=round(empNMat)) || !isSymmetric(empNMat))
    stop('Invalid target pairwise N matrix.')
  if(!is.matrix(empCorMat) || !identical(dim(empCorMat),c(p,p))) stop('Invalid target correlations.')
  if(!is.numeric(minGroupN) || length(minGroupN)!=1 || !is.finite(minGroupN) || minGroupN!=round(minGroupN) || minGroupN<3) stop('minGroupN must be >=3.')
  if (!is.null(seed)) {
    oldexists <- exists('.Random.seed', .GlobalEnv, inherits=FALSE)
    if (oldexists) old <- get('.Random.seed', .GlobalEnv)
    on.exit(if (oldexists) assign('.Random.seed', old, .GlobalEnv) else
      if (exists('.Random.seed', .GlobalEnv, inherits=FALSE))
        rm('.Random.seed', envir=.GlobalEnv), add=TRUE)
    set.seed(seed)
  }
  target_from_groups<-matrix(0,p,p)
  for(g in summaries) {
    if (!is.list(g)) stop("Invalid group definition.")
    ix<-g$columns
    if(!is.numeric(g$N) || length(g$N)!=1 || !is.finite(g$N) || g$N<1 || g$N!=round(g$N) ||
        !is.numeric(ix) || any(!is.finite(ix)) || any(ix!=round(ix)) || any(ix<1 | ix>p) || anyDuplicated(ix)) stop('Invalid group definition.')
    target_from_groups[ix,ix]<-target_from_groups[ix,ix]+g$N
  }
  if(any(target_from_groups != empNMat))
    stop('Pattern totals do not reproduce the original N matrix.')
  blocks<-list(); audit<-list(); informative<-0L
  for(i in seq_along(summaries)) {
    g<-summaries[[i]]; ix<-g$columns; n<-g$N
    reason<-NULL; block<-NULL; errs<-c(NA_real_,NA_real_); cor_error<-NA_real_
    if(!length(ix)) {block<-matrix(NA_real_,n,p);errs<-c(0,0)}
    else if(n<minGroupN) reason<-'below minGroupN'
    else {
      block<-tryCatch({
        mu<-g$mean; S<-g$covariance
        if(!is.numeric(mu) || length(mu)!=length(ix) || any(!is.finite(mu)) ||
           !is.numeric(S) || any(!is.finite(S)) ||
           !identical(dim(S),c(length(ix),length(ix))) || !isSymmetric(S, tol=tolerance) ||
           any(diag(S)<0)) stop('Malformed group moments.')
        varying<-which(diag(S)>0)
        constant<-setdiff(seq_along(ix),varying)
        if(any(S[constant,,drop=FALSE]!=0)) stop('Invalid constant-column covariance.')
        B<-matrix(rep(mu,each=n),n,length(ix))
        if(length(varying)) {
          sv<-S[varying,varying,drop=FALSE]; mv<-mu[varying]; fv<-fam[ix[varying]]
          if(any(fv==1)) {
            ans<-.ctmaPRawMixed(sv,empN=n,empMeanVector=mv,binaries=fv,
                               matrixType='covariance',timeout=timeout, maxBinary=maxBinary,
                               tolerance=tolerance, countTolerance=countTolerance)
            B[,varying]<-as.matrix(ans$data)
          } else {
            scales <- sqrt(diag(sv))
            standardized <- sv / outer(scales, scales)
            ee<-eigen((standardized+t(standardized))/2,symmetric=TRUE)
            if(min(ee$values)< -tolerance*max(1,max(ee$values))) stop('Non-PSD covariance.')
            keep<-which(ee$values>tolerance*max(1,max(ee$values))); r<-length(keep)
            if(r>n-1) stop('Insufficient residual rank.')
            Z<-matrix(0,n,length(varying))
            if(r) {
              G<-matrix(stats::rnorm(n*r),n,r);G<-sweep(G,2,colMeans(G),'-')
              Q<-qr.Q(qr(G))[,seq_len(r),drop=FALSE]
              Z<-sqrt(n-1)*Q%*%diag(sqrt(ee$values[keep]),r)%*%t(ee$vectors[,keep,drop=FALSE])
            }
            B[,varying]<-sweep(sweep(Z,2,scales,'*'),2,mv,'+')
          }
        }
        if(any(!B[,fam[ix]==1,drop=FALSE] %in% c(0,1))) stop('Binary support check failed.')
        errs<-c(max(abs(colMeans(B)-mu)),max(abs(stats::cov(B)-S)))
        if(errs[1]>tolerance*max(1,max(abs(mu))) || errs[2]>tolerance*max(1,max(abs(S))))
          stop('Group moment check failed.')
        if (length(varying)) {
          cor_error <- max(abs(stats::cor(B[,varying,drop=FALSE]) -
                                stats::cov2cor(S[varying,varying,drop=FALSE])))
          if (!is.finite(cor_error) || cor_error > tolerance*10)
            stop('Group correlation check failed.')
        }
        full<-matrix(NA_real_,n,p); full[,ix]<-B; full
      },error=function(e) {reason<<-paste('synthesis failure:',conditionMessage(e));NULL})
    }
    if(!is.null(block)) {
      blocks[[length(blocks)+1L]]<-block
      # empty patterns carry no information; they alone do not count as a synthesis
      if(length(ix)) informative<-informative+1L
    }
    audit[[i]]<-data.frame(group=i,N_original=n,N_synthetic=if(is.null(block)) 0 else n,
      observed_columns=paste(column_names[ix],collapse=';'),
      status=if(is.null(reason)) 'retained' else reason,
      max_mean_error=errs[1],max_covariance_error=errs[2],
      max_correlation_error=cor_error)
  }
  # Fail when nothing but empty patterns would remain although persons with
  # observations exist; an input without any observation keeps its empty rows.
  has_observed<-any(vapply(summaries,function(g) length(g$columns)>0L && g$N>0,logical(1)))
  if(!length(blocks) || (!informative && has_observed)) {
    failed_audit<-do.call(rbind, audit); failed_audit$N_synthetic<-0
    stop(structure(
    list(message='No groups could be synthesized; see the error audit field.',
         call=NULL, status='no_groups', audit=failed_audit),
    class=c('ctma_synthesis_error', 'error', 'condition')))
  }
  Y<-do.call(rbind,blocks);Y<-Y[sample.int(nrow(Y)),,drop=FALSE];colnames(Y)<-column_names
  N<-crossprod(1L*(!is.na(Y)));lost<-empNMat-N
  if(any(lost<0)) stop('INTERNAL ERROR: synthesized pairwise N exceeds original.')
  R<-suppressWarnings(stats::cor(Y,use='pairwise.complete.obs'))
  delta<-R-empCorMat
  lower <- lower.tri(lost, diag=TRUE)
  list(data=as.data.frame(Y), problems=if (any(lost > 0)) 'Some patterns were omitted; see audit.' else NULL,
       overallLostN=sum(lost[lower]),
       relativeLostN=if (sum(empNMat[lower]) > 0) sum(lost[lower])/sum(empNMat[lower]) else 0,
       correlation=R,N=N,lostN=lost,
       original_correlation=empCorMat,original_N=empNMat,
       correlation_difference=delta,audit=do.call(rbind,audit),
       diagnostics=list(original_persons=sum(vapply(summaries,function(g) g$N,numeric(1))),
         synthetic_persons=nrow(Y),minGroupN=minGroupN,
         max_N_excess=max(N-empNMat),max_pairwise_N_loss=max(lost),
         max_absolute_correlation_difference=if(any(is.finite(delta))) max(abs(delta),na.rm=TRUE) else NA_real_,
         finite_original_correlations_lost=sum(is.finite(empCorMat)&!is.finite(R)),
         exact_N=all(lost==0),method='missingness-pattern moment synthesis',seed=seed))
}
