# Explicit conversion operates on physical, draw-wise moments, never raw optimizer
# coordinates. It deliberately does not inherit the positional legacy heuristic.
.ctmaLCSConvertMoments <- function(A, mu, S, direction, tolerance=1e-10) {
  n <- nrow(A)
  if (!is.matrix(A) || n != ncol(A) || any(!is.finite(A)) ||
      length(mu) != 2*n || !identical(dim(S), c(2L*n, 2L*n)) ||
      any(!is.finite(c(mu,S))) || !isTRUE(all.equal(S,t(S),tolerance=1e-8)))
    stop('Invalid finite drift, mean or symmetric joint covariance.', call.=FALSE)
  if (min(eigen(S,symmetric=TRUE,only.values=TRUE)$values) < -1e-8*max(1,max(abs(S))))
    stop('Joint covariance must be positive semidefinite.',call.=FALSE)
  I <- diag(n); Z <- matrix(0,n,n)
  if (direction == 'ri_to_cint') {
    # z=(u0,r): within-person initial deviation and manifest RI, y=u+r.
    # dy/dt=A(y-r)=Ay+b, hence b=-Ar and x0=u0+r (total initial level).
    # T changes ALL covariance blocks, not just Var(b)=A Var(r) A'.
    # Both minus signs cancel in Var(-Ar); cross-covariances retain their signs.
    T <- rbind(cbind(I,I),cbind(Z,-A))
  } else {
    if (!is.finite(rcond(A)) || rcond(A) <= tolerance)
      stop('Reverse conversion requires nonsingular, well-conditioned DRIFT.',call.=FALSE)
    B <- solve(A)
    # z=(x0,b). r=-A^-1 b, u0=x0-r=x0+A^-1 b.
    # T^-1=[I,A^-1;0,-A^-1]. For S=[P,C;C',Q], this gives
    # Var(u0)=P+C B'+B C'+B Q B'; Cov(u0,r)=-C B'-B Q B';
    # Var(r)=B Q B'. Thus nonzero initial/intercept covariance is preserved.
    T <- rbind(cbind(I,B),cbind(Z,-B))
  }
  list(mean=drop(T %*% mu),covariance=T %*% S %*% t(T),
       stable=all(Re(eigen(A,only.values=TRUE)$values)<0))
}

.ctmaLCSExplicit <- function(object, direction, undoTimeScaling, digits, interval,
                             conditionTolerance) {
  scalar <- function(x) is.numeric(x)&&length(x)==1L&&is.finite(x)&&x>0
  if (!scalar(interval) || !scalar(conditionTolerance) || conditionTolerance>=1)
    stop('interval must be positive; conditionTolerance must be between zero and one.',call.=FALSE)
  if (!is.numeric(digits)||length(digits)!=1L||!is.finite(digits)||digits<0||digits!=round(digits))
    stop('digits must be a nonnegative integer.',call.=FALSE)
  fit <- if (!is.null(object$studyFitList) &&
      (inherits(object$studyFitList, 'ctJuliaFit') ||
       !is.null(object$studyFitList$ctstanmodelbase))) object$studyFitList else object
  native <- inherits(fit, 'ctJuliaFit')
  model <- fit$ctstanmodelbase
  if (native && is.null(model)) model <- fit$modelbase
  if (native && is.null(model)) model <- fit$model
  if (is.null(model) || (!native && is.null(fit$stanfit$transformedpars)))
    stop('Explicit conversion requires a ctsem Stan or native Julia fit with physical matrices and model metadata.',call.=FALSE)
  e <- if (!native) fit$stanfit$transformedpars else NULL
  p <- model$pars; n <- model$n.latent
  if (!is.data.frame(p) || !all(c('matrix','row','col','param','value','indvarying') %in% names(p)) ||
      length(n)!=1L || n<1 || model$n.manifest!=n)
    stop('Explicit conversion requires parameter metadata and one indicator per latent process.',call.=FALSE)
  if (length(model$TIpredNames)||length(model$TDpredNames) ||
      any(p$indvarying_study %in% TRUE))
    stop('Predictor-dependent or study-varying models are not supported.',call.=FALSE)
  if (identical(model$continuoustime, FALSE))
    stop('Explicit conversion requires a continuous-time model.',call.=FALSE)
  if (any(model$manifesttype != 0, na.rm=TRUE))
    stop('Explicit conversion currently requires continuous indicators.',call.=FALSE)
  allowed <- c('T0MEANS',if(direction=='cint_to_ri') 'CINT' else 'MANIFESTMEANS')
  if (native) {
    # Single person-level random effects only. A population covariance from a
    # study/couple level must never be relabelled as person-level RI variation.
    if (length(model$groupIDnames))
      stop('Multiple grouping levels are not supported by explicit conversion.',call.=FALSE)
    iv <- as.character(p$indvarying)
    if (any(!is.na(iv) & !iv %in% c('TRUE','FALSE','0','1',model$subjectIDname)))
      stop('Unsupported random-effect level in Julia model metadata.',call.=FALSE)
    p$indvarying <- iv %in% c('TRUE','1',model$subjectIDname)
  }
  varying <- p$indvarying %in% TRUE
  if (any(varying & !p$matrix %in% allowed))
    stop('Only initial means and the source intercept may vary between persons; varying drift/loadings or other random effects are unsupported.',call.=FALSE)
  if (any(!is.na(p$param) & grepl('[\\[\\]]',p$param)))
    stop('State-dependent/nonlinear parameter expressions are unsupported.',call.=FALSE)
  if (native) {
    # ctsem's natural popcov uses marginal SDs and raw correlations. It is an
    # exact physical covariance for positively affine random-parameter
    # transforms; nonlinear or sign-reversing transforms need another mapping.
    affine <- function(expr) {
      walk <- function(x) {
        if (is.numeric(x) && length(x)==1L) return(c(x,0))
        if (is.symbol(x) && as.character(x)=='param') return(c(0,1))
        if (!is.call(x)) stop('unsupported')
        op <- as.character(x[[1L]]); args <- lapply(as.list(x)[-1L],walk)
        if (op=='(' && length(args)==1L) return(args[[1L]])
        if (op %in% c('+','-') && length(args)==1L)
          return(if(op=='-') -args[[1L]] else args[[1L]])
        if(length(args)!=2L) stop('unsupported')
        a<-args[[1L]];b<-args[[2L]]
        if(op=='+') return(a+b)
        if(op=='-') return(a-b)
        if(op=='*' && a[2L]==0) return(a[1L]*b)
        if(op=='*' && b[2L]==0) return(b[1L]*a)
        if(op=='/' && b[2L]==0 && b[1L]!=0) return(a/b[1L])
        stop('unsupported')
      }
      tryCatch({z<-walk(parse(text=expr)[[1L]]);all(is.finite(z))&&z[2L]>0},
               error=function(e) FALSE)
    }
    if (any(varying) && (!'transform' %in% names(p) ||
        !all(vapply(as.character(p$transform[varying]),affine,logical(1)))))
      stop('Julia random effects require positive affine parameter transforms for exact physical covariance conversion.',call.=FALSE)
    # Public backend dispatch; no estimation or uncertainty generation. ctsem
    # uses stored draws when present, otherwise the single estimated point.
    e <- ctsem::ctExtract(fit, subjectMatrices=FALSE, cores=1L)
    if (any(grepl('^popcov\\.',names(e))))
      stop('Multiple population covariance levels are unsupported.',call.=FALSE)
    expected <- if (is.matrix(fit$estimate$rawposterior)) nrow(fit$estimate$rawposterior) else 1L
    if (!is.null(e$pop_DRIFT) && dim(e$pop_DRIFT)[1L]!=max(1L,expected))
      stop('Julia extraction changed the number of saved draws; no draws may be dropped.',call.=FALSE)
  }
  A <- e$pop_DRIFT
  if (!is.numeric(A)||length(dim(A))!=3L||!identical(dim(A)[2:3],c(as.integer(n),as.integer(n))))
    stop('Saved physical DRIFT draws are required.',call.=FALSE)
  nd <- dim(A)[1L]
  if (nd<1L) stop('No uncertainty draws available.',call.=FALSE)
  matrixDraws <- function(name,nr,nc) {
    z <- e[[paste0('pop_',name)]]
    if (is.null(z)) {
      rows <- p[p$matrix==name,,drop=FALSE]
      if(nrow(rows)!=nr*nc || anyNA(rows$value) || any(!is.na(rows$param)))
        stop('Missing physical draws or complete fixed values for ',name,'.',call.=FALSE)
      m <- matrix(NA_real_,nr,nc);m[cbind(rows$row,rows$col)]<-rows$value
      z <- array(rep(m,each=nd),c(nd,nr,nc))
    }
    if(!is.numeric(z)||!identical(dim(z),c(nd,as.integer(nr),as.integer(nc)))||any(!is.finite(z)))
      stop('Invalid physical draw array for ',name,'.',call.=FALSE)
    z
  }
  L <- matrixDraws('LAMBDA',n,n)
  if(any(vapply(seq_len(nd),function(k)max(abs(L[k,,]-diag(n)))>1e-12,logical(1))))
    stop('Explicit conversion requires identity loadings in every draw; non-identity or multiple-indicator models are unsupported.',call.=FALSE)
  t0 <- matrixDraws('T0MEANS',n,1L)
  cint <- matrixDraws('CINT',n,1L); mm <- matrixDraws('MANIFESTMEANS',n,1L)
  other <- if(direction=='cint_to_ri') mm else cint
  if(any(other!=0)) stop('The other intercept must be fixed at zero: CINT and MANIFESTMEANS cannot both contribute.',call.=FALSE)
  source <- if(direction=='cint_to_ri') cint else mm
  # popcov is the covariance of physical person-varying parameters, not the
  # posterior covariance of estimates or the raw-coordinate covariance.
  labels <- as.character(p$param[varying])
  if(anyNA(labels)||anyDuplicated(labels)||any(vapply(labels,function(x)sum(p$param %in% x)!=1L,logical(1)))) stop('Random-effect labels must be unique and untied.',call.=FALSE)
  Sdraw <- e$popcov
  if(length(labels)) {
    if(is.null(Sdraw)||length(dim(Sdraw))!=3L||dim(Sdraw)[1L]!=nd)
      stop('Saved physical popcov draws are required.',call.=FALSE)
    nm <- dimnames(Sdraw)[[2L]]; nm3 <- dimnames(Sdraw)[[3L]]
    if(is.null(nm)) {
      ms <- fit$setup$matsetup; ix <- fit$standata$indvaryingindex
      if(is.null(ms)||!all(c('param','parname','copyrow') %in% names(ms))||is.null(ix))
        stop('Cannot establish popcov parameter ordering: supply a fit with named physical covariance draws or ctsem setup indices.',call.=FALSE)
      ms <- ms[ms$param>0 & ms$copyrow==0,,drop=FALSE]
      ms <- unique(ms[,c('param','parname')]);ms <- ms[order(ms$param),]
      if(anyDuplicated(ms$param)||anyNA(ix)||any(ix<1|ix>nrow(ms)))
        stop('Ambiguous ctsem random-effect indices.',call.=FALSE)
      nm <- as.character(ms$parname[ix]);nm3<-nm
    }
    if(length(nm)!=length(labels)||!setequal(nm,labels)||anyDuplicated(nm)||
       !identical(nm,nm3)||!identical(dim(Sdraw)[2:3],rep(length(nm),2)))
      stop('Physical popcov labels do not match model random effects.',call.=FALSE)
  } else if(!is.null(Sdraw)&&length(Sdraw)) stop('Unexpected population covariance without random effects.',call.=FALSE)
  # The initial-state residual covariance is separate from covariance of its
  # person-specific mean. Require zero here to avoid double counting augmented
  # ctsem initial-state covariances. Nonzero conditional T0VAR needs a separate
  # hierarchical extraction, which this explicit route does not claim to do.
  t0rows<-p[p$matrix=='T0VAR',,drop=FALSE]
  if(nrow(t0rows)!=n*n||anyNA(t0rows$value)||any(t0rows$value!=0)||any(!is.na(t0rows$param)))
    stop('Explicit conversion requires fixed zero T0VAR: initial-state variation must be represented by T0MEANS random effects.',call.=FALSE)
  if(is.logical(undoTimeScaling)&&length(undoTimeScaling)==1L&&!is.na(undoTimeScaling))
    s<-if(undoTimeScaling) .ctmaSummaryTimeFactor(object) else 1
  else if(scalar(undoTimeScaling)) s<-undoTimeScaling
  else stop('undoTimeScaling must be TRUE, FALSE or a positive scale factor.',call.=FALSE)
  latent <- model$latentNames
  if(length(latent)!=n||anyDuplicated(latent)||anyNA(latent)) stop('Unique latent names required.',call.=FALSE)
  targetNames <- c(paste0(if(direction=='cint_to_ri') 'InitialDeviation_' else 'InitialLevel_',latent),
                   paste0(if(direction=='cint_to_ri') 'ManifestRI_' else 'CTIntercept_',latent))
  means<-matrix(NA_real_,nd,2*n,dimnames=list(NULL,targetNames))
  covs<-array(NA_real_,c(nd,2*n,2*n),dimnames=list(NULL,targetNames,targetNames))
  transitions<-array(NA_real_,c(nd,n,n)); constants<-matrix(NA_real_,nd,n)
  stable<-logical(nd)
  for(k in seq_len(nd)) {
    S<-matrix(0,2*n,2*n)
    if(length(labels)) {
      v<-p[match(nm,p$param),,drop=FALSE]
      pos<-v$row+ifelse(v$matrix=='T0MEANS',0,n)
      if(any(v$col!=1L)||any(pos<1|pos>2*n)||anyDuplicated(pos)) stop('Unsupported random-effect cell mapping.',call.=FALSE)
      S[pos,pos]<-Sdraw[k,,]
    }
    mu<-c(t0[k,,],source[k,,]);Ak<-matrix(A[k,,],n,n)*s
    if(direction=='cint_to_ri') {
      # t_model=s*t_original: A_original=s*A_model, b_original=s*b_model.
      # Scale both rows AND columns of the full joint covariance before inversion.
      D<-diag(c(rep(1,n),rep(s,n)));mu<-drop(D%*%mu);S<-D%*%S%*%D
    }
    z<-tryCatch(.ctmaLCSConvertMoments(Ak,mu,S,direction,conditionTolerance),
                error=function(err)stop('Draw ',k,': ',conditionMessage(err),call.=FALSE))
    means[k,]<-z$mean;covs[k,,]<-z$covariance;stable[k]<-z$stable
    # F=exp(A*Delta); F-I is the LCS proportional/coupling matrix. The
    # discrete constant is integral_0^Delta exp(A*u)b du, NOT b itself.
    # An augmented exponential avoids requiring A^-1 in the forward direction.
    b<-if(direction=='cint_to_ri') mu[n+seq_len(n)] else z$mean[n+seq_len(n)]
    E<-OpenMx::expm(rbind(cbind(Ak,b),rep(0,n+1))*interval)
    if(any(!is.finite(c(z$mean,z$covariance,E))))
      stop('Draw ',k,': conversion overflowed; no draws were discarded.',call.=FALSE)
    transitions[k,,]<-E[seq_len(n),seq_len(n),drop=FALSE]-diag(n)
    constants[k,]<-E[seq_len(n),n+1]
  }
  if(any(!stable)) warning(sum(!stable),' draw(s) have non-stable drift: conversion is algebraic; these RIs are not attracting long-term equilibria.',call.=FALSE)
  # Transform each draw first. Inverting the mean A or exponentiating its mean
  # generally differs from summarizing transformed posterior/approximation draws.
  values<-means;colnames(values)<-paste0('Mean_',targetNames)
  for(j in seq_len(2*n)) for(i in j:(2*n))
    values<-cbind(values,stats::setNames(data.frame(covs[,i,j]),paste0('Cov_',targetNames[i],'__',targetNames[j])))
  for(j in seq_len(n)) for(i in seq_len(n))
    values<-cbind(values,stats::setNames(data.frame(transitions[,i,j]),paste0(if(i==j)'LCSProportion_' else 'LCSCoupling_',latent[j],'_to_',latent[i])))
  colnames(constants)<-paste0('LCSConstantChange_',latent)
  values<-cbind(values,constants)
  ans<-t(vapply(as.data.frame(values),function(x)c(est=mean(x),SD=if(length(x)>1)stats::sd(x) else NA_real_,
    LL=if(length(x)>1)stats::quantile(x,.025,names=FALSE) else NA_real_,UL=if(length(x)>1)stats::quantile(x,.975,names=FALSE) else NA_real_),numeric(4)))
  ans<-round(ans,digits)
  attr(ans,'conversion')<-list(backend=if(native)'ctsemjulia' else 'stan', uncertaintyAvailable=nd>1L, direction=direction,scaleFactor=s,interval=interval,stable=stable,
    initialState='Person-specific initial state; fixed zero conditional T0VAR',
    uncertainty='Saved physical draws; no claim of identification or valid posterior approximation')
  attr(ans,'convertedDraws')<-list(mean=means,covariance=covs,lcsEffects=transitions,lcsConstantChange=constants)
  ans
}
