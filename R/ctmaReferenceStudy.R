# Reference selection changes coding only; no fitting or uncertainty generation.
.ctmaReferenceInfo <- function(fit, nlatent) {
  if (!inherits(fit, "ctJuliaFit")) stop("requires a native ctsemjulia ML fit")
  settings <- fit$args$resolved
  if (!isTRUE(settings$optimize) || !identical(settings$priors, FALSE))
    stop("requires unpenalized ML")
  if (!isTRUE(fit$optim$converged) || isTRUE(fit$optim$saturated))
    stop("optimization not converged or saturated")
  if (is.null(fit$identifiability$nweak) || fit$identifiability$nweak != 0 ||
      isTRUE(fit$identifiability$negative > 0)) stop("unavailable or weak identification diagnostics")
  repair <- attr(fit$estimate$cov, "ctOptimCovFromHessian")
  flags <- c("infoNearPD", "usedNullProjection", "usedNearPD", "usedGinv", "covNearPD", "covRidgeApplied")
  if (is.null(repair) || any(vapply(flags, function(n) !identical(repair[[n]], FALSE), logical(1))) ||
      length(repair$repairSteps)) stop("unavailable or repaired Hessian covariance")
  if (is.null(fit$transformedpars) || is.null(dim(fit$estimate$rawposterior)) ||
      nrow(fit$estimate$rawposterior) <= nlatent^2) stop("insufficient cached uncertainty draws")
  draws <- ctsem::ctExtract(fit, subjectMatrices=FALSE, nsamples="all")$pop_DRIFT
  if (length(dim(draws)) != 3L || any(dim(draws)[2:3] < nlatent)) stop("missing drift draws")
  d <- matrix(draws[,seq_len(nlatent),seq_len(nlatent),drop=FALSE], nrow=dim(draws)[1])
  if (any(!is.finite(d))) stop("nonfinite drift draws")
  v <- stats::cov(d)
  r <- tryCatch(chol(v), error=function(e) NULL)
  if (is.null(r) || rcond(v) < 1e-10) stop("singular drift covariance (including fixed drift cells)")
  -2 * sum(log(diag(r))) / ncol(d)
}

.ctmaSelectReference <- function(init, referenceStudy=NULL, inits=NULL, weighted=FALSE) {
  ids <- vapply(init$studyList, function(s) as.character(s$originalStudyNo), character(1))
  if (is.null(referenceStudy)) return(list(init=init, selection=NULL))
  if (length(referenceStudy)!=1L || is.na(referenceStudy)) stop("referenceStudy must be NULL, N, T, NT, info, or one original study ID.",call.=FALSE)
  key <- toupper(as.character(referenceStudy))
  reason <- rep("",length(ids)); score <- rep(NA_real_,length(ids))
  if (key %in% c("N","T","NT","INFO")) {
    n <- vapply(init$studyList,function(s) if(length(s$sampleSize)==1L) as.numeric(s$sampleSize) else NA_real_,numeric(1))
    t <- vapply(init$studyList,function(s) if(length(s$timePoints)==1L) as.numeric(s$timePoints) else if(length(s$delta_t)) length(s$delta_t)+1 else NA_real_,numeric(1))
    if(key=="INFO") {
      for(i in seq_along(ids)) {
        a <- tryCatch(.ctmaReferenceInfo(init$studyFitList[[i]],init$n.latent),error=function(e)e)
        if(inherits(a,"error")) reason[i]<-conditionMessage(a) else score[i]<-a
      }
    } else score <- switch(key,N=n,T=t,NT=n*t)
    eligible <- is.finite(score)
    if(key!="INFO") eligible <- eligible & score>0
    if(!any(eligible)) stop("No eligible reference study for '",referenceStudy,"'. ",paste(unique(reason[nzchar(reason)]),collapse="; "),call.=FALSE)
    chosen <- which(eligible)[which.max(score[eligible])]
  } else {
    chosen <- match(as.character(referenceStudy),ids)
    if(is.na(chosen)) stop("referenceStudy ID is not among the retained studies.",call.=FALSE)
    key <- "ID"
  }
  order <- c(seq_along(ids)[-chosen],chosen)
  if(!identical(order,seq_along(ids)) && !is.null(inits)) stop("Changing referenceStudy is incompatible with supplied raw inits; omit inits and regenerate starting values.",call.=FALSE)
  selected <- .ctmaFitStudyOrder(init,ids[order])
  record <- list(request=referenceStudy,criterion=key,study=ids[chosen],
    originalOrder=ids,studyOrder=ids[order],
    candidates=data.frame(study=ids,score=score,reason=reason),experimental=key=="INFO")
  .ctma_print_message(paste0("Study ",ids[chosen]," selected by referenceStudy = ",referenceStudy,
    if(weighted) ". This selects the omitted WEC contrast; the baseline is not this study's effect." else ". This is the dummy-coding reference study.",
    if(key=="INFO") paste0(" Experimental cached ML drift-precision criterion; ",sum(nzchar(reason))," ineligible candidate(s). See $referenceSelection$candidates.") else ""))
  list(init=selected,selection=record)
}
