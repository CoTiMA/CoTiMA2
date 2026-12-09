# Paired ML identification pilot; native adapter, no person/study random effects.
root <- "/home/cdormann/SynologyDrive/R/CoTiMA2-Benchmark/binary-identification-20261027"
dir.create(root,recursive=TRUE,showWarnings=FALSE)
.libPaths(c("/home/cdormann/R/ctsem-validation-20261027",
  path.expand("~/R/ctsem-juliaFit-lib"),.libPaths()))
Sys.unsetenv(c("JULIA_HOME","JULIA_BINDIR"))
library(CoTiMA2)
ctsem::ctJuliaSetup(threads=4L,agree=TRUE)
times <- c(0,.5,1,2,3,5,7,10)
simulate <- function(n,mu,seed) {
  set.seed(seed)
  a <- c(-.4,-.6); q <- c(1,1)
  stationary <- q/(-2*a)
  do.call(rbind,lapply(seq_len(n),function(id) {
    z <- matrix(0,length(times),2)
    z[1,] <- rnorm(2,0,sqrt(stationary))
    for(j in 2:length(times)) {
      f <- exp(a*(times[j]-times[j-1]))
      z[j,] <- f*z[j-1,]+rnorm(2,0,sqrt(stationary*(1-f^2)))
    }
    data.frame(id=id,time=times,Y1=z[,1]+rnorm(length(times),0,.1),
      Y2=rbinom(length(times),1,plogis(z[,2]+mu)))
  }))
}
make_model <- function(location,diffusion) {
  cint <- location=="CINT"
  m <- ctsem::ctModel(type="ct",manifestNames=c("Y1","Y2"),
    latentNames=c("eta1","eta2"),LAMBDA=diag(2),manifesttype=c(0,1),
    DRIFT=matrix(c("a1",0,0,"a2"),2),
    DIFFUSION=matrix(c("q1",0,0,if(diffusion=="free") "q2" else 1),2),
    CINT=matrix(c(0,if(cint) "c2" else 0),2),
    MANIFESTMEANS=matrix(c(0,if(cint) 0 else "mm2"),2),
    MANIFESTVAR=diag(c(.01,0)),T0MEANS=matrix(c(0,"m2"),2),
    T0VAR=matrix(c("v1",0,0,"v2"),2))
  m$pars$indvarying <- FALSE
  m
}
starts <- function(spec,location,mu) {
  target <- c(a1=-.4,a2=-.4,q1=1,q2=1,c2=.4*mu,mm2=mu,
    m2=if(location=="CINT") mu else 0,v1=1,v2=1)
  pt <- spec$parameter_table
  raw <- rep(0,ctsem:::.ctBackendNpar(spec))
  for(label in names(target)) {
    row <- which(pt$param==label & pt$parnumber>0)[1]
    if(is.na(row)) next
    tr <- pt$transform[row]
    raw[pt$parnumber[row]] <- if(is.na(tr)||!nzchar(tr)) target[[label]] else
      ctsem:::.ctDataStartInvert(tr,target[[label]],bound=15)
  }
  raw
}
quantities <- function(fit,raw,location) {
  m <- ctsem:::ctBackendParMatrices(fit,raw=raw)
  a <- m$DRIFT[2,2]; q <- m$DIFFUSIONcov[2,2]
  mu <- if(location=="CINT") -m$CINT[2,1]/a else m$MANIFESTMEANS[2,1]
  c(drift=a,diffusion_variance=q,location=mu,stationary_variance=q/(-2*a))
}
all_results <- list()
for(n in c(100L,400L)) for(mu in c(0,-2.5)) for(rep in 1:3) {
  seed <- 20261027L+n+1000L*rep+if(mu==0) 0L else 10000L
  dat <- simulate(n,mu,seed)
  datatag <- paste(n,mu,rep,sep="-")
  saveRDS(dat,file.path(root,paste0("data-",datatag,".rds")))
  for(diffusion in c("free","fixed")) {
    reference <- NULL
    for(location in c("MANIFESTMEANS","CINT")) {
      tag <- paste(datatag,diffusion,location,sep="-")
      writeLines(tag,file.path(root,"CURRENT")); cat("\nSTART",tag,"\n")
      warnings <- character(); start <- proc.time()[[3]]
      result <- tryCatch(withCallingHandlers({
        model <- make_model(location,diffusion)
        spec <- ctsem::ctFit(dat,model,backend="julia",fit=FALSE,
          priors=FALSE,cores=4,verbose=0)
        init <- starts(spec,location,mu)
        initial <- ctsem::ctJuliaEvaluate(spec,init,gradient=TRUE,cores=4)$value
        if(is.null(reference)) reference <- initial
        if(abs(initial-reference)>1e-4) stop("Paired starting likelihood mismatch: ",initial-reference)
        args <- list(inits=init,optimcontrol=list(maxiter=300L,
          carefulfit=FALSE,stochastic=FALSE,uncertainty="hessian",finishsamples=100L))
        fit <- CoTiMA2:::.ctmaInitCtsemJuliaStudyFit(dat,model,FALSE,args,
          priors=FALSE,cores=4L,verbose=1,estimation="ML")
        raw <- fit$estimate$raw
        estimate <- quantities(fit,raw,location)
        jac <- vapply(seq_along(raw),function(j) {
          h <- 1e-5*max(1,abs(raw[j])); up <- down <- raw
          up[j] <- up[j]+h; down[j] <- down[j]-h
          (quantities(fit,up,location)-quantities(fit,down,location))/(2*h)
        },numeric(length(estimate)))
        cov <- fit$estimate$cov
        se <- rep(NA_real_,length(estimate)); names(se) <- names(estimate)
        if(is.matrix(cov)&&all(is.finite(cov))) {
          variance <- diag(jac%*%cov%*%t(jac))
          se <- sqrt(ifelse(variance>=0,variance,NA_real_)); names(se) <- names(estimate)
        }
        saveRDS(fit,file.path(root,paste0(tag,"-fit.rds")))
        list(status="completed",estimate=estimate,se=se,
          initial_loglik=initial,loglik=fit$estimate$loglik,
          optim=fit$optim,identifiability=fit$identifiability,
          covariance=cov,parameter_table=fit$model_spec$parameter_table)
      },warning=function(w) warnings <<- c(warnings,conditionMessage(w))),
      error=function(e) list(status="error",error=conditionMessage(e)))
      result$n <- n; result$mu <- mu; result$replicate <- rep
      result$diffusion <- diffusion; result$location <- location
      result$observed_prevalence <- mean(dat$Y2)
      result$seconds <- proc.time()[[3]]-start; result$warnings <- warnings
      saveRDS(result,file.path(root,paste0(tag,"-result.rds")))
      all_results[[tag]] <- result
      saveRDS(all_results,file.path(root,"results.rds"))
      cat("END",tag,result$status,"\n")
      if(!is.null(result$error)) cat(result$error,"\n")
    }
  }
}
writeLines(capture.output(sessionInfo()),file.path(root,"sessionInfo.txt"))
writeLines(as.character(Sys.time()),file.path(root,"FINISHED"))
