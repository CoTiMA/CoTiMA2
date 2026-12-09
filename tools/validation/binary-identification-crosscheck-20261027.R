root <- "/home/cdormann/SynologyDrive/R/CoTiMA2-Benchmark/binary-identification-20261027"
.libPaths(c("/home/cdormann/R/ctsem-validation-20261027",
  path.expand("~/R/ctsem-juliaFit-lib"),.libPaths()))
Sys.unsetenv(c("JULIA_HOME","JULIA_BINDIR"))
library(CoTiMA2)
ctsem::ctJuliaSetup(threads=4L,agree=TRUE)
paired <- read.csv(file.path(root,"paired-comparison.csv"))
selected <- subset(paired,abs(loglik_difference)>.001)
out <- list()
for(i in seq_len(nrow(selected))) for(direction in c("mm_to_cint","cint_to_mm")) {
  p <- selected[i,]
  source_location <- if(direction=="mm_to_cint") "MANIFESTMEANS" else "CINT"
  target_location <- if(direction=="mm_to_cint") "CINT" else "MANIFESTMEANS"
  tag <- function(location) paste(p$n,p$mu,p$replicate,p$diffusion,location,sep="-")
  source <- readRDS(file.path(root,paste0(tag(source_location),"-fit.rds")))
  target <- readRDS(file.path(root,paste0(tag(target_location),"-fit.rds")))
  pt <- target$model_spec$parameter_table; ps <- source$model_spec$parameter_table
  raw <- target$estimate$raw
  mats <- ctsem:::ctBackendParMatrices(source)
  mu <- if(source_location=="CINT") -mats$CINT[2,1]/mats$DRIFT[2,2] else mats$MANIFESTMEANS[2,1]
  for(j in which(pt$parnumber>0 & !is.na(pt$param))) {
    label <- pt$param[j]
    k <- which(ps$param==label & ps$parnumber>0)[1]
    if(!is.na(k)) raw[pt$parnumber[j]] <- source$estimate$raw[ps$parnumber[k]]
    new_value <- switch(label,c2=-mats$DRIFT[2,2]*mu,mm2=mu,
      m2=mats$T0MEANS[2,1]+if(target_location=="CINT") mu else -mu,NULL)
    if(!is.null(new_value)) {
      tr <- pt$transform[j]
      raw[pt$parnumber[j]] <- if(is.na(tr)||!nzchar(tr)) new_value else
        ctsem:::.ctDataStartInvert(tr,new_value,bound=1e8)
    }
  }
  source_value <- ctsem::ctJuliaEvaluate(source,gradient=FALSE,cores=4)$value
  target_value <- ctsem::ctJuliaEvaluate(target,raw,gradient=FALSE,cores=4)$value
  label <- paste(tag(source_location),direction,sep="-")
  warnings <- character()
  refined <- tryCatch(withCallingHandlers({
    dat <- readRDS(file.path(root,paste0("data-",paste(p$n,p$mu,p$replicate,sep="-"),".rds")))
    CoTiMA2:::.ctmaInitCtsemJuliaStudyFit(dat,target$modelbase,FALSE,
      list(inits=raw,optimcontrol=list(maxiter=500L,carefulfit=TRUE,
        stochastic=FALSE,uncertainty="hessian",finishsamples=100L)),
      priors=FALSE,cores=4L,verbose=1,estimation="ML")
  },warning=function(w) warnings <<- c(warnings,conditionMessage(w))),
    error=function(e) list(error=conditionMessage(e)))
  saveRDS(refined,file.path(root,paste0(label,"-refined.rds")))
  out[[label]] <- list(source_loglik=source$estimate$loglik,source_evaluated=source_value,
    target_evaluated=target_value,mapping_difference=target_value-source_value,
    refined_loglik=refined$estimate$loglik,error=refined$error,warnings=warnings)
  saveRDS(out,file.path(root,"crosschecks.rds"))
}
print(out)
