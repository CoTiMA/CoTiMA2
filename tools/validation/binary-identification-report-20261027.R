root <- "/home/cdormann/SynologyDrive/R/CoTiMA2-Benchmark/binary-identification-20261027"
results <- readRDS(file.path(root,"results.rds"))
value <- function(x) if(length(x)) x[[1]] else NA
rows <- lapply(names(results),function(tag) {
  x <- results[[tag]]
  data.frame(tag=tag,n=x$n,mu=x$mu,replicate=x$replicate,
    diffusion=x$diffusion,location=x$location,status=x$status,
    observed_prevalence=x$observed_prevalence,seconds=x$seconds,
    converged=value(x$optim$converged),gradient=value(x$optim$gradient_norm),
    loglik=value(x$loglik),initial_loglik=value(x$initial_loglik),
    drift=value(x$estimate['drift']),drift_se=value(x$se['drift']),
    diffusion_variance=value(x$estimate['diffusion_variance']),
    diffusion_se=value(x$se['diffusion_variance']),
    location_estimate=value(x$estimate['location']),
    warnings=paste(unique(x$warnings),collapse=" | "),error=value(x$error))
})
tab <- do.call(rbind,rows)
write.csv(tab,file.path(root,"comparison.csv"),row.names=FALSE)
cat("Completed:",sum(tab$status=="completed"),"/",nrow(tab),"\n")
print(tab[,c('n','mu','replicate','diffusion','location','status','converged',
  'drift','drift_se','diffusion_variance','diffusion_se')],row.names=FALSE)
ok <- subset(tab,status=="completed")
if(nrow(ok)) {
  ok$drift_absolute_error <- abs(ok$drift+.6)
  ok$diffusion_absolute_error <- abs(ok$diffusion_variance-1)
  cat("\nMedian descriptive errors; only three replications per condition:\n")
  print(aggregate(cbind(drift_absolute_error,diffusion_absolute_error,drift_se)~
    n+mu+diffusion+location,ok,median),row.names=FALSE)
  mm <- subset(ok,location=="MANIFESTMEANS")
  ci <- subset(ok,location=="CINT")
  paired <- merge(mm,ci,by=c("n","mu","replicate","diffusion"),suffixes=c('_mm','_cint'))
  paired$loglik_difference <- paired$loglik_cint-paired$loglik_mm
  paired$drift_difference <- paired$drift_cint-paired$drift_mm
  write.csv(paired,file.path(root,"paired-comparison.csv"),row.names=FALSE)
  cat("\nPaired likelihood differences:\n")
  print(paired[,c('n','mu','replicate','diffusion','loglik_difference','drift_difference')],row.names=FALSE)
}
cat("\nWarnings/errors:\n")
print(tab[nzchar(tab$warnings)|tab$status!="completed",c('tag','warnings','error')],row.names=FALSE)
