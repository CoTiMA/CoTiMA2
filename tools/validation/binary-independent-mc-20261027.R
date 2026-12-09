# Independent Monte Carlo integration of the exact Gaussian latent trajectory.
root <- Sys.getenv("REFERENCE_ROOT","/home/cdormann/SynologyDrive/R/CoTiMA2-Benchmark/binary-identification-20261027/independent-reference")
.libPaths(c("/home/cdormann/R/ctsem-validation-20261027",path.expand("~/R/ctsem-juliaFit-lib"),.libPaths()))
library(Rcpp)
cppFunction('
NumericVector pattern_integrals(IntegerMatrix patterns, NumericVector times,
  double a, double q, double c, double mm, double m0, double v0, int draws) {
  int np=patterns.nrow(), nt=patterns.ncol();
  NumericVector sums(np); std::vector<double> f(nt),noise(nt),probs(nt);
  double eq=-c/a, stationary=q/(-2*a);
  for(int j=1;j<nt;j++) {
    double dt=times[j]-times[j-1]; f[j]=std::exp(a*dt);
    noise[j]=std::sqrt(stationary*(-std::expm1(2*a*dt)));
  }
  for(int draw=0;draw<draws;draw++) {
    double x=m0+std::sqrt(v0)*R::rnorm(0,1);
    for(int j=0;j<nt;j++) {
      if(j>0) x=eq+f[j]*(x-eq)+noise[j]*R::rnorm(0,1);
      double z=x+mm;
      probs[j]= z>=0 ? 1/(1+std::exp(-z)) : std::exp(z)/(1+std::exp(z));
    }
    for(int i=0;i<np;i++) {
      double probability=1;
      for(int j=0;j<nt;j++) {
        probability *= patterns(i,j) ? probs[j] : (1-probs[j]);
        if(probability==0) break;
      }
      sums[i]+=probability;
    }
  }
  return sums/draws;
}')
parameters <- read.csv(file.path(root,"parameters.csv"))
selected <- subset(parameters,tag %in% c("100-0-1-free-CINT","100--2.5-3-free-MANIFESTMEANS"))
out <- list()
for(i in seq_len(nrow(selected))) {
  p <- selected[i,]; dat <- read.csv(file.path(root,paste0("data-",p$data_tag,".csv")))
  times <- sort(unique(dat$time)); ids <- unique(dat$id)
  Y <- t(vapply(ids,function(id) dat$Y2[dat$id==id],numeric(length(times))))
  patterns <- unique(Y); storage.mode(patterns) <- "integer"
  counts <- tabulate(match(apply(Y,1,paste0,collapse=""),apply(patterns,1,paste0,collapse="")),nrow(patterns))
  for(batch in 1:8) {
    set.seed(20261027+batch)
    start <- proc.time()[[3]]
    prob <- pattern_integrals(patterns,times,p$a2,p$q2,p$c2,p$mm2,p$m0_2,p$v0_2,1048576L)
    stopifnot(all(prob>0))
    row <- data.frame(tag=p$tag,batch=batch,draws=1048576L,
      binary_loglik=sum(counts*log(prob)),seconds=proc.time()[[3]]-start)
    out[[paste(i,batch)]] <- row
    write.csv(do.call(rbind,out),file.path(root,"mc-comparison.csv"),row.names=FALSE)
    print(row,row.names=FALSE); flush.console()
  }
}
writeLines(as.character(Sys.time()),file.path(root,"MC_FINISHED"))
