# Re-evaluate exported physical parameters without CoTiMA2 or stored fit objects.
root <- Sys.getenv("REFERENCE_ROOT",getwd())
library(ctsem)
ctsem::ctJuliaSetup(threads=4L,agree=TRUE)
parameters <- read.csv(file.path(root,"parameters.csv"))
selected <- parameters[parameters$tag %in% c("100-0-1-free-CINT",
  "100-0-1-free-MANIFESTMEANS","100--2.5-3-free-MANIFESTMEANS",
  "100--2.5-3-free-CINT","400-0-2-fixed-CINT"),]
out <- list()
for(i in seq_len(nrow(selected))) {
  p <- selected[i,]; dat <- read.csv(file.path(root,paste0("data-",p$data_tag,".csv")))
  m <- ctModel(type="ct",manifestNames=c("Y1","Y2"),latentNames=c("eta1","eta2"),
    LAMBDA=diag(2),manifesttype=c(0,1),DRIFT=matrix(c(p$a1,0,0,"drift2"),2),
    DIFFUSION=diag(sqrt(c(p$q1,p$q2))),CINT=matrix(c(p$c1,p$c2),2),
    MANIFESTMEANS=matrix(c(p$mm1,p$mm2),2),MANIFESTVAR=diag(sqrt(c(p$r1,p$r2))),
    T0MEANS=matrix(c(p$m0_1,p$m0_2),2),T0VAR=diag(sqrt(c(p$v0_1,p$v0_2))))
  m$pars$indvarying <- FALSE
  spec <- ctFit(dat,m,backend="julia",fit=FALSE,priors=FALSE,cores=4)
  pt <- spec$parameter_table
  j <- which(pt$param=="drift2" & pt$parnumber>0)[1]
  raw <- rep(0,ctsem:::.ctBackendNpar(spec))
  raw[pt$parnumber[j]] <- ctsem:::.ctDataStartInvert(pt$transform[j],p$a2,bound=15)
  value <- ctJuliaEvaluate(spec,raw,gradient=FALSE,cores=4)$value
  row <- data.frame(tag=p$tag,stored_native=p$loglik,reproduced_native=value,difference=value-p$loglik)
  print(row,row.names=FALSE); out[[i]] <- row
}
write.csv(do.call(rbind,out),file.path(root,"native-reproduction.csv"),row.names=FALSE)
