# Independent reference: base-R Gaussian state-grid integration + exact scalar KF.
# No ctsem/CoTiMA functions are used here. Parameters are physical covariances.
root <- Sys.getenv("REFERENCE_ROOT","/home/cdormann/SynologyDrive/R/CoTiMA2-Benchmark/binary-identification-20261027/independent-reference")
parameters <- read.csv(file.path(root,"parameters.csv"))
if(nzchar(Sys.getenv("REFERENCE_TAGS"))) parameters <- parameters[
  parameters$tag %in% strsplit(Sys.getenv("REFERENCE_TAGS"),";",fixed=TRUE)[[1]],]
resolutions <- if(nzchar(Sys.getenv("REFERENCE_GRIDS")))
  as.integer(strsplit(Sys.getenv("REFERENCE_GRIDS"),",",fixed=TRUE)[[1]]) else c(101L,201L,401L,801L,1601L)
output_name <- Sys.getenv("REFERENCE_OUTPUT","grid-comparison.csv")
softplus <- function(x) pmax(x,0)+log1p(exp(-abs(x)))
binary_grid <- function(dat,p,k) {
  ids <- unique(dat$id); times <- sort(unique(dat$time))
  Y <- t(vapply(ids,function(id) dat$Y2[dat$id==id],numeric(length(times))))
  stopifnot(all(Y %in% c(0,1)))
  patterns <- unique(Y)
  keys <- apply(Y,1,paste0,collapse="")
  pattern_keys <- apply(patterns,1,paste0,collapse="")
  counts <- tabulate(match(keys,pattern_keys),nbins=nrow(patterns))
  a <- p$a2; q <- p$q2; c <- p$c2
  stopifnot(a<0,q>0,p$v0_2>0)
  eq <- -c/a; stationary <- q/(-2*a)
  means <- eq+exp(a*times)*(p$m0_2-eq)
  sds <- sqrt(exp(2*a*times)*p$v0_2+stationary*(-expm1(2*a*times)))
  edges <- seq(-10,10,length.out=k+1)
  z <- (head(edges,-1)+tail(edges,-1))/2
  lower <- head(edges,-1); upper <- tail(edges,-1)
  # Tail bins include all Gaussian mass; logistic emission at their centers.
  lower[1] <- -Inf; upper[k] <- Inf
  initial <- pnorm(upper)-pnorm(lower)
  observation <- function(j) {
    center <- means[j]+p$mm2+sds[j]*z
    width <- sds[j]*(edges[2]-edges[1])
    if(width<1e-5) return(plogis(center))
    ans <- (softplus(center+width/2)-softplus(center-width/2))/width
    pmin(1,pmax(0,ans))
  }
  emission <- function(j) {
    prob <- observation(j)
    outer(prob,patterns[,j],function(x,y) ifelse(y==1,x,1-x))
  }
  forward <- initial*emission(1)
  logscale <- numeric(nrow(patterns))
  scales <- colSums(forward); forward <- sweep(forward,2,scales,"/")
  logscale <- logscale+log(scales)
  for(j in 2:length(times)) {
    dt <- times[j]-times[j-1]
    rho <- exp(a*dt)*sds[j-1]/sds[j]
    noise <- sqrt(stationary*(-expm1(2*a*dt)))/sds[j]
    # Rows are source bins, columns are destination bins.
    transition <- pnorm(outer(rho*z,upper,function(m,b) (b-m)/noise))-
      pnorm(outer(rho*z,lower,function(m,b) (b-m)/noise))
    forward <- (t(transition)%*%forward)*emission(j)
    scales <- colSums(forward)
    if(any(scales<=0)) stop("Zero reference pattern probability")
    forward <- sweep(forward,2,scales,"/")
    logscale <- logscale+log(scales)
  }
  sum(counts*logscale)
}
continuous_kf <- function(dat,p) {
  answer <- 0
  for(id in unique(dat$id)) {
    d <- dat[dat$id==id,]; m <- p$m0_1; v <- p$v0_1
    for(j in seq_len(nrow(d))) {
      if(j>1) {
        dt <- d$time[j]-d$time[j-1]; f <- exp(p$a1*dt)
        m <- f*m+p$c1*expm1(p$a1*dt)/p$a1
        v <- f^2*v+p$q1*expm1(2*p$a1*dt)/(2*p$a1)
      }
      residual <- d$Y1[j]-m-p$mm1; total <- v+p$r1
      answer <- answer+dnorm(residual,0,sqrt(total),log=TRUE)
      gain <- v/total; m <- m+gain*residual; v <- (1-gain)*v
    }
  }
  answer
}
# Analytic checks independent of all fitted likelihoods.
check_dat <- data.frame(id=rep(1:2,each=3),time=rep(0:2,2),
  Y1=c(.2,.1,-.3,0,.5,.2),Y2=c(0,1,0,1,0,1))
check_p <- list(a2=-100,q2=200,c2=0,mm2=0,m0_2=0,v0_2=1)
stopifnot(abs(binary_grid(check_dat,check_p,101L)+6*log(2))<1e-8)
check_p <- list(a1=-.5,q1=1,c1=0,mm1=.1,m0_1=.2,v0_1=1.3,r1=.25)
stopifnot(abs(continuous_kf(check_dat[1,,drop=FALSE],check_p)-
  dnorm(.2,.3,sqrt(1.55),log=TRUE))<1e-12)
cat("Analytic independence and Gaussian checks passed.\n")
output <- list()
for(i in seq_len(nrow(parameters))) {
  p <- parameters[i,]
  dat <- read.csv(file.path(root,paste0("data-",p$data_tag,".csv")))
  continuous <- continuous_kf(dat,p)
  for(k in resolutions) {
    start <- proc.time()[[3]]
    binary <- binary_grid(dat,p,k)
    row <- data.frame(tag=p$tag,k=k,binary=binary,continuous=continuous,
      total=binary+continuous,native=p$loglik,
      reference_minus_native=binary+continuous-p$loglik,
      seconds=proc.time()[[3]]-start)
    output[[paste(i,k)]] <- row
    write.csv(do.call(rbind,output),file.path(root,output_name),row.names=FALSE)
    print(row,row.names=FALSE); flush.console()
  }
}
writeLines(as.character(Sys.time()),file.path(root,"GRID_FINISHED"))
