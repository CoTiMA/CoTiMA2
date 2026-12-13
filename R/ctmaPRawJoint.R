# Opt-in joint synthesis. Source identifiers and an input-to-output row mapping
# are not returned; empirical values and declared tuples are reassigned.
# Empirical values and missingness patterns are retained: this is not a privacy
# mechanism or a guarantee of equivalent parameter estimates in subsequent fits.
.ctmaPRawJointCache <- new.env(parent=emptyenv())

.ctmaPRawJointEngine <- function() {
  if (exists("engine", .ctmaPRawJointCache, inherits=FALSE))
    return(.ctmaPRawJointCache$engine)
  if (!requireNamespace("Rcpp", quietly=TRUE))
    stop("Joint calibration requires the optional Rcpp package and a C++ compiler. Install Rcpp or use proposals=0 for initialization only.", call.=FALSE)
  file <- system.file("cpp", "ctmaPRawJoint.cpp", package="CoTiMA2")
  if (!nzchar(file)) stop("The installed CoTiMA2 package lacks cpp/ctmaPRawJoint.cpp; reinstall the complete package.", call.=FALSE)
  env <- new.env(parent=baseenv())
  tryCatch(Rcpp::sourceCpp(file=file, env=env, showOutput=FALSE),
    error=function(e) stop("Cannot compile the optional joint-synthesis engine. Check Rcpp and the C++ toolchain: ", conditionMessage(e), call.=FALSE))
  .ctmaPRawJointCache$engine <- env$ctmaPRawJointCalibrate
  .ctmaPRawJointCache$engine
}

.ctmaPRawJointControl <- function(x) {
  defaults <- list(missingness="preserve", calibration="pairwise", proposals=100000L,
    diagnostics="full", minCategoryCount=10L, nominalWindow=1L,
    nominalWeight=.15, maxFeatures=2000L, maxTargets=100000L)
  if (!is.list(x) || (length(x) && (is.null(names(x)) || anyNA(names(x)) ||
      any(!nzchar(names(x))) || anyDuplicated(names(x)))))
    stop("synthesisControl must be a uniquely named list.", call.=FALSE)
  unknown <- setdiff(names(x), names(defaults))
  if (length(unknown)) stop("Unknown synthesisControl: ", paste(unknown, collapse=", "), call.=FALSE)
  for (name in names(x)) defaults[name] <- x[name]
  if (!identical(defaults$missingness, "preserve"))
    stop("Only missingness='preserve' is supported; pairwise Ns must not change.", call.=FALSE)
  if (!identical(defaults$calibration, "pairwise"))
    stop("Only calibration='pairwise' is supported.", call.=FALSE)
  if (!is.character(defaults$diagnostics) || length(defaults$diagnostics)!=1L ||
      is.na(defaults$diagnostics) || !defaults$diagnostics %in% c("full", "summary"))
    stop("diagnostics must be 'full' or 'summary'.", call.=FALSE)
  for (name in c("proposals", "minCategoryCount", "nominalWindow", "maxFeatures", "maxTargets")) {
    z <- defaults[[name]]; lower <- if (name %in% c("proposals", "nominalWindow")) 0 else 1
    if (!is.numeric(z) || length(z)!=1L || !is.finite(z) || z<lower ||
        z!=round(z) || z>.Machine$integer.max)
      stop("synthesisControl$", name, " must be an integer >= ", lower, ".", call.=FALSE)
    defaults[[name]] <- as.integer(z)
  }
  if (!is.numeric(defaults$nominalWeight) || length(defaults$nominalWeight)!=1L ||
      !is.finite(defaults$nominalWeight) || defaults$nominalWeight<=0)
    stop("nominalWeight must be positive and finite.", call.=FALSE)
  defaults
}

.ctmaPRawJointDeclarations <- function(prepared, categorical, constraints) {
  layout <- prepared$layout; X <- prepared$data; families <- c(layout$vars, layout$tiNames)
  if (length(intersect(layout$vars, layout$tiNames)))
    stop("Joint synthesis requires distinct base-variable and TI-predictor names; rename ambiguous TI predictors.", call.=FALSE)
  base <- c(rep(layout$vars, layout$Tpoints), layout$tiNames)
  wave <- c(rep(seq_len(layout$Tpoints)-1L, each=layout$n.var), rep(NA_integer_, length(layout$tiNames)))
  if (is.character(categorical) && !anyNA(categorical))
    categorical <- stats::setNames(rep(list(NULL), length(categorical)), categorical)
  if (is.null(categorical)) categorical <- list()
  if (!is.list(categorical) || (length(categorical) && (is.null(names(categorical)) ||
      anyNA(names(categorical)) || any(!nzchar(names(categorical))) || anyDuplicated(names(categorical)))))
    stop("categorical must be a named list of numeric levels (NULL infers levels), or a character vector of variable names.", call.=FALSE)
  unknown <- setdiff(names(categorical), families)
  if (length(unknown)) stop("Unknown categorical variable(s): ", paste(unknown, collapse=", "), call.=FALSE)
  for (v in names(categorical)) {
    ix <- which(base==v)
    if (v %in% layout$vars && any(prepared$binaries[ix]==1))
      stop("Variable '", v, "' is declared both binary and categorical. Keep binaries as a 0/1 family vector; declare nominal variables separately.", call.=FALSE)
    seen <- sort(unique(as.numeric(X[, ix, drop=FALSE]))); seen <- seen[is.finite(seen)]
    levels <- categorical[[v]]
    if (is.null(levels)) levels <- seen
    else if (!is.numeric(levels) || !length(levels) || any(!is.finite(levels)) || anyDuplicated(levels))
      stop("categorical$", v, " must contain unique finite numeric codes.", call.=FALSE)
    if (any(!seen %in% levels)) stop("Unlisted observed category in '", v, "'.", call.=FALSE)
    categorical[v] <- list(levels)
  }
  nominal <- base %in% names(categorical)
  binary <- prepared$binaries==1 & !nominal
  for (j in which(binary)) if (any(!X[!is.na(X[,j]),j] %in% 0:1))
    stop("Binary column '", colnames(X)[j], "' contains values other than 0/1.", call.=FALSE)
  if (is.null(constraints)) constraints <- list()
  if (!is.list(constraints) || (length(constraints) && (is.null(names(constraints)) ||
      anyNA(names(constraints)) || anyDuplicated(names(constraints)) ||
      any(!names(constraints) %in% "preserveJoint"))))
    stop("constraints supports only the named component preserveJoint.", call.=FALSE)
  groups <- constraints$preserveJoint
  if (is.null(groups)) groups <- list()
  if (!is.list(groups)) stop("constraints$preserveJoint must be a list of variable-name vectors.", call.=FALSE)
  used <- character()
  for (g in groups) {
    if (!is.character(g) || length(g)<2L || anyNA(g) || anyDuplicated(g) || any(!g %in% families))
      stop("Each preserveJoint group must name at least two distinct known variables.", call.=FALSE)
    if (any(g %in% used)) stop("preserveJoint groups must not overlap; combine overlapping groups explicitly.", call.=FALSE)
    if (any(g %in% layout$vars) && any(g %in% layout$tiNames))
      stop("A preserveJoint group cannot mix time-varying variables and TI predictors.", call.=FALSE)
    used <- c(used,g)
  }
  groups <- c(groups, lapply(setdiff(families, used), function(v) v))
  list(base=base, wave=wave, nominal=nominal, binary=binary,
       categorical=categorical, groups=groups)
}

.ctmaPRawJointBlocks <- function(X, declaration) {
  blocks <- list(); checks <- list()
  for (g in declaration$groups) {
    ws <- unique(declaration$wave[declaration$base %in% g])
    for (w in ws) {
      cc <- which(declaration$base %in% g & if(is.na(w)) is.na(declaration$wave) else !is.na(declaration$wave)&declaration$wave==w)
      key <- apply(!is.na(X[,cc,drop=FALSE]), 1L, paste0, collapse="")
      rows <- split(seq_len(nrow(X)), key)
      for (rr in rows) if (length(rr)>1L && any(!is.na(X[rr[1L],cc])))
        blocks[[length(blocks)+1L]] <- list(rows=as.integer(rr), columns=as.integer(cc))
      if (length(g)>1L) checks[[length(checks)+1L]] <- list(variables=g, wave=w, columns=cc)
    }
  }
  list(blocks=blocks, checks=checks)
}

.ctmaPRawJointFeatures <- function(X, dec, control) {
  varying <- vapply(seq_len(ncol(X)), function(j) {v<-X[,j];v<-v[is.finite(v)];length(v)>1L&&stats::sd(v)>0}, logical(1))
  primary <- which(!dec$nominal & varying)
  f <- data.frame(name=colnames(X)[primary], column=primary, level=rep(NA_real_,length(primary)), kind=rep("primary",length(primary)), stringsAsFactors=FALSE)
  for (j in which(dec$nominal & varying)) {
    levels <- sort(unique(X[is.finite(X[,j]),j]))
    if (nrow(f)+length(levels)>control$maxFeatures) stop("Joint synthesis exceeds maxFeatures; select fewer variables or explicitly raise the resource limit.", call.=FALSE)
    f <- rbind(f, data.frame(name=paste0(colnames(X)[j],"=",format(levels,digits=17,trim=TRUE)),column=j,level=levels,kind="nominal",stringsAsFactors=FALSE))
  }
  if (nrow(f)>control$maxFeatures) stop("Joint synthesis exceeds maxFeatures.", call.=FALSE)
  f$center <- f$scale <- rep(NA_real_,nrow(f)); f$positive <- integer(nrow(f))
  for (k in seq_len(nrow(f))) {
    v <- X[,f$column[k]];v<-v[is.finite(v)]
    if (is.finite(f$level[k])) v<-as.numeric(v==f$level[k])
    f$center[k]<-mean(v);f$scale[k]<-stats::sd(v);f$positive[k]<-if(is.finite(f$level[k]))sum(v)else length(v)
  }
  edges <- list(); count <- 0L
  add <- function(a,b,weight,type) {
    if (!length(a)||!length(b)) return(invisible(NULL))
    a<-rep(a,length.out=max(length(a),length(b)));b<-rep(b,length.out=length(a))
    good<-a!=b;a<-a[good];b<-b[good];if(!length(a))return(invisible(NULL))
    count<<-count+length(a)
    if(count>control$maxTargets)stop("Joint synthesis exceeds maxTargets; select fewer variables or explicitly raise the resource limit.",call.=FALSE)
    edges[[length(edges)+1L]]<<-data.frame(a=pmin(a,b),b=pmax(a,b),weight=weight,type=type,stringsAsFactors=FALSE)
  }
  np <- length(primary)
  if (np>1L) {
    if (np*(np-1)/2>control$maxTargets) stop("Joint synthesis exceeds maxTargets.",call.=FALSE)
    pp <- utils::combn(seq_len(np),2L);add(pp[1,],pp[2,],1,"primary")
  }
  fw<-dec$wave[f$column];fb<-dec$base[f$column]
  active<-which(f$kind=="nominal" & f$positive>=control$minCategoryCount)
  for (k in active) {
    # Nearby numeric/binary measurements, all TI predictors, and same-wave
    # nominal pairs. All TI category associations span every measurement wave.
    near<-if(is.na(fw[k]))rep(TRUE,nrow(f))else is.na(fw)|abs(fw-fw[k])<=control$nominalWindow
    add(k,which(f$kind=="primary" & near),control$nominalWeight,"nominal")
    same<-if(is.na(fw[k]))rep(TRUE,length(active))else is.na(fw[active])|fw[active]==fw[k]
    peers<-active[active<k & fb[active]!=fb[k] & same]
    add(k,peers,control$nominalWeight,"nominal")
    if (!is.na(fw[k])) {
      prev<-active[fb[active]==fb[k] & f$level[active]==f$level[k] & !is.na(fw[active]) & fw[active]<fw[k]]
      if(length(prev))add(k,prev[which.max(fw[prev])],control$nominalWeight,"nominal")
    }
  }
  e<-if(length(edges))do.call(rbind,edges)else data.frame(a=integer(),b=integer(),weight=numeric(),type=character())
  e<-e[!duplicated(e[,c("a","b"),drop=FALSE]),,drop=FALSE]
  list(features=f,edges=e,primary=primary)
}

.ctmaPRawJointInitialize <- function(X, dec, blocks, primary) {
  Y <- X; latent <- matrix(0,nrow(X),length(primary));colnames(latent)<-colnames(X)[primary]
  if(length(primary)) {
    Z<-X[,primary,drop=FALSE];atten<-rep(1,length(primary))
    for(j in seq_along(primary)) {
      ok<-is.finite(Z[,j]);v<-Z[ok,j]
      Z[ok,j]<-stats::qnorm((rank(v,ties.method="average")-.5)/length(v))
      if(dec$binary[primary[j]]){p<-mean(v);atten[j]<-sqrt(p*(1-p))/stats::dnorm(stats::qnorm(p))}
    }
    R<-suppressWarnings(stats::cor(Z,use="pairwise.complete.obs"));R[!is.finite(R)]<-0
    R<-R*outer(atten,atten);R[R>.98]<-.98;R[R< -.98]<- -.98;diag(R)<-1
    eg<-eigen((R+t(R))/2,symmetric=TRUE);L<-eg$vectors%*%diag(sqrt(pmax(eg$values,1e-5)),nrow=length(primary))
    L<-L/sqrt(rowSums(L^2));latent<-matrix(stats::rnorm(nrow(X)*length(primary)),nrow(X))%*%t(L);colnames(latent)<-colnames(X)[primary]
  }
  allocate<-function(src,dest,cc,criteria) {
    if(!length(criteria)){Y[dest,cc]<<-X[src[sample.int(length(src))],cc,drop=FALSE];return(invisible(NULL))}
    j<-criteria[1L];v<-X[src,j]
    if(all(is.na(v))||length(unique(v))<2L)return(allocate(src,dest,cc,criteria[-1L]))
    dest<-dest[order(latent[dest,colnames(X)[j]])]
    if(!dec$binary[j]){Y[dest,cc]<<-X[src[order(v,stats::runif(length(v)))],cc,drop=FALSE];return(invisible(NULL))}
    at<-1L
    for(value in sort(unique(v))){ss<-src[v==value];dd<-dest[seq.int(at,length.out=length(ss))];allocate(ss,dd,cc,criteria[-1L]);at<-at+length(ss)}
  }
  for(b in blocks) {
    criteria<-b$columns[b$columns %in% primary]
    criteria<-c(criteria[dec$binary[criteria]],criteria[!dec$binary[criteria]])
    allocate(b$rows,b$rows,b$columns,criteria)
  }
  Y
}

.ctmaPRawJointCor <- function(X, nominal) {
  R<-matrix(NA_real_,ncol(X),ncol(X),dimnames=list(colnames(X),colnames(X)))
  cc<-which(!nominal)
  if(nrow(X)>1L && length(cc))R[cc,cc]<-suppressWarnings(stats::cor(X[,cc,drop=FALSE],use="pairwise.complete.obs"))
  R
}

.ctmaPRawJoint <- function(primaryRawData, activeDirectory, missingIn, includeTIPreds,
    binaries, delta_t, keepIntegerTime, keepIntegerVariables, keepRangeOfVariables,
    categorical, constraints, synthesisControl, seed) {
  control<-.ctmaPRawJointControl(synthesisControl)
  .ctmaPRawFlag(keepIntegerVariables,"keepIntegerVariables")
  .ctmaPRawFlag(keepRangeOfVariables,"keepRangeOfVariables")
  p<-.ctmaPRawPrepareRawData(primaryRawData,activeDirectory,missingIn,includeTIPreds,
    binaries,delta_t,.ctmaPRawFlag(keepIntegerTime,"keepIntegerTime"),joint=TRUE)
  X<-p$data;storage.mode(X)<-"double";p$data<-X;dec<-.ctmaPRawJointDeclarations(p,categorical,constraints)
  bs<-.ctmaPRawJointBlocks(X,dec);spec<-.ctmaPRawJointFeatures(X,dec,control)
  f<-spec$features;e<-spec$edges
  if(!is.null(seed)) {
    if(!is.numeric(seed)||length(seed)!=1L||!is.finite(seed)||seed<0||seed>.Machine$integer.max||seed!=round(seed))stop("seed must be a nonnegative integer.",call.=FALSE)
    existed<-exists(".Random.seed",.GlobalEnv,inherits=FALSE)
    if(existed)old<-get(".Random.seed",.GlobalEnv)
    on.exit(if(existed)assign(".Random.seed",old,.GlobalEnv)else if(exists(".Random.seed",.GlobalEnv,inherits=FALSE))rm(".Random.seed",envir=.GlobalEnv),add=TRUE)
  }
  engine<-if(control$proposals>0L && nrow(e)>0L && length(bs$blocks)) .ctmaPRawJointEngine() else NULL
  if(!is.null(seed))set.seed(seed)
  Y<-.ctmaPRawJointInitialize(X,dec,bs$blocks,spec$primary)
  ans<-NULL
  if(!is.null(engine)) {
    numericNames<-unique(dec$base[spec$primary][!is.na(dec$wave[spec$primary])])
    numericFamily<-match(dec$base,numericNames);numericFamily[is.na(numericFamily)|!seq_len(ncol(X)) %in% spec$primary]<-0L
    nominalNames<-unique(dec$base[dec$nominal & !is.na(dec$wave)])
    nominalFamily<-match(dec$base,nominalNames);nominalFamily[is.na(nominalFamily)]<-0L
    ans<-engine(X,Y,as.integer(f$column),f$level,f$center,f$scale,
      as.matrix(e[,c("a","b"),drop=FALSE]),e$weight,bs$blocks,control$proposals,
      family=as.integer(numericFamily),nominalFamily=as.integer(nominalFamily))
    Y<-ans$data
  }
  if(!identical(is.na(X),is.na(Y)))stop("Internal joint-synthesis error: missingness changed.")
  margins<-vapply(seq_len(ncol(X)),function(j)identical(sort(X[,j],na.last=TRUE),sort(Y[,j],na.last=TRUE)),logical(1))
  if(!all(margins))stop("Internal joint-synthesis error: marginal distribution changed.")
  tupleKey<-function(z)apply(z,1L,function(v)paste(ifelse(is.na(v),"NA",sprintf("%.17g",v)),collapse="|"))
  checks<-lapply(bs$checks,function(b)data.frame(variables=paste(b$variables,collapse=","),wave=b$wave,
    valid=identical(sort(tupleKey(X[,b$columns,drop=FALSE])),sort(tupleKey(Y[,b$columns,drop=FALSE])))))
  checks<-if(length(checks))do.call(rbind,checks)else data.frame(variables=character(),wave=integer(),valid=logical())
  if(any(!checks$valid))stop("Internal joint-synthesis error: preserved tuple distribution changed.")
  # Remove positional association with source IDs by permuting complete rows;
  # the multiset of masks and all pairwise sample sizes remain identical.
  Y<-Y[sample.int(nrow(Y)),,drop=FALSE];rownames(Y)<-NULL
  N<-crossprod(1*!is.na(Y));N0<-crossprod(1*!is.na(X))
  if(!identical(N,N0))stop("Internal joint-synthesis error: pairwise N changed.")
  R0<-.ctmaPRawJointCor(X,dec$nominal);R<-.ctmaPRawJointCor(Y,dec$nominal);D<-R-R0
  key<-apply(!is.na(X),1L,paste0,collapse="");groups<-split(seq_len(nrow(X)),factor(key,levels=unique(key)))
  audit<-do.call(rbind,lapply(seq_along(groups),function(i){rr<-groups[[i]];data.frame(group=i,N_original=length(rr),N_synthetic=length(rr),observed_columns=paste(colnames(X)[!is.na(X[rr[1L],])],collapse=";"),status="retained",max_mean_error=NA_real_,max_covariance_error=NA_real_,max_correlation_error=NA_real_)}))
  calibration<-list(control=control,initial_loss=if(is.null(ans))NA_real_ else ans$initial_loss,
    final_loss=if(is.null(ans))NA_real_ else ans$final_loss,
    # `proposals` and `accepted` count what the engine actually executed; a run
    # with nothing to calibrate (or proposals=0) executes none. `requested` keeps
    # the budget from the control block and `calibrated` says whether the engine
    # ran, so the report cannot look like a zero-budget request.
    proposals=if(is.null(ans))0L else ans$proposals,accepted=if(is.null(ans))0L else ans$accepted,
    requested=control$proposals,calibrated=!is.null(ans))
  if(control$diagnostics=="full") {
    # Independently recompute from final data, including initialization-only runs.
    feature<-function(m,k){z<-m[,f$column[k]];if(is.finite(f$level[k]))z<-ifelse(is.na(z),NA,as.numeric(z==f$level[k]));z}
    targets<-e;targets$variable1<-f$name[e$a];targets$variable2<-f$name[e$b]
    targets$original_r<-targets$synthetic_r<-rep(NA_real_,nrow(e));targets$N<-integer(nrow(e))
    for(k in seq_len(nrow(e))){a<-feature(X,e$a[k]);b<-feature(X,e$b[k]);c<-feature(Y,e$a[k]);d<-feature(Y,e$b[k]);targets$N[k]<-sum(stats::complete.cases(a,b));if(targets$N[k]>1L){targets$original_r[k]<-suppressWarnings(stats::cor(a,b,use="pairwise.complete.obs"));targets$synthetic_r[k]<-suppressWarnings(stats::cor(c,d,use="pairwise.complete.obs"))}}
    targets$difference<-targets$synthetic_r-targets$original_r
    calibration$targets<-targets;calibration$features<-f
  }
  finite<-upper.tri(D)&is.finite(D)
  result<-list(data=as.data.frame(Y),problems=NULL,overallLostN=0,relativeLostN=0,
    correlation=R,N=N,lostN=N0-N,original_correlation=R0,original_N=N0,
    correlation_difference=D,audit=audit,method="joint",layout=p$layout,
    categorical=dec$categorical,calibration=calibration,constraintChecks=checks,
    missingnessChecks=list(exact_N=TRUE,original_persons=nrow(X),synthetic_persons=nrow(Y),
      all_input_rows_retained=TRUE,time_masked_cells=p$timeMaskedCells),
    diagnostics=list(original_persons=nrow(X),synthetic_persons=nrow(Y),exact_N=TRUE,
      max_N_excess=0,max_pairwise_N_loss=0,method="joint raw-data calibration",seed=seed,
      all_marginals_preserved=all(margins),
      fixed_singleton_cells=sum(!is.na(X))-sum(vapply(bs$blocks,function(b)length(b$rows)*sum(!is.na(X[b$rows[1L],b$columns])),numeric(1))),
      mean_absolute_correlation_difference=if(any(finite))mean(abs(D[finite]))else NA_real_,
      max_absolute_correlation_difference=if(any(finite))max(abs(D[finite]))else NA_real_,
      finite_original_correlations_lost=sum(upper.tri(R0)&is.finite(R0)&!is.finite(R))))
  if(!is.null(p$integerTime))result$integerTime<-p$integerTime
  result
}

# Compatibility helper: the fixed-grid export is now also used by legacy calls.
.ctmaPRawJointExport <- function(data,layout,exportFormat,includeTimePoints,includeTimeIntervals)
  .ctmaPRawExportData(data,layout,exportFormat,includeTimePoints,includeTimeIntervals)
