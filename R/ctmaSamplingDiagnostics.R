# Read stored sampler metadata only; do not run a sampler or infer chains.
.ctmaSampleCount <- function(x) {
  if(is.numeric(x)&&length(x)==1L&&is.finite(x)&&x>=0&&x==floor(x))
    as.numeric(x) else NA_real_
}

.ctmaSamplingRecord <- function(sample, stored) {
  minimum <- function(x) if(is.numeric(x)&&any(is.finite(x)))
    min(x[is.finite(x)]) else NA_real_
  field <- function(name) sample[[name,exact=TRUE]]
  transitions <- NA_real_
  lengths <- field("chain_draws")
  if(!is.null(lengths)) {
    if(is.numeric(lengths)&&length(lengths)&&all(is.finite(lengths))&&
        all(lengths>=0)&&all(lengths==floor(lengths))) transitions<-sum(lengths)
  } else {
    chains<-.ctmaSampleCount(field("chains"))
    draws<-.ctmaSampleCount(field("draws"))
    if(is.finite(chains)&&chains>0&&is.finite(draws)) transitions<-chains*draws
  }
  divergent<-.ctmaSampleCount(field("divergent"))
  boundary<-.ctmaSampleCount(field("divergent_bound"))
  share<-if(is.finite(transitions)&&transitions>0&&is.finite(divergent)&&
    divergent<=transitions) divergent/transitions else NA_real_
  target<-field("ess_target")
  if(!is.numeric(target)||length(target)!=1L||!is.finite(target)||target<=0)
    target<-NA_real_
  raw_tail<-minimum(field("ess_tail"))
  raw_bulk<-minimum(field("ess_bulk"))
  bulk<-minimum(stored$ess_bulk)
  tail<-minimum(stored$ess_tail)
  effective<-minimum(c(field("ess"),raw_tail,raw_bulk,stored$ess,bulk,tail))
  list(divergences=divergent,transitions=transitions,divergence_share=share,
    divergences_at_bound=boundary,
    divergences_other=if(is.finite(boundary)&&is.finite(divergent)&&boundary<=divergent)
      divergent-boundary else NA_real_,
    tree_depth_hits=.ctmaSampleCount(field("saturated")),
    max_depth=.ctmaSampleCount(field("max_depth")),
    ess_raw_bulk=raw_bulk,ess_raw_tail=raw_tail,
    ess_transformed_bulk=bulk,ess_transformed_tail=tail,
    ess_minimum=effective,ess_target=target,
    ess_below_target=if(is.finite(effective)&&is.finite(target)) effective<target else NA,
    target_accept=if(is.numeric(field("target_accept"))) field("target_accept") else numeric(),
    smc_posterior_reached=if(identical(tolower(field("sampler")),"smc")&&
      is.numeric(field("stage_beta"))&&length(field("stage_beta"))&&
      is.finite(utils::tail(field("stage_beta"),1)))
        utils::tail(field("stage_beta"),1)>=1 else NA)
}

.ctmaSamplingWarnings <- function(posterior) {
  p<-posterior
  notes<-character()
  if(is.finite(p$divergences)&&p$divergences>0) {
    count<-paste0(p$divergences," divergent transitions")
    if(is.finite(p$divergence_share)) count<-paste0(count," (",
      format(signif(100*p$divergence_share,3)),"% of retained transitions)")
    notes<-c(notes,paste0("WARNING: ",count,
      ". Inspect them independently of the engine's convergence flag."))
    if(is.finite(p$divergences_at_bound)&&p$divergences_at_bound>0)
      notes<-c(notes,paste0(p$divergences_at_bound,
        " of these were recorded at the correlation bound; the source distinguishes these from other divergences."))
  }
  if(is.finite(p$tree_depth_hits)&&p$tree_depth_hits>0)
    notes<-c(notes,paste0("WARNING: ",p$tree_depth_hits,
      " transitions reached the maximum tree depth. This is an efficiency diagnostic, separate from R-hat."))
  if(isTRUE(p$rhat_applicable)&&is.finite(p$rhat)&&p$rhat>p$rhat_target)
    notes<-c(notes,paste0("WARNING: maximum stored R-hat exceeds ",p$rhat_target,
      ". Inspect the affected posterior quantities."))
  if(isTRUE(p$ess_below_target)) notes<-c(notes,paste0(
    "WARNING: minimum stored ESS is below the recorded target of ",p$ess_target,
    ". Engine-reported convergence does not establish adequate effective sample size."))
  if(isFALSE(p$smc_posterior_reached)) notes<-c(notes,
    "WARNING: the stored SMC tempering schedule did not reach the posterior (beta = 1).")
  notes
}
