- The User Guide now addresses readers only: dated validation reports,
  version-by-version change notes and internal remarks were removed or
  rewritten as neutral explanations, and CoTiMA2 is presented as the regular
  CoTiMA package (installation from CRAN, development version from
  `CoTiMA/CoTiMA2` on GitHub). The section on the non-exported Lohmann
  adapter and the pointer to a study-level document that is not shipped
  were removed.
- `ctmaInit()` with `randomIntercepts = "CINT"` or `"MANIFEST"` reported
  misaligned drift tables in `summary()` (`estimates`,
  `drift_estimates_original_time_scale`, confidence intervals): random
  intercepts are modelled as additional processes, so the DRIFT matrix was
  larger than `n.latent` x `n.latent`, and the surplus entries were spread
  over the following studies. Only the block of the observed processes is
  used now. The study-reference column of `estimates_discrete` no longer
  carries the heading " discrete time".
