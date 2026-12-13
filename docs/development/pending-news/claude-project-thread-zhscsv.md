## Documentation

* The User Guide has a new subsection "Improving a native ctsemjulia fit:
  gambling = TRUE versus gambling = FALSE" in the section on systematic
  optimization. It explains what the legacy randomized search varies, why
  `backend = "ctsemjulia"` is rejected there (and that a native fit supplied
  without `backend` is refitted with Stan, with `scaleTime` drawn from
  `randomScaleTime`, i.e. 1 by default), and how to run a thorough systematic
  search for a native fit with `gambling = FALSE`: jittered starts from the
  baseline estimate, `quickCheck = FALSE` or promoted pilots, raised
  `quickControl$fullMaxSeconds` and `timeBudget`, `referenceCandidates`, and how
  to compare the result with the baseline. It also explains identification
  warnings for study effects such as `rawtipredeffect_diff_eta2_eta1_TI40` and
  why restarts cannot remove them. Documentation only; no code changed.
