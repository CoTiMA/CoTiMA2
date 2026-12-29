## Category contrasts

- `catsToCompare` could restrict other categories than requested, without an
  error, if a category value was zero or negative. With the categories 0, 1 and
  2, comparing 1 and 2 merged 0 and 2 and removed all moderator effects, so the
  model test had the wrong value and degrees of freedom. Category values are no
  longer changed; the lowest compared category is the reference. Contrasts of
  categories that are all greater than zero give the same model as before.
  Repeat contrasts in which 0 was the lowest category and not compared while the
  highest category was, and check all contrasts with negative values. A correct
  contrast has (number of compared categories - 1) x (number of compared drift
  effects) fewer parameters than the model without `catsToCompare`.
- `transfMod` cannot merge categories of a contrast any more; such calls stop.
- `catsToCompare` needs at least two different categories. One category or the
  same category twice was accepted before.
- A note names categories found in one primary study only. Their effects can be
  estimated, but not be separated from other characteristics of that study.

## Moderators and clusters next to study effects

- `cluster` affects DRIFT only. Since 0.20.1 the cluster dummies also affected
  DIFFUSION and T0VAR, where the study dummies already explain all differences.
  The likelihood was right, but the model had redundant parameters. Repeat model
  comparisons, AIC and BIC of cluster models fitted with 0.20.1 to 0.22.0, or
  with an earlier version and ctsem before 4.0.0.
- With partial invariance (e.g. `invariantDrift = "V1toV2"`), study-level
  moderators and clusters affect the invariant drift effects only, and a note
  says so. Their effects on drift effects that vary between studies are not
  identified. Naming such an effect in `moderatedDrift` stops.

## Checkpoints

- Removing an automatic checkpoint deletes only the files that CoTiMA2 and ctsem
  wrote. Files such as `<checkpoint>.backup` were deleted as well.
- A file named in the argument `checkpoint` is not continued without its
  description (`.info`), because it cannot be checked. To use such a file
  deliberately, set it in `backendArgs$optimcontrol$checkpoint`.
- Settings in `optimcontrol` that change the likelihood, such as
  `laplace_onestep`, are part of the check.

## For the integrator (not for `NEWS.md`)

The entry of version 0.20.1 in `NEWS.md` advises refitting models with
`cluster`. That was wrong. Replace its last sentences, from "With `cluster`,",
by:

  Refit such models if they were estimated with ctsem 4.0.0. Models with the
  default `studyVarying` were not affected.
- Correction: this entry also advised refitting models with `cluster`. That was
  wrong; see the entry of the version that contains this correction.
