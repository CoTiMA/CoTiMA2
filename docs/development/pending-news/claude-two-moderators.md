- `ctmaFit()` accepts two or more study-level moderators again. It stopped with
  "the condition has length > 1" because the check for constant moderators
  compared a whole variance matrix with zero. Each moderator is now checked on
  its own.
- `ctmaFit()` assigned the values of two or more study-level moderators to the
  wrong studies and moderators when they were taken from `ctmaInitFit`: the
  values were filled by column instead of by row. Models with a single
  moderator and calls with `primaryStudyList` were not affected. The fault dates
  back to 2021. Since R 4.2.0 the error above stopped such models; results
  obtained with older versions of R should be computed again.
- With two or more moderators, a last study without a valid value in any of
  them is dropped, as it already was with a single moderator.
