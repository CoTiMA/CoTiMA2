## Documentation

- The User Guide in `inst/doc` corresponds to the current version again.
- The User Guide explains that study-level moderators cannot be combined with
  drift effects that vary freely between studies, and that `ctmaRedHet()` can
  therefore only be used with saved fits. `ctmaFit()` has stopped for such
  models since 0.22.1. New table rows describe `checkpoint`,
  `stationaryVariance` and `excludeStudies`.
