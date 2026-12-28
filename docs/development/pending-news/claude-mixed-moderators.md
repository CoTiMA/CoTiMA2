- `ctmaFit()` combines continuous and categorical study-level moderators in one
  model. `mod.type` takes one type per moderator in the order of `mod.number`,
  e.g. `mod.number = c(1, 2), mod.type = c("cat", "cont")`. A single value
  applies to all moderators, as before.
- Category contrasts (`catsToCompare`) with several moderators change only the
  moderators selected by `modsToCompare`. Before, they also altered the values
  and effects of the other moderators. The default is the first categorical
  moderator.
- The moderator effects of a Stan summary are labelled correctly for several
  categorical moderators.
- `ctmaPlot()` draws native fits with several moderators and categorical
  moderators with more than two categories. `mod.number` selects the moderator;
  the others stay at zero on the fitted scale.
- `ctmaPlot()` uses the fitted categories for native fits with a categorical
  moderator again. It passed the internal value -999 to the engine and stopped.
