# Pending NEWS entries for `claude/console-output`

## Console output

- The NUTS progress display is overwritten instead of appended. With the new
  default `CoTiMA.progress_style = "auto"` a terminal redraws the labelled
  block in place every `CoTiMA.progress_interval` seconds; the RStudio
  console, which cannot move the cursor up, shows one status line of at most
  80 characters overwritten in place, plus the full block at the start, at 25,
  50 and 75 % and at the end of the warm-up and of the sampling phase; knitr,
  log files and non-interactive sessions show only those milestone blocks.
  `"block"` keeps the 0.18.1 behaviour, `"none"` hides the sampling progress.
- Divergent transitions during the warm-up are marked as usually harmless.
- ctsem's long sampling announcement ("Sampling the joint posterior over ...
  with the SAEM kernel: 4 chains, ...") is shown as a labelled block; other
  engine messages wider than 81 characters are wrapped.
- 28 long single-line messages of CoTiMA2 are wrapped at 81 characters.
