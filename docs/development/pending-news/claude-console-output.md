# Pending NEWS entries for `claude/console-output`

## Console output

- All informational console output now goes through one internal helper,
  `.ctmaSay()`, always via `message()`: `suppressMessages()` silences it and
  nothing is printed to stdout any more. The `print()` banners and the
  hand-centred `#` frames in `ctmaInit()`, `ctmaFit()`, `ctmaAllInvFit()`,
  `ctmaBiG()`, the moderator plot helper and the RE fitting functions were
  replaced. Three levels: framed sections (headings, start of a major step),
  `## Note:` lines and `-- ` progress lines.
- New option `CoTiMA.verbose` (default `1`): `0` shows only warnings and
  errors, `1` sections and notes, `2` also progress lines and the full backend
  output. See `?"CoTiMA2-options"`.
- The NUTS sampling progress of the `ctsemjulia` backend is shown as a labelled
  block every 15 seconds (slowest and fastest chain, speed, estimated time to
  finish the step, log posterior, tree depth, divergences, draws per chain)
  instead of a wide one-line display that RStudio cannot redraw in place. New
  options `CoTiMA.progress_interval` (default `15`) and
  `CoTiMA.progress_style` (`"block"` or `"line"` for the original display).
- `ctmaJuliaFit()`: `nuts_progress` and `show_trace` now default to `NULL` and
  follow `CoTiMA.verbose` (sampling progress from level 1, optimiser trace from
  level 2); `ctmaBackendDefaults()` reports the values for the current option.
- Typos fixed in messages: "attmepts", "Could take long !!!".
- User Guide (to do at integration, not edited on this branch): add a short
  note on `options(CoTiMA.verbose = 0/1/2)` and `CoTiMA.progress_interval`.
