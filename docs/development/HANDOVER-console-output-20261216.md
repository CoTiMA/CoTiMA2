# Handover: unified console output (2026-12-16)

For DeepSeek, ChatGPT, Nemotron and whoever continues the work. Written by
Claude on branch `claude/console-output` (worktree
`/Users/cdormann/SynologyDrive/Synology Drive/CHRISTIAN/TEXTE/METHODEN/R/GitHub CoTiMA2/.worktrees/claude-console`,
based on `main` = `bd7fe09`, release 0.18.0). Approved by Christian on
2026-12-16 (steps 1-4 of the console-output proposal, plus the NUTS progress
block). Merged locally into `main` as 0.18.1 (`5067101`, `c0e3230`); the 0.18.2
additions are described in section 8. Not pushed.

## 1. The rule from now on

**No more `print()` banners and no more hand-centred `strrep("#", ...)`
frames. Every informational console line goes through `.ctmaSay()`.**

- `.ctmaSay()` always writes with `message()`, so `suppressMessages()` works
  and nothing reaches stdout.
- Do not change the `cat()` output of `print`/`summary` methods; that is
  result output, not progress chatter.
- Warnings and errors stay `warning()`/`stop()`.

## 2. Helper API (`R/ctmaConsole.R`)

```r
.ctmaSay(text, level = c("section", "note", "progress"), verbose = NULL,
         width = 81L)
```

| level | format | shown at verbosity | use for |
|---|---|---|---|
| `"section"` | the familiar 81-character `#` frame, text centred, three lines | >= 1 | headings ("Egger's test"), start of a major step ("Fitting SingleStudyModel 3 of 6") |
| `"note"` | `## Note: text`, continuation lines indented by 9 spaces, wrapped at 81 | >= 1 | information the user should read |
| `"progress"` | `-- text`, one line | >= 2 | per-step or per-iteration status |

- A leading `"Note: "` or `"Just a note: "` in `text` is dropped for level
  `"note"`, so it is never doubled.
- `.ctma_print_message(text, width, prefix, level = "note", verbose = NULL)`
  still exists for old callers and routes to `.ctmaSay()`; its default level is
  now `"note"`.
- `.ctmaVerbosity(verbose = NULL)` resolves the level of a call:
  `NULL` takes the option; a number is the level for this call (clamped to
  0..2); `FALSE` is 0; `TRUE` is 2 unless the session is silenced with
  `options(CoTiMA.verbose = 0)` (because `TRUE` is the long-standing *default*
  of `ctmaRePrep()`, `ctmaReFit()`, `ctmaReMLFit()` and therefore not an
  explicit request).
- **Careful:** in `ctmaInit()`, `ctmaFit()`, `ctmaAllInvFit()`, `ctmaPower()`
  and `ctmaEqual()` the argument `verbose` is the *engine's* verbosity
  (passed to ctsem/Stan). Never pass it to `.ctmaSay()` there; those
  functions use the option only.

## 3. Options (documented in `man/CoTiMA2-options.Rd`)

| option | default | meaning |
|---|---|---|
| `CoTiMA.verbose` | `1` | 0 = only warnings/errors; 1 = sections, notes and the NUTS progress block; 2 = also progress lines and full backend output |
| `CoTiMA.progress_interval` | `15` | seconds between two updates of the NUTS progress display |
| `CoTiMA.progress_style` | `"auto"` | `"auto"` adapts to the console (section 8); `"block"` prints a new block every interval (0.18.1 behaviour); `"line"` keeps ctsem's original one-line display; `"none"` shows no sampling progress |

## 4. NUTS progress block (ctsemjulia backend)

The one-line display (`sampling 345/1000 | 0.7/s | 15m 57s at this rate |
logp|u -16404.13 | depth 3.3 | div 0 | chains 988 493 345 464`) is produced by
**ctsem's** Julia engine (`ContinuousTimeSEM/src/progress.jl`,
`sample_run.jl`, `saem.jl`), not by CoTiMA2. ctsem hands every line to R
through `message()` (its internal `.ctProgressSink()`), redrawn in place with
`"\r"`. CoTiMA2 does **not** patch ctsem. Instead `.ctmaWithNativeNotices()`
(`R/ctmaInitHelpers.R`), which wraps every native `ctsem::ctFit()` call via
`.ctmaNativeCtsemJuliaFit()`, now runs `.ctmaProgressHandler()` as a calling
handler:

- `.ctmaParseProgressLine()` recognises `warmup|sampling|learning d/t | ...`
  lines (optimiser lines are left alone) and splits the fields;
  `.ctmaParseProgressDone()` recognises `... done in X`.
- The first line of a phase and then one line every
  `CoTiMA.progress_interval` seconds become a block
  (`.ctmaFormatProgressBlock()`); all other lines and the engine's empty
  line-break messages are muffled. A phase change prints immediately.
- "Progress (slowest chain)" is the engine's counter (it reports the chain
  furthest behind). "Progress (fastest chain)" is the maximum of the `chains`
  field; with all chains in step the engine omits that field and both rows are
  equal. A chain shown as `1000+15` during warm-up has finished warm-up and
  drawn 15 draws. With more than eight chains the engine reports counts of
  ended/running chains only; then the fastest chain is "not reported".
- Unknown fields are shown with their raw key, so a new engine field is never
  lost.
- At verbosity 0 the engine lines are muffled entirely.
- If ctsem changes its line format, the parser simply stops recognising the
  line and the original display appears unchanged (fail-safe).

The legacy pilot backend (`backend = "julia"`, `ctmaJuliaFit()`, and
`ctmaReFit()` with Julia NUTS) prints from CoTiMA2's own
`inst/julia/CtsemJulia.jl` directly to the console; that output cannot be
reformatted from R. Its switches now follow the verbosity:
`nuts_progress` on at >= 1, `show_trace` (Optim trace) on at >= 2, unless set
explicitly. `ctmaJuliaFit(nuts_progress = NULL, show_trace = NULL)` are the
new defaults; `ctmaBackendDefaults()` reports the values for the current
option.

## 5. What was replaced

| file | replaced |
|---|---|
| `R/ctmaAllInvFit.R` | 12 `print()` banner blocks (37 lines) |
| `R/ctmaBiG.R` | 5 `print()` banner blocks (15 lines), now sections |
| `R/ctmaFit.R` | 9 `print()` banner blocks (28 lines, one commented out), 1 hand-centred block |
| `R/ctmaInit.R` | 8 `print()` banner blocks (24 lines, one commented out), 6 hand-centred blocks (16 `strrep` lines) |
| `R/ctmaPlotCtsemMod.R` | 1 `print()` banner block, now progress |
| `R/ctmaReMLFit.R` | `print()` fallback in `.ctma_try_message()`; messages are progress now |
| `R/ctmaReFit.R` | `.ctmaFormatNote()` moved to `R/ctmaConsole.R`; stage messages `CoTiMA study RE i/n` are progress; NUTS run framed by start/finish progress lines |
| `R/ctmaReMoments.R`, `R/zzz.R`, `R/ctmaPRawExport.R` | explicit levels (progress / section / note) |
| `R/ctmaInitHelpers.R` | progress handler; start/finish progress lines around native fits |
| `R/ctmaBackendArgs.R`, `R/ctmaJuliaFit.R`, `man/ctmaJuliaFit.Rd` | backend progress follows the verbosity |

Wording was kept. Typos fixed: "attmepts" -> "attempts"; "Could take long !!!"
-> "This could take long!"; missing full stops added; the leading "Note:" of
banner texts became the level.

Remaining `strrep("#", ...)` calls in `R/` are only the section formatter
`.ctmaFormatNote()` in `R/ctmaConsole.R`; a test pins that.

## 6. Before / after

Before (stdout, not silenceable with `suppressMessages()`):

```
[1] "#################################################################################"
[1] "######## Note: Individually varying intercepts model requested.  #########"
[1] "#################################################################################"
```

After (`message()`):

```
## Note: Individually varying intercepts model requested.
```

Before: `sampling   345/1000  |   0.7/s | 15m 57s at this rate | logp|u   -16404.13 | depth  3.3 | div 0 | chains 988 493 345 464`

After (every 15 s, new lines):

```
-- NUTS sampling, update 10:42:00 -----------------------------------------------
   Progress (slowest chain)       345 / 1000 draws (34 %)
   Progress (fastest chain)       988 / 1000 draws (98 %)
   Speed                          0.7 draws/s
   Estimated time to finish step  15m 57s (at the current speed)
   Log posterior given effects    -16404.13
   Mean tree depth                3.3
   Divergent transitions          0
   Draws per chain                988 | 493 | 345 | 464
-- NUTS sampling finished in 23m 10s
```

## 7. How to test

```r
pkgload::load_all("<your folder>", quiet = TRUE)
testthat::test_file("<your folder>/tests/testthat/test-console-output.R")
```

`tests/testthat/test-console-output.R` (72 assertions, no engine): levels and
formats, option 0 silences, nothing on stdout, `.ctma_print_message()`
compatibility, no banners left in `R/`, parsing of the engine line, the block
(slowest/fastest chain, interval, muffling, `"line"` style, verbosity 0), the
backend defaults and the native wrapper. Full suite on 2026-12-16: 113 files,
3915 assertions, 0 failed, 0 errors. No `R CMD check` was run for this change.

When you add console output: pick the level, call `.ctmaSay()`, and add an
`expect_message()`/`expect_silent()` assertion if the output matters.

## 8. Additions in 0.18.2 (2026-12-16, after Christian's first real run)

### 8.1 The progress block is overwritten instead of appended

Christian saw a new block every 15 s and asked for the display to be
overwritten. What a console can do decides how:

| console | `\r` (overwrite one line) | cursor up / erase (redraw several lines) | display with `"auto"` |
|---|---|---|---|
| terminal (also the RStudio *Terminal* tab) | yes | yes | the full block is redrawn in place every interval (`ESC[nA ESC[J`) |
| RStudio *Console* | yes | **no** (it renders ANSI colours, but ignores cursor movement) | one status line (<= 80 characters) overwritten every interval, e.g. `NUTS warm-up 7/1000 (fastest 18) \| 0.4 it/s \| ETA 38m 37s \| div(warm-up) 4`; the full block as new lines at the start, at 25, 50 and 75 % and at the end of the warm-up and of the sampling phase |
| knitr, `sink()`, `Rscript`, log files | no | no | only the milestone blocks, no 15 s output |

- Detection: `.ctmaConsoleCapabilities()` in `R/ctmaConsole.R`. It follows
  `cli::is_dynamic_tty()` and `cli::is_ansi_tty()` (cli 3.6, read from the
  installed source) without depending on cli, with one deliberate difference:
  `cli::is_ansi_tty()` is `TRUE` in the RStudio console because it renders
  colours, but cursor movement does not work there, so CoTiMA2 treats RStudio
  as dynamic-only. RStudio is recognised by `RSTUDIO = "1"` without
  `RSTUDIO_TERM` (which marks the Terminal tab).
- The status line is written with `message("\r", line, appendLF = FALSE)`,
  i.e. on stderr, exactly as ctsem's own sink already did for its one-line
  display in RStudio, so `suppressMessages()` keeps working. Every other
  message that passes through `.ctmaWithNativeNotices()` first calls
  `attr(handler, "interrupt")()`, which ends an open status line with a
  newline (no garbled lines) and makes the next block start below. When the
  fit returns or fails, `attr(handler, "finish")()` only ends the open line; no
  "finished" block is invented for a phase that never reported its end.
- The "finished" block of a phase is the last update with progress set to
  100 % and without the time estimate. ctsem has no closing line for the
  warm-up, so the warm-up ends when the first sampling line arrives.
- Warm-up divergences read `Divergent transitions  4 (warm-up, usually
  harmless)` in the block and `div(warm-up) 4` in the status line.
- Not verified in a real RStudio session on this machine (no GUI); the RStudio
  behaviour rests on cli's documented detection and on ctsem's own sink, which
  already overwrote its one-line display there with the same mechanism.

### 8.2 Wide messages

- ctsem's sampling announcement (`ctsem:::.ctBackendSampleRun()`, via
  `message()`) is turned into a block by `.ctmaEngineMessage()`:

  ```
  -- Joint posterior sampling (SAEM kernel) ---------------------------------------
     Sampled                        population parameters and random effects
     Chains                         4
     Draws per chain                1000 warmup + up to 2000
     Stops when                     min ESS >= 200 and R-hat <= 1.01
  ```

  NUTS, learnt-map and tempered-SMC variants are recognised too. Any other
  single-line engine message wider than 81 characters is wrapped at 81 with a
  two-space indent; short messages and in-place lines are left alone.
- 28 long single-line `message()` calls in CoTiMA2 itself now use the new
  shorthands `.ctmaNote(...)` (25) and `.ctmaProgress(...)` (3), which paste
  their arguments like `message()` and wrap at 81: `ctmaBackendArgs.R`,
  `ctmaBinaryIntercepts.R` (2), `ctmaCtsemJuliaLaplace.R`, `ctmaEqual.R` (4),
  `ctmaFitConfig.R` (2), `ctmaInitHelpers.R` (3), `ctmaJuliaFit.R` (6),
  `ctmaOptimizeRandomDetermined.R` (progress), `ctmaOptimizeSystematic.R` (2,
  one progress), `ctmaPlot.R`, `ctmaStationary.R` (3), `ctmaSummary.R`,
  `ctmaTablesStan.R` (progress).
- Consequence for tests: a message may now contain line breaks, so an
  `expect_message()` pattern must use `\\s+` instead of a literal space where
  a break can fall. Four existing tests were adjusted accordingly
  (`test-ctma-init-helpers.R`, `test-ctsem-julia-laplace-adapter.R`,
  `test-stationary-diffusions.R`).

### 8.3 Tests

`tests/testthat/test-console-output.R` now has 131 assertions (detection with
mocked environment, status line <= 80 characters, milestone selection, the
warm-up label, the in-place redraw sequence, `"none"`, the sampling
announcement). Full suite: 113 files, 3974 assertions, 0 failed, 0 errors.

