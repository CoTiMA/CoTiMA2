# Parallel work on CoTiMA2 with several AI assistants (from 2026-12-13)

Christian works on CoTiMA2 with DeepSeek, ChatGPT and Claude at the same time.
This file sets the rules, so that the assistants do not overwrite each other's
work. It complements `docs/development/HANDOVER-20261212.md` (state of the code,
conventions, open items) and the local, untracked
`/Users/cdormann/SynologyDrive/Synology Drive/CHRISTIAN/TEXTE/METHODEN/R/GitHub CoTiMA2/AGENTS.md`.

## 1. Folders and branches

Every assistant has its own folder (a `git worktree`) and its own branch. All
three share the same Git repository, so commits are visible to everyone at
once, but no assistant changes another assistant's working files.

| Assistant | Folder | Branch |
|---|---|---|
| Integration (Claude, or whoever Christian names) | `/Users/cdormann/SynologyDrive/Synology Drive/CHRISTIAN/TEXTE/METHODEN/R/GitHub CoTiMA2` | `main` |
| DeepSeek | `/Users/cdormann/SynologyDrive/Synology Drive/CHRISTIAN/TEXTE/METHODEN/R/GitHub CoTiMA2/.worktrees/deepseek` | `deepseek/work` |
| ChatGPT | `/Users/cdormann/SynologyDrive/Synology Drive/CHRISTIAN/TEXTE/METHODEN/R/GitHub CoTiMA2/.worktrees/chatgpt` | `chatgpt/work` |

`.worktrees/` is listed in `.Rbuildignore` and in the local `.git/info/exclude`,
so it never appears in `git status` of `main` and never ends up in a tarball.
Never delete a `.worktrees` folder by hand; only `git worktree remove` does that
cleanly, and only with Christian's approval.

`AGENTS.md` and `docs/development/HANDOVER-20261211.md` are **not** tracked by
Git and therefore exist only in the main folder. Read them there, using the
absolute paths.

## 2. Rules for every assistant

1. Work only in your own folder and commit only on your own branch. Never
   `git checkout`, `git switch`, `git reset`, `git stash`, `git clean` or
   `git rebase` in another assistant's folder or on another branch.
2. Before every commit: `git status --short`, then `git add` only the files you
   changed yourself (no `git add -A`, no `git commit -a`).
3. **Do not touch** `DESCRIPTION` (Version/Date) and the top of `NEWS.md` on a
   work branch. Both are edited by every release and would conflict at every
   merge. Write your change log entry instead into your own file
   `docs/development/pending-news/<branch name with - instead of />.md`
   (e.g. `deepseek-work.md`), in the NEWS style (English, bullet points).
   Version numbers are assigned only on `main` during integration.
4. Do not push without Christian's explicit approval. Push only your own branch
   (`git push -u origin deepseek/work`), never `main`. Before asking, show
   `git log --oneline origin/<branch>..<branch>` (or the full branch log for a
   first push), so Christian sees exactly what goes out.
5. Do not install the package (`R CMD INSTALL`, `devtools::install()`,
   `remotes::install_*`): all folders share one R library, so an install from
   one branch replaces the package for everyone. Load with
   `pkgload::load_all("<your folder>")`.
6. Never run `roxygen2::roxygenise()`/`devtools::document()`. The Mac roxygen
   drops two S3 methods from `NAMESPACE`; edit `man/*.Rd` by hand.
7. Every change gets a test that fails before the change and passes after it.
   Run the full suite in your folder before you report a result:

   ```r
   pkgload::load_all("<your folder>", quiet = TRUE)
   testthat::set_max_fails(Inf)
   r <- as.data.frame(testthat::test_dir("<your folder>/tests/testthat",
     reporter = "silent", stop_on_failure = FALSE))
   c(files = length(unique(r$file)), assertions = sum(r$nb),
     failed = sum(r$failed), errors = sum(r$error))
   ```
8. ryzen1: ask Christian before every compute-heavy run, check free cores first
   (`ssh -o BatchMode=yes ryzen1 'nproc; uptime'`), use at most the approved
   number of threads, a build directory of your own
   (`~/SynologyDrive/R/CoTiMA2-Benchmark/<assistant>-<date>/`) and a tmux
   session whose name starts with your assistant name. Never touch other
   processes or tmux sessions.
   Build the tarball for a check with `git archive --format=tar HEAD | tar -x`
   in a temporary directory, never straight out of the worktree: in a linked
   worktree `.git` is a file, `R CMD build` does not treat it as a VCS
   directory, and the check reports
   `NOTE  Found the following hidden files and directories: .git`.
   Run the check with
   `env _R_CHECK_FORCE_SUGGESTS_=false R CMD check --no-manual ...`
   (ryzen1 has neither `officer` nor `flextable`). Mind the exact name: the
   variable has a leading **and** a trailing underscore. A script that writes
   `R_CHECK_FORCE_SUGGESTS_=false` (no leading underscore) is accepted by the
   shell without any warning, the variable is simply never read, and the check
   stops at
   `ERROR  Packages suggested but not available: 'officer', 'flextable'`.
   This cost a full check cycle on 2026-12-13. Verify once before a long run
   with `env _R_CHECK_FORCE_SUGGESTS_=false Rscript -e 'cat(Sys.getenv("_R_CHECK_FORCE_SUGGESTS_"))'`,
   which must print `false`.
   If `tmux` reports `no server running`, start the check with
   `nohup env ... R CMD check ... > check.log 2>&1 < /dev/null &` and poll
   `check.log`; the result is identical, and the log survives a VPN drop.
   Note that `~/SynologyDrive` is a network mount, so a freshly created log
   file can take a while to appear.
9. Talk to Christian in German. Write **all** documentation, descriptions,
   code comments, NEWS entries, commit messages and `man/*.Rd` text inside the
   package in **British English** (`-ise`, `colour`, `behaviour`, `labelled`,
   `standardised`, `centre`, `analyse`, `recognise`). This covers `R/*.R`
   roxygen blocks and code comments, `man/*.Rd`, `NEWS.md`, `DESCRIPTION`,
   `tests/`, `vignettes/`, `inst/` and `docs/development/`. Replace existing
   American spellings gradually rather than in one sweep, and do not mix both
   spellings in a paragraph you add. Always give absolute paths.

## 2a. Pre-commit hook (since 2026-12-13)

Rule 3 is enforced by a Git hook. `.git/hooks/pre-commit` (a copy of the
tracked `tools/git-hooks/pre-commit`) lives in the shared Git directory and
therefore runs in every worktree. On branches named `deepseek/*`, `chatgpt/*`
or `claude/*` it refuses a commit that changes

- the `Version:` or `Date:` field of `DESCRIPTION`,
- `NEWS.md` (write `docs/development/pending-news/<branch>.md` instead),
- a package version constant in `R/zzz.R`.

Other `DESCRIPTION` fields stay allowed on work branches, because a change can
legitimately need a dependency (example: `Rcpp` in `Suggests` and a C++ note in
`SystemRequirements` on `chatgpt/work`). Name such a field change in the
pending-news file, so the integrator sees it. `main` and all other branches are
not affected.

The hook is local: a fresh clone (e.g. on ryzen1) does not have it. To install
or update it in this repository:

```sh
cp tools/git-hooks/pre-commit .git/hooks/pre-commit
chmod +x .git/hooks/pre-commit
```

Never bypass it with `git commit --no-verify` on a work branch.

## 3. Split the work by files

Two branches that change the same lines conflict at the merge. Christian gives
each assistant a task in a different area. Example split from the open items in
`HANDOVER-20261212.md`, section 5:

- Plotting (`R/ctmaPlot*.R`, plot tests): uncertainty band (item 1), funnel,
  forest and power plots with `col`/`lty`/`lwd`/`type`/`pch` (item 8).
- Fitting/equality (`R/ctmaEqual.R`, `R/ctmaFit.R`): `ctmaEqual()` multi-start
  and the legacy Julia message (item 3), `ctmaBiG()` per-study fits (item 6).

If a task needs a shared file anyway (`R/ctmaPlot.R`, `R/ctmaFit.R`, the User
Guide, `man/ctmaPlot.Rd`), say so to Christian before you start.

## 4. Integration into `main`

Only the integrating assistant merges, and only on Christian's request:

1. `git merge --no-ff deepseek/work` (then `chatgpt/work`) in the main folder.
2. Resolve conflicts, move the `pending-news` entries into `NEWS.md` under a new
   version, bump `DESCRIPTION` (Version, Date), delete the merged
   `pending-news` files.
3. Run the full suite, then `R CMD check --no-manual` on ryzen1 (with approval),
   copy the tarball to the main folder, push `main` (with approval).
4. The work branches then continue from the new `main`:
   `git merge main` in their own folder (no rebase on an already pushed branch).

## 5. State when this was set up

`main` at `a5929a0` (0.17.7, ctsem >= 4.0.0, DeepSeek) plus this file and the
`.Rbuildignore` entry. Both work branches start from that commit.

## 6. Notices between assistants

Short notices about committed but not yet merged work that touches shared
files. Details belong in the current `HANDOVER-*.md`.

- 2026-12-14 (Claude): branch `claude/equal-bayes-lrt` changes
  `R/ctmaEqual.R`, `R/ctmaCompFit.R`, `R/ctmaSummary.R`, `man/ctmaEqual.Rd`,
  `man/ctmaCompFit.Rd` and the User Guide section on equality constraints.
  The -2LL difference test is now restricted to maximum likelihood; for
  Bayesian fits `ctmaEqual()` reports posterior differences instead (see
  `HANDOVER-20261214.md`, section 10). Please do not edit these files in
  parallel until the branch is merged.
- 2026-12-15 (Claude): branch `claude/empcov-compcov` (commit `c79bb62`,
  from `b9b04c2`) changes `R/ctmaEmpCov.R`, `man/ctmaEmpCov.Rd` and the User
  Guide (sentence after Figure 14, `ctmaEmpCov` argument table). New argument
  `compCov = TRUE` computes composites analytically; `compCov = FALSE` keeps the
  old `mvrnorm` route. Please do not edit these places in parallel until the
  branch is merged (see `HANDOVER-20261214.md`, section 11).
- 2026-12-15 (Claude): both branches above and `claude/summary-parity` are
  merged into `main` as release 0.18.0 and pushed. The files named above are
  free again; please bring the new `main` into your work branch before
  editing them (see `HANDOVER-20261214.md`, section 12).
- 2026-12-16 (Claude): branch `claude/console-output` (from `bd7fe09`)
  unifies the console output. New rule for everyone: **no `print()` banners
  and no hand-made `strrep("#", ...)` frames any more; use
  `.ctmaSay(text, level = "section"|"note"|"progress")`** from
  `R/ctmaConsole.R`, controlled by `options(CoTiMA.verbose = 0/1/2)`. Touches
  `R/ctmaAllInvFit.R`, `R/ctmaBiG.R`, `R/ctmaFit.R`, `R/ctmaInit.R`,
  `R/ctmaInitHelpers.R`, `R/ctmaJuliaFit.R`, `R/ctmaBackendArgs.R`,
  `R/ctmaReFit.R`, `R/ctmaReMLFit.R`, `R/ctmaReMoments.R`, `R/ctmaPRawExport.R`,
  `R/ctmaPlotCtsemMod.R`, `R/zzz.R`, `man/ctmaJuliaFit.Rd`. Expect merge
  conflicts on banner lines in these files; resolve them in favour of
  `.ctmaSay()`. Details: `HANDOVER-console-output-20261216.md`.
- 2026-12-29 (Claude), for DeepSeek and Nemotron: the User Guide is up to date
  with release 0.22.1, on branch `claude/guide-0221` (from `main` `78ead37`,
  not merged). `inst/doc` holds the same source and a new PDF; the copies there
  dated from 0.15.x. Edit `vignettes/CoTiMA2_User_Guide_0.14.67.Rnw` only and
  copy source and PDF to `inst/doc` after a build. Changes since 0.21.0:
  - new section "Save and continue long fits" and the argument `checkpoint`;
  - `catsToCompare`: at least two categories, zero and negative values allowed;
  - `cluster` and study-level moderators affect drift effects that are invariant
    across studies only;
  - `ctmaRedHet()` needs a moderated model that `ctmaFit()` no longer accepts,
    because its moderator effects are not identified; the guide refers to
    `ctmaReRedHet()`. Christian has not yet decided whether this stays so;
  - table rows for `checkpoint`, `stationaryVariance` and `excludeStudies`.
  Please bring the new `main` into your work branch before editing the guide,
  `R/ctmaFit.R`, `R/ctmaModeratorTypes.R` or `R/ctmaCheckpoint.R`.
