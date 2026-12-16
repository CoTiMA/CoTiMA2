% Please edit documentation in R/ctmaConsole.R.
% Written by hand (roxygenise() must not be run on the Mac, see
% docs/development/PARALLEL-WORK-20261213.md).
\name{CoTiMA2-options}
\alias{CoTiMA2-options}
\alias{CoTiMA.verbose}
\alias{CoTiMA.progress_interval}
\alias{CoTiMA.progress_style}
\title{Console options of CoTiMA2}
\description{
CoTiMA2 writes all informational console output through
\code{message()}, so \code{suppressMessages()} silences it. How much is
shown is controlled by the following options.

\describe{
  \item{\code{CoTiMA.verbose}}{Verbosity level, default \code{1}.
    \code{0} shows only warnings and errors; \code{1} shows section
    headings, notes and a sign of life during long sampling runs (the NUTS
    progress block); \code{2} additionally shows step-by-step progress lines
    and the full backend output (e.g. the optimiser trace of the legacy
    Julia backend). \code{TRUE} is read as \code{2} and \code{FALSE} as
    \code{0}.}
  \item{\code{CoTiMA.progress_interval}}{Seconds between two NUTS progress
    blocks, default \code{15}.}
  \item{\code{CoTiMA.progress_style}}{\code{"block"} (default) prints the
    NUTS sampling progress of the \code{ctsemjulia} backend as a labelled
    block of new lines every \code{CoTiMA.progress_interval} seconds, which
    works in every console including RStudio. \code{"line"} keeps the
    engine's original one-line display, which is redrawn in place in a
    terminal.}
}

Functions whose own \code{verbose} argument controls CoTiMA messages
(\code{ctmaRePrep()}, \code{ctmaReFit()}, \code{ctmaReMLFit()}) treat a
numeric \code{verbose} as the level for that call. Their default
\code{verbose = TRUE} shows progress lines, unless
\code{options(CoTiMA.verbose = 0)} silences the session. In
\code{ctmaInit()}, \code{ctmaFit()} and the other fitting functions
\code{verbose} is passed to the estimation engine and does not change the
CoTiMA console output.
}
\examples{
old <- options(CoTiMA.verbose = 0)   # only warnings and errors
options(CoTiMA.verbose = 2)          # everything, including progress
options(CoTiMA.progress_interval = 30, CoTiMA.progress_style = "block")
options(old)
}
