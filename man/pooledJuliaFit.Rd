\name{pooledJuliaFit}
\alias{pooledJuliaFit}
\alias{print.CoTiMAPooledJuliaFit}
\alias{summary.CoTiMAPooledJuliaFit}
\alias{coef.CoTiMAPooledJuliaFit}
\alias{vcov.CoTiMAPooledJuliaFit}
\title{Methods for pooled Julia CoTiMA fits}
\usage{
\method{print}{CoTiMAPooledJuliaFit}(x, ...)
\method{summary}{CoTiMAPooledJuliaFit}(object, ..., pointEstimate = NULL)
\method{coef}{CoTiMAPooledJuliaFit}(object, ...)
\method{vcov}{CoTiMAPooledJuliaFit}(object, ...)
}
\arguments{
\item{pointEstimate}{NULL inherits the fit policy. auto selects mode for ML/MAP where available, mean selects the earlier draw means, and mode requires optimized values.}
\item{x, object}{A pooled Julia CoTiMA fit.}
\item{...}{Arguments forwarded to the corresponding native-fit method.}
}
\description{Pooled Julia results returned by ctmaFit() retain the full native fit in studyFitList. Summaries retain the native fields and additionally report
transformed DRIFT and DIFFUSIONcov estimates on the original time scale.
Raw parameters and diagnostics are not rescaled. Other methods delegate
to the unchanged engine object.}
\value{The native summary plus \code{estimates_fitted_time_scale},
\code{estimates_original_time_scale} and \code{time_scale_info}; or the native
coefficients or covariance matrix. The stored \code{$summary} element carries
\code{loglik}, \code{minus2ll}, \code{n.parameters}, the optimal time lag
fields, \code{max.effects} and \code{estimates}, the parameter table that Stan
fits have always exposed under that name. \code{summary()} adds
\code{effect.timing}, the table of signed maximum effects, optimal time lags
and half-times of emergence and decay described in \code{\link{ctmaOTL}}. It further carries the fields of
the original CoTiMA summary in their established order: \code{model},
\code{scaledTime}, \code{randomIntercepts}, \code{mod.effects},
\code{estimates_original_time_scale} (DRIFT and DIFFUSIONcov rows, multiplied by
\code{scaleTime}), \code{mod_effects_original_time_scale}, and
\code{clus.effects}, \code{message}, \code{clus_effects_original_time_scale}
and \code{WEC_estimates_original_time_scale}, which stay empty because the
native engine fits neither clusters nor WEC models. The pooled object
also carries \code{modelResults} (\code{DRIFT}, \code{DIFFUSION}, \code{T0VAR},
\code{CINT}, their original-time versions and \code{MOD}, row-wise point
estimates as in Stan fits), \code{parameterNames}, \code{model.type},
\code{n.moderators} and \code{invariantDrift}. Native DT intervals retain their fitted
time units; \code{time_scale_info} records the corresponding original intervals. Printing returns the pooled object invisibly.}
\seealso{\code{\link{ctmaFit}}, \code{\link{ctmaFitDiagnostics}}}
