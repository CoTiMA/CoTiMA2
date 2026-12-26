# Upper limit of the standard error axis of funnel plots. A single study with a
# very large standard error compresses all other studies into one spot.

# Largest standard error that is not extreme (third quartile plus three times
# the interquartile range).
.ctmaFunnelAutoLimit <- function(se) {
  quartiles <- stats::quantile(se, c(.25, .75), names = FALSE)
  max(se[se <= quartiles[2L] + 3 * diff(quartiles)])
}

.ctmaCheckFunnelLimit <- function(limit) {
  if (is.null(limit) || identical(limit, "auto") ||
      (is.numeric(limit) && length(limit) == 1L && is.finite(limit) &&
        limit > 0)) {
    return(invisible(limit))
  }
  stop("'funnelMaxSE' must be NULL, \"auto\", or one positive number.",
    call. = FALSE)
}

# Which studies are shown under the limit, and the label naming the others.
.ctmaFunnelStudies <- function(se, limit, study_numbers, effect) {
  .ctmaCheckFunnelLimit(limit)
  if (is.null(limit)) {
    return(list(shown = rep(TRUE, length(se)), label = NULL))
  }
  if (identical(limit, "auto")) limit <- .ctmaFunnelAutoLimit(se)
  shown <- se <= limit
  if (!any(shown)) {
    stop("No study has a standard error up to funnelMaxSE = ", limit,
      " for ", effect, ". The smallest one is ", signif(min(se), 3), ".",
      call. = FALSE)
  }
  if (all(shown)) return(list(shown = shown, label = NULL))
  if (length(study_numbers) != length(se)) study_numbers <- seq_along(se)
  omitted <- paste0(study_numbers[!shown], " (", signif(se[!shown], 2), ")")
  message("Funnel plot for ", effect, ". Not shown, study (SE): ",
    paste(omitted, collapse = ", "))
  # Keep the label in the plot on one line; the message above names all studies.
  if (length(omitted) > 5L) {
    omitted <- c(omitted[1:5], paste("and", length(omitted) - 5L, "more"))
  }
  label <- paste0("Not shown, study (SE): ", paste(omitted, collapse = ", "))
  list(shown = shown, label = label)
}
