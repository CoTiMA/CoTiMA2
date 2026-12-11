## Translate the `plotEffects` argument of ctmaPlot() into DRIFT column
## positions. The DRIFT labels are the identity the figures, the legend and the
## ctsem style already use; plotAutoEffects/plotCrossEffects remain the coarse
## equivalent for backward compatibility.
##
## Accepted forms:
##   NULL              keep the two logical switches (default)
##   TRUE / FALSE      all effects / no effect
##   c("V1toV2", ...)  exactly these effects, in DRIFT label spelling
.ctmaPlotEffectColumns <- function(plotEffects, autoCols, crossCols, driftNames,
    nlatent) {
  if (is.logical(plotEffects)) {
    if (length(plotEffects) != 1L || is.na(plotEffects)) {
      stop("plotEffects must be a single logical value or a character vector of ",
        "DRIFT effect labels.", call. = FALSE)
    }
    return(if (plotEffects) c(autoCols, crossCols) else integer(0))
  }
  if (!is.character(plotEffects) || !length(plotEffects)) {
    stop("plotEffects must be NULL, a single logical value, or a character ",
      "vector of DRIFT effect labels such as c(\"V1toV2\", \"V2toV1\").",
      call. = FALSE)
  }
  labels <- driftNames[[1L]]
  if (is.null(labels) || !length(labels)) {
    stop("The fit carries no DRIFT effect labels, so plotEffects cannot be ",
      "resolved. Use plotAutoEffects and plotCrossEffects instead.",
      call. = FALSE)
  }
  normalise <- function(x) gsub("[[:space:]]", "", as.character(x))
  index <- match(normalise(plotEffects), normalise(labels))
  unknown <- plotEffects[is.na(index)]
  if (length(unknown)) {
    stop("plotEffects names unknown effects: ", paste(unknown, collapse = ", "),
      ". Available effects are: ", paste(labels, collapse = ", "), ".",
      call. = FALSE)
  }
  as.integer(index)
}
