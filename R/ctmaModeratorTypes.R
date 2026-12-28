# Moderator types and TI predictors of ctmaFit().
#
# `mod.type` holds one type for all moderators or one type per moderator, in the
# order of `mod.number`. Continuous moderators enter the model as one TI
# predictor each, categorical moderators as one dummy per category except the
# lowest.

# One type per moderator, or an error that names the argument.
.ctmaModeratorTypes <- function(mod.type, n.moderators, argument = "mod.type") {
  if (!is.character(mod.type) || !length(mod.type) || anyNA(mod.type) ||
      !all(tolower(mod.type) %in% c("cont", "cat"))) stop(
    argument, " must be \"cont\" or \"cat\".", call. = FALSE)
  mod.type <- tolower(mod.type)
  if (!length(mod.type) %in% c(1L, n.moderators)) stop(
    argument, " needs one type for all moderators or one type per moderator (",
    n.moderators, "), but ", length(mod.type), " types were provided.",
    call. = FALSE)
  rep_len(mod.type, n.moderators)
}

# Moderators whose categories are compared: positions in `mod.number`. Without
# `modsToCompare` this is the first categorical moderator.
.ctmaModeratorsToCompare <- function(modsToCompare, types) {
  if (is.null(modsToCompare)) return(which(types == "cat")[1L])
  if (!is.numeric(modsToCompare) || !length(modsToCompare) ||
      !all(modsToCompare %in% seq_along(types))) stop(
    "modsToCompare must give positions in mod.number.", call. = FALSE)
  if (any(types[modsToCompare] != "cat")) stop(
    "modsToCompare selects a continuous moderator; categories can be compared ",
    "for categorical moderators only.", call. = FALSE)
  as.integer(modsToCompare)
}

# TI predictors and stored coding of all moderators. `values` has one column per
# moderator and one row per person, `inputValues` the same before
# `catsToCompare` changed category values.
.ctmaModeratorPredictors <- function(values, inputValues, types, groups, names,
    firstTI, scaleMod, transfMod = NULL) {
  values <- as.matrix(values)
  rownames(values) <- NULL
  # transfMod replaces the standardisation (ctmaFit() switches scaleMod off), so
  # the coding below describes the transformed values.
  for (i in seq_along(transfMod)) {
    x <- values[, i]
    values[, i] <- as.numeric(eval(parse(text = transfMod[i])))
  }
  columns <- predictors <- centers <- scales <- categories <-
    vector("list", ncol(values))
  nextTI <- firstTI
  for (i in seq_len(ncol(values))) {
    x <- as.numeric(values[, i])
    if (types[i] == "cont") {
      centers[[i]] <- if (scaleMod) mean(x) else 0
      scales[[i]] <- if (scaleMod) stats::sd(x) else 1
      columns[[i]] <- matrix((x - centers[[i]]) / scales[[i]], ncol = 1L)
    } else {
      categories[[i]] <- sort(unique(x))
      dummies <- outer(x, categories[[i]][-1L], `==`) * 1
      centers[[i]] <- if (scaleMod) colMeans(dummies) else rep(0, ncol(dummies))
      scales[[i]] <- 1
      columns[[i]] <- sweep(dummies, 2L, centers[[i]], `-`)
    }
    predictors[[i]] <- paste0("TI", seq.int(nextTI, length.out = ncol(columns[[i]])))
    nextTI <- nextTI + ncol(columns[[i]])
  }
  data <- do.call(cbind, columns)
  colnames(data) <- unlist(predictors)
  list(data = data,
    coding = .ctmaModeratorCoding(values, predictors, groups, names, centers,
      scales, categories,
      categoryMap = .ctmaModeratorCategoryMap(inputValues, values)))
}

# Effect columns that a category contrast removes: the dummies of the compared
# categories, which are the lowest fitted values, so that these categories share
# the effects of the reference category.
.ctmaContrastEffectColumns <- function(coding, modsToCompare, catsToCompare) {
  paste0(unlist(lapply(coding[modsToCompare], function(entry)
    entry$predictors[seq_len(length(catsToCompare) - 1L)])), "_effect")
}

# Row labels of the moderator effects in the Stan summary.
.ctmaModeratorEffectLabels <- function(labels, coding, names) {
  for (i in seq_along(coding)) {
    entry <- coding[[i]]
    for (j in seq_along(entry$predictors)) {
      new <- if (is.null(entry$categories)) paste0(names[i], "_on_") else
        paste0(.ctmaNativeCategoryLabel(entry$categories[j + 1L], entry$categoryMap),
          "  (category value) of ", names[i], "_on")
      labels <- sub(paste0("^tip_", entry$predictors[j], "(?=_)"), new, labels,
        perl = TRUE)
    }
  }
  labels
}
