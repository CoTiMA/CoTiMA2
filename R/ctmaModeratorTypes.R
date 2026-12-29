# Moderator types and TI predictors of ctmaFit().
#
# `mod.type` holds one type for all moderators or one type per moderator, in the
# order of `mod.number`. Continuous moderators enter the model as one TI
# predictor each, categorical moderators as one dummy per category except the
# reference, which is the lowest or, in a contrast, the lowest compared one.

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
# moderator and one row per person. `contrasts` has the compared categories per
# moderator, in original values, or NULL. They come first, in ascending order,
# so that the lowest one is the reference and the first dummies belong to the
# others; category values themselves are never changed.
.ctmaModeratorPredictors <- function(values, types, groups, names,
    firstTI, scaleMod, transfMod = NULL, contrasts = NULL) {
  values <- as.matrix(values)
  inputValues <- values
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
      categories[[i]] <- .ctmaCategoryOrder(inputValues[, i], x,
        if (length(contrasts)) contrasts[[i]])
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

# Fitted categories, the reference first. `compared` are original values.
.ctmaCategoryOrder <- function(input, fitted, compared = NULL) {
  all <- sort(unique(fitted))
  if (is.null(compared)) return(all)
  if (length(all) < length(unique(input))) stop(
    "transfMod gives several categories of a compared moderator the same ",
    "value, so catsToCompare would compare other categories than requested. ",
    "Use a transformation that keeps the categories distinct, or none.",
    call. = FALSE)
  first <- sort(unique(fitted[input %in% compared]))
  c(first, setdiff(all, first))
}

# Compared categories: at least two distinct values, all of them available in
# every selected moderator. Returns one element per moderator column, NULL
# where nothing is compared.
.ctmaCategoryContrasts <- function(values, modsToCompare, catsToCompare) {
  contrasts <- vector("list", ncol(values))
  if (is.null(catsToCompare)) return(contrasts)
  catsToCompare <- suppressWarnings(as.numeric(catsToCompare))
  if (anyNA(catsToCompare) || length(catsToCompare) < 2L ||
      anyDuplicated(catsToCompare)) stop(
    "catsToCompare must give at least two different category values.",
    call. = FALSE)
  for (i in modsToCompare) {
    missing <- setdiff(catsToCompare, values[, i])
    if (length(missing)) stop(
      "At least one of the categories that should be compared is not available ",
      "in the data: ", paste(missing, collapse = ", "), ".", call. = FALSE)
    contrasts[[i]] <- catsToCompare
  }
  contrasts
}

# Study-level categories found in one study only. Their effects can be
# estimated, but not be separated from other characteristics of that study.
.ctmaSingleStudyCategories <- function(values, types, groups, names) {
  groups <- as.vector(groups)
  out <- character()
  for (i in which(types == "cat")) {
    studies <- tapply(groups, values[, i], function(g) length(unique(g)))
    single <- names(studies)[studies == 1L]
    name <- if (length(names) >= i && !is.na(names[i]) && nzchar(names[i]))
      names[i] else paste("Moderator", i)
    if (length(single)) out <- c(out,
      paste0(name, ": ", paste(single, collapse = ", ")))
  }
  out
}

# Drift effects moderated by study-level moderators. The study dummies already
# explain every difference between studies in a drift effect that varies
# between studies, so a moderator (or cluster) effect on it is not identified.
.ctmaIdentifiedDrift <- function(drift, studyDrift, explicit = FALSE,
    what = "moderator") {
  conflict <- intersect(drift, studyDrift)
  if (!length(conflict)) return(drift)
  reason <- paste0("The effects of the ", what, " on ",
    paste(conflict, collapse = ", "), " are not identified, because these ",
    "drift effects vary freely between studies")
  rest <- setdiff(drift, conflict)
  if (explicit || !length(rest)) stop(reason, ". Set them invariant with ",
    "invariantDrift", if (identical(what, "moderator")) ", or remove them from moderatedDrift",
    ".", call. = FALSE)
  .ctmaSay(paste0(reason, ". They are left out; the ", what, " affects ",
    paste(rest, collapse = ", "), " only."), level = "note")
  rest
}

# Cluster dummies affect DRIFT only: the study dummies already explain all
# differences between clusters in the other matrices.
.ctmaApplyClusterEffects <- function(model, columns, drift) {
  if (!length(columns)) return(model)
  model$pars[, columns] <- FALSE
  model$pars[model$pars$matrix %in% "DRIFT" & model$pars$param %in% drift,
    columns] <- TRUE
  model
}

# Effect columns that a category contrast removes: the dummies of the compared
# categories other than the reference, so that all compared categories share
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
