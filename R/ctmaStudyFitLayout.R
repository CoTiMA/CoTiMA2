# One place that knows every shape the studyFitList element takes.
#
#   ctmaInit()       list, one engine fit per primary study
#   ctmaFit()        the pooled engine fit itself
#   ctmaEqual()      the pooled engine fit itself
#   ctmaAllInvFit()  list of length one holding the pooled fit
#   ctmaPower()      the complete ctmaAllInvFit() result, i.e. one level deeper
#   ctmaBiG()        NULL, no per-study fits are retained
#
# The readers (.ctmaPooledJuliaNative(), .ctmaJuliaExtractFit(),
# .ctmaHasJuliaFit()) resolve these shapes through the helpers below instead of
# testing each shape themselves, so that a new shape has to be added in one
# place only.

# Classes that count as a stored estimation-engine fit.
.ctmaStudyFitClasses <- c("ctJuliaFit", "ctmaJuliaFit", "ctStanFit", "ctFit")

.ctmaIsStudyFitObject <- function(x) {
  is.list(x) && inherits(x, .ctmaStudyFitClasses)
}

# TRUE when studyFitList holds one fit per primary study (ctmaInit()).
# Such an object is an initialization fit, never a pooled one. A bare list of
# fits carries no studyList and is therefore not reported as per study here.
.ctmaStudyFitIsPerStudy <- function(object) {
  if (!is.list(object)) return(FALSE)
  fits <- object$studyFitList
  if (!is.list(fits) || !length(fits) || .ctmaIsStudyFitObject(fits)) return(FALSE)
  # A nested CoTiMA object (ctmaPower() stores the whole ctmaAllInvFit() result)
  # is never a per-study list, however many fields it happens to have.
  if (!is.null(fits[["studyFitList", exact = TRUE]])) return(FALSE)
  # Every element must be a stored engine fit and none may be a container. A
  # bare length comparison would let a nested object through whenever its field
  # count happens to equal the number of studies.
  usable <- vapply(fits, function(fit) is.null(fit) || .ctmaIsStudyFitObject(fit),
    logical(1))
  if (!all(usable)) return(FALSE)
  studies <- object$studyList
  is.list(studies) && length(studies) == length(fits)
}

# An empty slot of a per-study list: a study whose fit failed (NULL) or the
# reference_only placeholder of the shipped example objects.
.ctmaStudyFitSlotEmpty <- function(x) {
  is.null(x) || (is.list(x) && !.ctmaIsStudyFitObject(x) &&
    isTRUE(x[["reference_only", exact = TRUE]]))
}

# A list whose elements are all engine fits or empty slots is positional: its
# element k belongs to primary study k. Dropping the empty slots would shift
# every later study by one, so they are kept as NULL. Any other list is an
# unknown container and only its engine fits are returned.
.ctmaStudyFitPositional <- function(fits) {
  fits <- unname(fits)
  positional <- length(fits) && all(vapply(fits, function(fit)
    .ctmaIsStudyFitObject(fit) || .ctmaStudyFitSlotEmpty(fit), logical(1)))
  if (!positional) return(Filter(.ctmaIsStudyFitObject, fits))
  lapply(fits, function(fit) if (.ctmaIsStudyFitObject(fit)) fit else NULL)
}

# The engine fits an object holds, one slot per study. A slot is NULL when the
# study has no stored fit; slot k is always study k of a per-study list.
.ctmaStudyFitSlots <- function(object, depth = 0L) {
  if (.ctmaIsStudyFitObject(object)) return(list(object))
  if (!is.list(object) || depth > 3L) return(list())
  fits <- object$studyFitList
  if (is.null(fits)) {
    # a bare list of fits, e.g. an extracted ctmaInit()$studyFitList
    if (inherits(object, "CoTiMAFit")) return(list())
    return(.ctmaStudyFitPositional(object))
  }
  if (.ctmaIsStudyFitObject(fits)) return(list(fits))
  if (!is.list(fits)) return(list())
  # a nested CoTiMA object: ctmaPower() stores the whole ctmaAllInvFit() result
  if (!is.null(fits$studyFitList)) {
    return(.ctmaStudyFitSlots(fits, depth = depth + 1L))
  }
  .ctmaStudyFitPositional(fits)
}

# All engine fits an object holds, in the order a reader should try them.
# Empty slots are dropped, so the position here is NOT the study number; use
# .ctmaStudyFitSlots() or .ctmaResolveStudyFit() to address a study.
.ctmaStudyFitCandidates <- function(object, depth = 0L) {
  Filter(Negate(is.null), .ctmaStudyFitSlots(object, depth = depth))
}

# The study-th engine fit held by an object, or NULL when there is none, also
# when that study's slot is empty. Never substitutes another study.
.ctmaResolveStudyFit <- function(object, study = 1L) {
  if (.ctmaIsStudyFitObject(object)) return(object)
  slots <- .ctmaStudyFitSlots(object)
  if (!length(slots)) return(NULL)
  study <- as.integer(study)[1L]
  if (is.na(study) || study < 1L || study > length(slots)) return(NULL)
  slots[[study]]
}
