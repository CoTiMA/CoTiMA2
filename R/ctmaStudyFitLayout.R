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

# All engine fits an object holds, in the order a reader should try them.
.ctmaStudyFitCandidates <- function(object, depth = 0L) {
  if (.ctmaIsStudyFitObject(object)) return(list(object))
  if (!is.list(object) || depth > 3L) return(list())
  fits <- object$studyFitList
  if (is.null(fits)) {
    # a bare list of fits, e.g. an extracted ctmaInit()$studyFitList
    if (inherits(object, "CoTiMAFit")) return(list())
    return(Filter(.ctmaIsStudyFitObject, unname(object)))
  }
  if (.ctmaIsStudyFitObject(fits)) return(list(fits))
  if (!is.list(fits)) return(list())
  # a nested CoTiMA object: ctmaPower() stores the whole ctmaAllInvFit() result
  if (!is.null(fits$studyFitList)) {
    return(.ctmaStudyFitCandidates(fits, depth = depth + 1L))
  }
  Filter(.ctmaIsStudyFitObject, unname(fits))
}

# The study-th engine fit held by an object, or NULL when there is none.
.ctmaResolveStudyFit <- function(object, study = 1L) {
  if (.ctmaIsStudyFitObject(object)) return(object)
  candidates <- .ctmaStudyFitCandidates(object)
  if (!length(candidates)) return(NULL)
  study <- as.integer(study)[1L]
  if (is.na(study) || study < 1L || study > length(candidates)) return(NULL)
  candidates[[study]]
}
