#' Report Cell Ontology versions and the loaded file's provenance
#'
#' @description Compare the current official release, OLS index and an optional
#'   analysis object. This function does not download the ontology. Failed
#'   lookups are reported as missing values with the error text in
#'   \code{lookup_errors}. A date match does not certify individual mappings.
#' @param clData Optional ontology returned by \code{CLload()}.
#' @param online Query GitHub and OLS. Set to FALSE for offline reports.
#' @return A named list with package, latest, OLS, loaded and bundled marker
#'   versions, the source and checksums of a loaded OBO, \code{versions_match}
#'   and \code{lookup_errors}. The comparison excludes the marker source
#'   snapshot. It is NA when required remote dates are unavailable.
#' @export
#' @examples
#' CLversion(online = FALSE)
#' \dontrun{
#' cl <- CLload()
#' CLversion(cl)
#' }
CLversion <- function(clData = NULL, online = TRUE) {
  online <- .validate_logical_scalar(online, "online")
  if (!is.null(clData)) .validate_cldata(clData)
  errors <- list()
  lookup <- function(name, fun) {
    if (!online) return(NA_character_)
    tryCatch({
      value <- .normalise_cl_release(fun())
      if (is.na(value)) stop("No valid release date reported.")
      value
    }, error = function(e) {
      errors[[name]] <<- conditionMessage(e)
      NA_character_
    })
  }
  latest <- lookup("latest", .latest_cl_release)
  ols <- lookup("ols", .ols_cl_version)
  loaded <- .cl_ontology_release(clData)
  releases <- c(latest, ols, if (!is.null(clData)) loaded)
  field <- function(key) {
    value <- attr(clData, key, exact = TRUE)
    if (is.null(value)) NA_character_ else value
  }
  list(
    package_version = as.character(getNamespaceVersion("CellOnTools")),
    latest_release = latest,
    ols_release = ols,
    ontology_release = loaded,
    ontology_source = field("ontology_source"),
    ontology_md5 = field("ontology_md5"),
    ontology_sha256 = field("ontology_sha256"),
    marker_release = .CL_MARKER_RELEASE,
    versions_match = if (anyNA(releases)) NA else length(unique(releases)) == 1L,
    lookup_errors = errors
  )
}
