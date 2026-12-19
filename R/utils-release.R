# ============================================================================
# utils-release.R
# Internal release metadata and compatibility checks for Cell Ontology.
# ============================================================================

.CL_MARKER_RELEASE <- "2026-06-08"
.CL_MARKER_RELEASE_URL <- paste0(
  "https://purl.obolibrary.org/obo/cl/releases/",
  .CL_MARKER_RELEASE,
  "/cl.obo"
)
.CL_MARKER_RELEASE_MD5 <- "79fcc8bc4dfa70e5de6d3912bcba1f95"
.CL_MARKER_REPLACEMENTS <- c(
  "CL:0000402" = "CL:0000099",
  "CL:4023083" = "CL:4023036",
  "CL:0000555" = "CL:4023161",
  "CL:4023070" = "CL:4023064",
  "CL:0010003" = "CL:0000322",
  "CL:0000651" = "CL:0002181"
)

.normalise_cl_release <- function(x) {
  if (is.null(x) || length(x) != 1L || is.na(x)) return(NA_character_)

  x <- trimws(as.character(x))
  match <- regexpr("\\d{4}-\\d{2}-\\d{2}", x, perl = TRUE)
  if (match[1L] < 0L) return(NA_character_)

  value <- regmatches(x, match)
  if (is.na(as.Date(value, format = "%Y-%m-%d"))) return(NA_character_)
  value
}

.cl_release_urls <- function(release) {
  release <- .normalise_cl_release(release)
  if (is.na(release)) {
    stop("`release` must contain a date in YYYY-MM-DD format.", call. = FALSE)
  }

  c(
    paste0(
      "https://purl.obolibrary.org/obo/cl/releases/",
      release,
      "/cl.obo"
    ),
    paste0(
      "https://github.com/obophenotype/cell-ontology/releases/download/v",
      release,
      "/cl.obo"
    ),
    paste0(
      "https://raw.githubusercontent.com/obophenotype/cell-ontology/v",
      release,
      "/cl.obo"
    )
  )
}

.cl_release_md5 <- function(release) {
  release <- .normalise_cl_release(release)
  if (!is.na(release) && identical(release, .CL_MARKER_RELEASE)) {
    return(.CL_MARKER_RELEASE_MD5)
  }
  if (identical(release, "2026-11-13")) return("5fd9c45821f8304da9cbe750e99452ee")
  NA_character_
}

.cl_release_from_url <- function(url) {
  release <- .normalise_cl_release(url)
  if (is.na(release)) return(NA_character_)
  if (url %in% .cl_release_urls(release)) release else NA_character_
}

.cl_release_from_header <- function(lines) {
  if (is.null(lines) || length(lines) == 0L) return(NA_character_)
  version_line <- grep("^data-version:", lines, value = TRUE)
  if (length(version_line) == 0L) return(NA_character_)
  .normalise_cl_release(version_line[1L])
}

.cl_ontology_release <- function(clData) {
  annotated <- attr(clData, "ontology_release", exact = TRUE)
  if (!is.null(annotated)) {
    release <- .normalise_cl_release(annotated)
    if (!is.na(release)) return(release)
  }
  .cl_release_from_header(attr(clData, "version", exact = TRUE))
}

.annotate_cl_release <- function(clData, source = NULL) {
  attr(clData, "ontology_release") <- .cl_ontology_release(clData)
  if (!is.null(source)) attr(clData, "ontology_source") <- source
  clData
}

.cl_cache_dir <- function() {
  cache_dir <- getOption("CellOnTools.cache_dir", NULL)
  if (is.null(cache_dir)) {
    cache_dir <- file.path(tools::R_user_dir("CellOnTools", "cache"), "ontology")
  }
  if (!is.character(cache_dir) || length(cache_dir) != 1L ||
      is.na(cache_dir) || !nzchar(cache_dir)) {
    stop(
      "Option `CellOnTools.cache_dir` must be a single non-empty path.",
      call. = FALSE
    )
  }
  path.expand(cache_dir)
}

.cl_cache_file <- function(release) {
  release <- .normalise_cl_release(release)
  if (is.na(release)) {
    stop("`release` must contain a date in YYYY-MM-DD format.", call. = FALSE)
  }
  file.path(.cl_cache_dir(), paste0("cl-", release, ".obo"))
}

.ols_cl_version <- function() {
  if (!requireNamespace("rols", quietly = TRUE)) {
    stop("Install the Bioconductor package 'rols' to use OLS.", call. = FALSE)
  }
  as.character(rols::olsVersion("cl"))
}


# The bundled marker provenance above is independent of the analysis target.
.validate_cl_release <- function(release) {
  if (!is.character(release) || length(release) != 1L || is.na(release) ||
      !(identical(release, "latest") ||
        (grepl("^\\d{4}-\\d{2}-\\d{2}$", release) &&
         !is.na(.normalise_cl_release(release))))) {
    stop("Use 'latest' or a valid YYYY-MM-DD date for release.", call. = FALSE)
  }
  release
}

# Only digest values published for the exact cl.obo release asset are trusted.
.release_digests <- new.env(parent = emptyenv())

.parse_cl_release <- function(metadata) {
  tag <- metadata$tag_name
  if (!is.character(tag) || length(tag) != 1L || is.na(tag) ||
      !grepl("^v?[0-9]{4}-[0-9]{2}-[0-9]{2}$", tag) ||
      isTRUE(metadata$draft) || isTRUE(metadata$prerelease)) {
    stop("Invalid official Cell Ontology release metadata.", call. = FALSE)
  }
  release <- .validate_cl_release(sub("^v", "", tag))
  for (asset in metadata$assets) {
    if (!identical(asset$name, "cl.obo") || is.null(asset$digest)) next
    if (is.character(asset$digest) && length(asset$digest) == 1L &&
        !is.na(asset$digest) &&
        grepl("^sha256:[0-9A-Fa-f]{64}$", asset$digest)) {
      .release_digests[[release]] <- tolower(sub("^sha256:", "", asset$digest))
    }
  }
  release
}

.latest_cl_release <- function() {
  base <- "https://api.github.com/repos/obophenotype/cell-ontology/releases/latest"
  timeout <- .validate_cl_download_timeout(
    getOption("CellOnTools.metadata_timeout", 15), "CellOnTools.metadata_timeout"
  )
  fetch <- function(url, head = FALSE) {
    handle <- curl::new_handle(timeout = ceiling(timeout), failonerror = TRUE,
                              useragent = "CellOnTools", nobody = head)
    curl::curl_fetch_memory(url, handle = handle)
  }
  # Follow the official latest-release redirect when the API is rate limited.
  response <- tryCatch(fetch(base), error = function(e) {
    page <- fetch("https://github.com/obophenotype/cell-ontology/releases/latest",
                  head = TRUE)
    if (!grepl("^https://github.com/obophenotype/cell-ontology/releases/tag/v?[0-9-]+$",
               page$url)) stop(e)
    list(tag = basename(page$url))
  })
  if (!is.null(response$tag)) {
    return(.parse_cl_release(list(tag_name = response$tag)))
  }
  json <- rawToChar(response$content)
  Encoding(json) <- "UTF-8"
  .parse_cl_release(jsonlite::fromJSON(json, simplifyVector = FALSE))
}

# Never claim a cached date is current if remote discovery failed.
.resolve_cl_release <- function(release, allow_cache = FALSE) {
  release <- .validate_cl_release(release)
  if (release != "latest") return(release)
  tryCatch(.latest_cl_release(), error = function(e) {
    if (allow_cache) {
      paths <- sort(list.files(.cl_cache_dir(), full.names = TRUE,
                               pattern = "^cl-[0-9]{4}-[0-9]{2}-[0-9]{2}\\.obo$"),
                    decreasing = TRUE)
      for (path in paths) {
        date <- .normalise_cl_release(basename(path))
        if (is.na(date)) next
        valid <- tryCatch(.validate_cl_obo_file(path, date, .cl_release_md5(date)),
                          error = function(err) FALSE)
        if (isTRUE(valid)) {
          warning("Cannot check latest CL release. Using cached ", date, " (",
                  conditionMessage(e), ").", call. = FALSE)
          return(date)
        }
      }
    }
    stop("Cannot determine the latest official CL release: ", conditionMessage(e),
         ". Supply a dated release or a local OBO file.", call. = FALSE)
  })
}
