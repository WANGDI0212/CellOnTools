#' Map Cell Type Names to Cell Ontology Terms
#'
#' @description
#' Maps free-text cell type names to Cell Ontology terms via local search or the OLS
#' (Ontology Lookup Service) API. Equivalent spellings share a search unless
#' the target contains distinct terms with the same normalised spelling.
#' Trailing marker signs such as \code{CD4-} and \code{CD4+} are preserved.
#' Candidates are checked against a single target ontology. A difference
#' between the OLS and target dates triggers a warning. Only active IDs or
#' unambiguous active replacements are returned, using the target labels.
#' Inspect \code{attr(result, "candidate_audit")} for original candidates,
#' replacement options and validation outcomes, including rejected IDs.
#'
#' @section Local reranking:
#' Target labels and EXACT synonyms are checked before accepting a match.
#' A literal label takes priority over a literal synonym, followed by
#' normalised spellings. If equally strong spellings identify multiple active
#' terms, the result is \code{review_required} with a missing ID. Inspect
#' \code{candidate_audit} or use \code{CLmapInteractive()} for manual selection.
#' Without an exact match, signed markers must agree with the target label.
#' Remaining OLS candidates are reranked using the following priority order:
#' \enumerate{
#'   \item Exact label match (case-insensitive).
#'   \item Normalised exact match (after separator/case normalisation).
#'   \item Label starts with the query.
#'   \item Label contains the query as a substring.
#'   \item Original OLS rank.
#' }
#'
#' @param query Character vector of cell type names or descriptions.
#' @param returnType Type of result to return:
#'   \itemize{
#'     \item \code{"all"} (default): data frame with full information.
#'     \item \code{"id"}: named character vector of CL IDs.
#'     \item \code{"label"}: named character vector of CL labels.
#'   }
#'   When \code{max_results > 1}, only \code{"all"} is supported.
#' @param max_results Maximum number of candidate matches per query (default:
#'   \code{1}).  If \code{> 1}, \code{returnType} must be \code{"all"}.
#' @param verbose Logical; if \code{TRUE} (default), print progress and summary.
#'
#' @param clData Target ontology. If omitted, \code{CLload()} resolves the
#'   latest stable release once for the batch. An explicit object fixes the
#'   target across calls. Invalid-only batches skip all network requests.
#' @param source Candidate source. The default \code{"auto"} tries OLS
#'   and falls back to local search on service failure or no usable hits.
#'   \code{"ols"} requires a verifiable OLS version and never falls back.
#'   \code{"local"} requires \code{clData} and searches normalised labels
#'   from word starts and matches exact OBO synonyms without network access.
#'
#' @return Depends on \code{returnType} and \code{max_results}:
#'   \itemize{
#'     \item \code{"all"}: data frame with columns \code{query_original},
#'       \code{query_display}, \code{query_actual}, \code{cl_label},
#'       \code{cl_id}, \code{match_status}, \code{error_message},
#'       \code{ontology_release}, and
#'       (when \code{max_results > 1}) \code{rank}.
#'     \item \code{"id"} / \code{"label"}: named character vector.
#'   }
#'   Returns \code{NA} for unmatched, errored, or invalid queries.
#'   Input order and duplicates are preserved.
#'
#'   Data frames also record \code{mapping_source}, \code{ols_release},
#'   \code{original_id}, \code{original_label} and \code{validation_status}.
#'   The audit records active, renamed, replaced, unavailable, obsolete or
#'   review_required terms. Ambiguous replacements and cycles require review.
#'   Check the biological meaning of a suggestion before accepting it.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # Map one cell type name and return the full result table
#' t_cell <- CLmap("T cell")
#' t_cell
#'
#' # Return only the best-matching CL ID for each query
#' cell_ids <- CLmap(
#'   c("T cell", "B cell", "classical monocyte"),
#'   returnType = "id",
#'   verbose = FALSE
#' )
#' cell_ids
#'
#' # Inspect multiple ranked candidates per query
#' candidates <- CLmap(
#'   c("helper T cell", "macrophage"),
#'   max_results = 5,
#'   verbose = FALSE
#' )
#' candidates
#'
#' # Duplicate queries are searched once and mapped back to all inputs
#' duplicate_example <- CLmap(
#'   c("T cells", "T cell", "B cells", NA, ""),
#'   returnType = "all",
#'   verbose = TRUE
#' )
#' duplicate_example
#'
#' # Return labels instead of IDs
#' cell_labels <- CLmap(
#'   c("CD8 positive T cell", "plasma cell"),
#'   returnType = "label",
#'   verbose = FALSE
#' )
#' cell_labels
#' }
CLmap <- function(query,
                  returnType  = c("all", "id", "label"),
                  max_results = 1L,
                  verbose     = TRUE,
                  clData      = NULL,
                  source      = c("auto", "ols", "local")) {

  .empty_row <- function(q_orig, q_display, q_actual, status, error = NA_character_,
                         rank = 1L, mapping_source = NA_character_) {
    data.frame(query_original = q_orig, query_display = q_display,
               query_actual = q_actual, cl_label = NA_character_,
               cl_id = NA_character_, match_status = status,
               error_message = error, rank = as.integer(rank),
               ontology_release = session$release,
               ols_release = session$ols,
               mapping_source = mapping_source,
               original_id = NA_character_,
               original_label = NA_character_,
               validation_status = NA_character_,
               stringsAsFactors = FALSE)
  }

  # ========================================================================
  # Argument validation
  # ========================================================================

  returnType <- match.arg(returnType)

  if (missing(query) || is.null(query) || length(query) == 0L) {
    stop("`query` must be a non-empty character vector.", call. = FALSE)
  }
  prepared <- .map_prepare_queries(query)
  query_original_all <- prepared$original
  n_input <- length(query_original_all)

  max_results <- .validate_integer_scalar(
    max_results,
    "max_results",
    minimum = 1L
  )

  if (max_results > 1L && returnType != "all") {
    stop("When max_results > 1, returnType must be 'all'.", call. = FALSE)
  }
  verbose <- .validate_logical_scalar(verbose, "verbose")

  # ========================================================================
  # Identify valid queries and normalise
  # ========================================================================

  valid_idx <- prepared$valid
  n_valid   <- sum(valid_idx)

  if (verbose) {
    message("Processing ", n_input, " input quer",
            ifelse(n_input == 1L, "y", "ies"), "...")
    if (any(!valid_idx))
      message("  Note: ", sum(!valid_idx), " invalid quer",
              ifelse(sum(!valid_idx) == 1L, "y", "ies"),
              " will return invalid_input")
  }

  query_display_all <- prepared$display
  query_actual_all  <- prepared$normalized

  session <- .map_session(clData, match.arg(source), n_valid, verbose)

  # ========================================================================
  # Deduplicate for efficient searching
  # ========================================================================

  keys <- session$keys(prepared)
  unique_keys <- unique(keys[valid_idx])
  n_unique <- length(unique_keys)

  rep_idx     <- match(unique_keys, keys)
  rep_display <- query_display_all[rep_idx]

  if (verbose) {
    message("Deduplicated to ", n_unique, " unique normalised quer",
            ifelse(n_unique == 1L, "y", "ies"), " for searching")
    message("\nSearching Cell Ontology...")
  }

  # ========================================================================
  # Search
  # ========================================================================

  search_results <- vector("list", n_unique)

  for (i in seq_along(unique_keys)) {
    q_actual  <- query_actual_all[rep_idx[i]]
    q_display <- unname(rep_display[i])
    if (verbose) message("  [", i, "/", n_unique, "] Searching: ", q_actual)
    search_results[[i]] <- session$search(
      q_display,
      max_results,
      verbose = verbose
    )
  }

  # ========================================================================
  # Map results back to original queries
  # ========================================================================

  if (verbose) message("\nMapping results back to original queries...")

  results_list <- lapply(seq_len(n_input), function(i) {
    q_orig    <- query_original_all[i]
    q_display <- query_display_all[i]
    q_actual  <- query_actual_all[i]

    if (!valid_idx[i]) {
      return(.empty_row(q_orig, q_display, NA_character_, "invalid_input"))
    }

    sr <- search_results[[match(keys[i], unique_keys)]]
    if (is.null(sr)) {
      return(.empty_row(q_orig, q_display, q_actual, "api_error",
                        "Internal error: missing cached result."))
    }

    if (identical(sr$status, "matched") && nrow(sr$candidates) > 0L) {
      return(do.call(rbind, lapply(seq_len(nrow(sr$candidates)), function(j) {
        data.frame(query_original = q_orig, query_display = q_display,
                   query_actual = q_actual, cl_label = sr$candidates$cl_label[j],
                   cl_id = sr$candidates$cl_id[j], match_status = "matched",
                   error_message = NA_character_,
                   rank = as.integer(sr$candidates$rank[j]),
                   ontology_release = session$release,
                   ols_release = session$ols,
                   mapping_source = sr$mapping_source,
                   original_id = sr$candidates$original_id[j],
                   original_label = sr$candidates$original_label[j],
                   validation_status = sr$candidates$validation_status[j],
                   stringsAsFactors = FALSE)
      })))
    }

    .empty_row(q_orig, q_display, q_actual, sr$status, sr$error_message,
               mapping_source = sr$mapping_source)
  })

  df <- do.call(rbind, results_list)
  rownames(df) <- NULL

  # ========================================================================
  # Summary
  # ========================================================================

  if (verbose) {
    df_r1       <- df[df$rank == 1L, , drop = FALSE]
    n_matched   <- sum(df_r1$match_status == "matched")
    n_no_match  <- sum(df_r1$match_status == "no_match")
    n_api_error <- sum(df_r1$match_status == "api_error")
    n_invalid   <- sum(df_r1$match_status == "invalid_input")
    match_rate  <- if (n_valid > 0L) n_matched / n_valid * 100 else 0

    message("\n", strrep("=", 68))
    message("Mapping Summary")
    message(strrep("=", 68))
    message("Total input queries:        ", n_input)
    message("Valid queries:              ", n_valid)
    message("Unique searches performed:  ", n_unique)
    message("Matched:                    ", n_matched,
            " (", sprintf("%.1f%%", match_rate), " of valid)")
    message("No match:                   ", n_no_match)
    message("Rejected by validation:     ", sum(df_r1$match_status %in%
              c("obsolete", "review_required", "unavailable")))
    message("API error:                  ", n_api_error)
    message("Invalid input:              ", n_invalid)
    if (max_results > 1L) {
      message("Total candidates returned:  ",
              sum(df$match_status == "matched" & !is.na(df$cl_id)))
    }
    if (n_valid > 0L && n_unique < n_valid) {
      message("\nNote: ", n_valid - n_unique, " duplicate quer",
              ifelse(n_valid - n_unique == 1L, "y was", "ies were"),
              " searched once and mapped to all occurrences.")
    }
    message(strrep("=", 68), "\n")
  }

  # ========================================================================
  # Return
  # ========================================================================

  if (max_results == 1L) {
    df$rank <- NULL
    if (returnType == "id") {
      out <- stats::setNames(df$cl_id, df$query_original)
      return(session$finish(out))
    }
    if (returnType == "label") {
      out <- stats::setNames(df$cl_label, df$query_original)
      return(session$finish(out))
    }
  }

  session$finish(df)
}
