# Prepare the local index once per batch, only when requested.
.map_local_index <- function(clData) {
  ids <- grep("^CL:[0-9]+$", clData$id, value = TRUE)
  labels <- unname(clData$name[ids])
  synonyms <- clData$synonym[ids]
  if (is.null(synonyms)) synonyms <- vector("list", length(ids))
  aliases <- unlist(synonyms, use.names = FALSE)
  exact <- grep('^"[^"]+"[[:space:]]+EXACT\\b', aliases)
  normalized <- .map_normalize_query(labels)
  # Literal first-token matches avoid finding "T cell" in "crest cell".
  list(ids = ids, labels = labels, normalized = normalized,
       tokens = paste0(" ", gsub("[[:punct:]]+", " ", normalized)),
       alias_id = rep(ids, lengths(synonyms))[exact],
       alias = .map_normalize_query(sub('^"([^"]+)".*', '\\1', aliases[exact])))
}

.map_local_search <- function(query, index) {
  key <- .map_normalize_query(query)
  hits <- integer()
  if (!is.na(key) && nzchar(key)) {
    token <- gsub("[[:punct:]]+", " ", key)
    partial <- if (nzchar(trimws(token)) && identical(token, key)) {
      grep(paste0(" ", key), index$tokens, fixed = TRUE)
    } else {
      grep(key, index$normalized, fixed = TRUE)
    }
    hits <- unique(c(which(index$normalized == key),
                     match(index$alias_id[index$alias == key], index$ids),
                     partial))
    hits <- hits[!is.na(hits)]
  }
  df <- .map_empty_candidates()
  if (length(hits)) {
    df <- data.frame(query_display = query, query_actual = key,
                     cl_label = index$labels[hits], cl_id = index$ids[hits],
                     rank = seq_along(hits), stringsAsFactors = FALSE)
  }
  list(query_display = query, query_actual = key,
       status = if (length(hits)) "matched" else "no_match",
       error_message = NA_character_, candidates = df)
}

# Share the target, source policy and audit across batch and interactive calls,
# including any additional queries entered during manual review.
.map_session <- function(clData, source, n_valid, verbose = TRUE) {
  if (!is.null(clData)) .validate_cldata(clData)
  if (n_valid && is.null(clData)) {
    if (source == "local") stop("Local mapping requires clData.", call. = FALSE)
    if (verbose) message("Resolving and loading the target Cell Ontology...")
    clData <- CLload(verbose = verbose)
  }
  release <- .cl_ontology_release(clData)
  ols <- NA_character_
  if (n_valid && source != "local") {
    ols <- tryCatch({
      date <- .normalise_cl_release(.ols_cl_version())
      if (is.na(date)) stop("Unknown release date.")
      date
    }, error = function(e) {
      msg <- paste("Could not verify OLS release.", conditionMessage(e))
      if (source == "ols") stop(msg, call. = FALSE)
      warning(msg, " Using local search.", call. = FALSE)
      NA_character_
    })
    if (!is.na(ols) && !is.na(release) && ols != release) {
      warning("OLS release ", ols, " differs from target ", release,
              ". Validating each candidate against the target.", call. = FALSE)
    }
  }

  audit <- list()
  index <- NULL
  validate <- function(info, origin, limit) {
    info$mapping_source <- origin
    raw <- info$candidates
    if (!nrow(raw)) return(info)
    checked <- .resolve_cl_terms(raw$cl_id, raw$cl_label, clData)
    rows <- data.frame(query_display = info$query_display,
                       query_actual = info$query_actual,
                       mapping_source = origin, ols_release = ols,
                       ontology_release = release, rank = raw$rank, checked,
                       stringsAsFactors = FALSE)
    audit[[length(audit) + 1L]] <<- rows
    valid <- rows[!is.na(rows$cl_id), , drop = FALSE]
    if (!nrow(valid)) {
      reasons <- unique(rows$validation_status)
      info$status <- if (length(reasons) == 1L) reasons else "review_required"
      info$error_message <- "No active candidate. Inspect candidate_audit."
    } else {
      if (origin == "ols") valid <- .map_rerank_candidates(valid, info$query_actual)
      valid <- head(valid[!duplicated(valid$cl_id), , drop = FALSE], limit)
      valid$rank <- seq_len(nrow(valid))
    }
    info$candidates <- valid
    info
  }
  search <- function(query, limit, verbose = FALSE) {
    remote <- NULL
    if (!is.na(ols)) {
      raw <- .map_search_candidates(query, max(20L, limit),
                                    verbose = verbose && source == "ols")
      remote <- validate(raw, "ols", limit)
      if (source == "ols" || nrow(remote$candidates)) return(remote)
      if (remote$status == "api_error") {
        warning("OLS search failed. Using local search. ", remote$error_message,
                call. = FALSE)
      }
    }
    if (is.null(index)) index <<- .map_local_index(clData)
    local <- validate(.map_local_search(query, index), "local", limit)
    if (!is.null(remote) && local$status == "no_match" &&
        remote$status != "no_match") return(remote)
    local
  }
  finish <- function(out) {
    attr(out, "ontology_release") <- release
    attr(out, "ols_release") <- ols
    attr(out, "ontology_sha256") <- attr(clData, "ontology_sha256", exact = TRUE)
    attr(out, "candidate_audit") <- if (length(audit)) do.call(rbind, audit) else data.frame()
    out
  }
  list(release = release, ols = ols, search = search, finish = finish)
}
