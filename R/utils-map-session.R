# Use the target's labels and EXACT synonyms for local and OLS evidence.
.map_local_index <- function(clData) {
  ids <- grep("^CL:[0-9]+$", clData$id, value = TRUE)
  labels <- unname(clData$name[ids])
  synonyms <- clData$synonym[ids]
  if (is.null(synonyms)) synonyms <- vector("list", length(ids))
  aliases <- unlist(synonyms, use.names = FALSE)
  exact <- grep('^"[^"]+"[[:space:]]+EXACT\\b', aliases)
  alias_id <- rep(ids, lengths(synonyms))[exact]
  alias <- sub('^"([^"]+)".*', '\\1', aliases[exact])
  normalized <- .map_normalize_query(labels)
  alias_key <- .map_normalize_query(alias)
  forms <- data.frame(id = c(ids, alias_id),
                      literal = tolower(c(labels, alias)),
                      key = c(normalized, alias_key),
                      label = c(rep(TRUE, length(ids)), rep(FALSE, length(alias))),
                      stringsAsFactors = FALSE)
  distinct <- unique(forms[c("id", "key")])
  # Literal first-token matches avoid finding "T cell" in "crest cell".
  list(ids = ids, labels = labels, normalized = normalized,
       tokens = paste0(" ", gsub("[[:punct:]]+", " ", normalized)),
       alias_id = alias_id, alias = alias_key, forms = forms,
       collisions = distinct$key[duplicated(distinct$key)])
}

# A literal preferred label outranks a literal synonym, then a loose spelling.
# Resolve before counting distinct targets so two aliases or old IDs ending
# at the same active term never create a false ambiguity.
.map_best_ids <- function(query, key, index, clData) {
  forms <- index$forms
  hits <- forms[which(forms$key == key), , drop = FALSE]
  if (!nrow(hits)) return(character())
  literal <- hits$literal == tolower(trimws(query))
  tier <- ifelse(literal, ifelse(hits$label, 1L, 2L), 3L)
  resolved <- .resolve_cl_terms(hits$id, hits$literal, clData)$cl_id
  active <- !is.na(resolved)
  if (!any(active)) return(character())
  unique(resolved[active & tier == min(tier[active])])
}

# An OLS search can ignore punctuation. Without a target label or exact
# synonym, require evidence for every signed marker in the target label.
.map_marker_evidence <- function(key, labels) {
  expand <- function(x) {
    x <- gsub("(?<=[[:alnum:]])-(?![[:alnum:]])", " negative", x, perl = TRUE)
    gsub("(?<=[[:alnum:]])\\+(?![[:alnum:]])", " positive", x, perl = TRUE)
  }
  text <- expand(key)
  markers <- regmatches(text, gregexpr("[[:alnum:]]+ (positive|negative)\\b", text))[[1L]]
  keep <- rep(TRUE, length(labels))
  if (!length(markers)) return(keep)
  labels <- expand(.map_normalize_query(labels))
  for (marker in markers) {
    keep <- keep & grepl(paste0("\\b", marker, "\\b"), labels)
  }
  keep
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
  index <- if (n_valid) .map_local_index(clData) else NULL
  # Split only keys that can refer to different terms. Ordinary spelling
  # variants (e.g. T_cells and t-cell) continue to share one search.
  keys <- function(prepared) {
    key <- prepared$normalized
    split <- prepared$valid & key %in% index$collisions
    key[split] <- paste0(key[split], "\r", tolower(trimws(prepared$original[split])))
    key
  }
  validate <- function(info, origin, limit, best) {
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
      if (length(best)) {
        primary <- valid$cl_id %in% best
        # Never substitute a different term for an exact signed spelling.
        # Ordinary unsigned queries can still use non-exact OLS candidates.
        signed <- grepl("[+-]|\\b(negative|positive)\\b", info$query_actual)
        collision <- info$query_actual %in% index$collisions
        if (signed || (collision && !any(primary))) {
          valid <- valid[primary, , drop = FALSE]
        } else {
          valid <- valid[order(!primary), , drop = FALSE]
        }
      } else {
        supported <- .map_marker_evidence(info$query_actual, valid$cl_label)
        valid <- valid[supported, , drop = FALSE]
      }
      if (!nrow(valid) || length(best) > 1L) {
        info$status <- "review_required"
        info$error_message <- if (!nrow(valid)) {
          "No candidate agrees with the target spelling or marker polarity. Inspect candidate_audit."
        } else {
          "Multiple active terms share this spelling. Inspect candidate_audit."
        }
      }
      valid <- head(valid[!duplicated(valid$cl_id), , drop = FALSE], limit)
      valid$rank <- seq_len(nrow(valid))
    }
    info$candidates <- valid
    info
  }
  search <- function(query, limit, verbose = FALSE) {
    best <- .map_best_ids(query, .map_normalize_query(query), index, clData)
    remote <- NULL
    if (!is.na(ols)) {
      raw <- .map_search_candidates(query, max(20L, limit),
                                    verbose = verbose && source == "ols")
      remote <- validate(raw, "ols", limit, best)
      if (source == "ols" || nrow(remote$candidates)) return(remote)
      if (remote$status == "api_error") {
        warning("OLS search failed. Using local search. ", remote$error_message,
                call. = FALSE)
      }
    }
    local <- validate(.map_local_search(query, index), "local", limit, best)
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
  list(release = release, ols = ols, keys = keys, search = search, finish = finish)
}
