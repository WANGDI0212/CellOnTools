# Use the same replacement rules for OLS candidates and marker terms.
# A missing ID, a cycle or an ambiguous replacement never yields an active ID.
.resolve_cl_terms <- function(ids, labels, clData) {
  .validate_cldata(clData)
  result <- data.frame(
    original_id = as.character(ids), original_label = as.character(labels),
    cl_id = rep(NA_character_, length(ids)),
    cl_label = rep(NA_character_, length(ids)),
    validation_status = rep("unavailable", length(ids)),
    replacement_options = rep(NA_character_, length(ids)),
    stringsAsFactors = FALSE
  )
  if (!length(ids)) return(result)
  active_ids <- clData$id
  for (i in seq_along(ids)) {
    id <- ids[i]
    seen <- character()
    repeat {
      if (is.na(id) || !grepl("^CL:[0-9]+$", id) || !id %in% active_ids) break
      if (id %in% seen) {
        result$validation_status[i] <- "review_required"
        break
      }
      if (!isTRUE(unname(clData$obsolete[id]))) {
        label <- unname(clData$name[id])
        if (is.na(label) || !nzchar(trimws(label))) break
        result$cl_id[i] <- id
        result$cl_label[i] <- label
        result$validation_status[i] <- if (length(seen)) {
          "replaced"
        } else if (is.na(labels[i]) || labels[i] != label) {
          "renamed"
        } else "active"
        break
      }
      targets <- unique(clData$replaced_by[[id]])
      targets <- targets[!is.na(targets) & nzchar(targets)]
      if (length(targets)) result$replacement_options[i] <- paste(targets, collapse = "|")
      if (length(targets) != 1L) {
        result$validation_status[i] <- if (length(targets)) "review_required" else "obsolete"
        break
      }
      seen <- c(seen, id)
      id <- targets[[1L]]
    }
  }
  result
}
