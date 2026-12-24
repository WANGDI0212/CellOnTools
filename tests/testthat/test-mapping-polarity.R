# A small fixture with the same EXACT spellings as CL release 2026-11-13.
.polarity_ontology <- function() {
  cl <- test_cl_data()
  cl$name[2:4] <- c("MHC-II-negative classical monocyte",
                    "MHC-II-positive classical monocyte", "CD4-positive T cell")
  cl$synonym <- stats::setNames(
    list('"Mo.6C+II-" EXACT []', '"Mo.6c+II" EXACT []', '"CD4+" EXACT []'),
    cl$id[2:4]
  )
  attr(cl, "ontology_release") <- "2026-11-13"
  cl
}

test_that("marker signs survive canonicalisation and ordinary separators still work", {
  norm <- CellOnTools:::.map_normalize_query
  expect_identical(
    norm(c("CD4-", "CD4\u2212", "CD4", "CD4+", "CD4- T-cells", "CD4-/CD8+",
           "Mo.6C+II-", "T_cells", "t-cell", "---")),
    c("cd4-", "cd4-", "cd4", "cd4+", "cd4- t cell", "cd4- cd8+",
      "mo.6c+ii-", "t cell", "t cell", "")
  )
  cl <- .polarity_ontology()
  z <- CLmap(c("CD4-", "CD4+", "CD4", "CD4\u2212"), clData = cl, source = "local", verbose = FALSE)
  expect_true(all(is.na(z$cl_id[c(1L, 4L)])))
  expect_identical(z$cl_id[2:3], rep(cl$id[4], 2L))
  expect_identical(z$match_status[c(1L, 4L)], rep("no_match", 2L))
})

test_that("opposite EXACT terms work alone and in either batch order", {
  cl <- .polarity_ontology()
  q <- c("Mo.6c+II", "Mo.6C+II-")
  ids <- cl$id[c(3L, 2L)]
  for (i in list(1L, 2L, 1:2, 2:1, c(2L, 1L, 2L))) {
    batch <- CLmap(q[i], clData = cl, source = "local", verbose = FALSE)
    console <- suppressMessages(CLmapInteractive(q[i], clData = cl, source = "local",
                                                auto_accept = TRUE))
    expect_identical(batch$cl_id, ids[i])
    expect_identical(console$cl_id, ids[i])
    expect_identical(console$query_actual, tolower(q[i]))
    expect_identical(attr(batch, "candidate_audit")$cl_id, unique(ids[i]))
  }
})

test_that("OLS cannot discard polarity through ranking or punctuation stripping", {
  cl <- .polarity_ontology()
  testthat::local_mocked_bindings(
    .ols_cl_version = function() "2026-11-13",
    .map_ols_search = function(term, rows) {
      ids <- if (startsWith(term, "Mo.")) cl$id[2:3] else cl$id[4]
      data.frame(label = unname(cl$name[ids]), obo_id = ids)
    },
    .package = "CellOnTools"
  )
  q <- c("Mo.6c+II", "Mo.6C+II-", "CD4-", "CD4+", "CD4-negative T cell")
  for (src in c("ols", "auto")) {
    batch <- CLmap(q, clData = cl, source = src, verbose = FALSE)
    console <- suppressMessages(CLmapInteractive(q, clData = cl, source = src, auto_accept = TRUE))
    expect_identical(batch$cl_id, c(cl$id[3:2], NA_character_, cl$id[4], NA_character_))
    expect_identical(console$cl_id, batch$cl_id)
    expect_identical(batch$match_status[c(3L, 5L)], rep("review_required", 2L))
    expect_identical(batch$query_actual, c("mo.6c+ii", "mo.6c+ii-", "cd4-", "cd4+", "cd4 negative t cell"))
  }
  # Ordinary unsigned requests can still receive a non-exact OLS candidate.
  simple <- CLmap("cell", clData = cl, source = "ols", verbose = FALSE)
  expect_identical(simple$cl_id, cl$id[4])
})

test_that("auto falls back to the target when OLS only supplies the opposite synonym", {
  cl <- .polarity_ontology()
  testthat::local_mocked_bindings(
    .ols_cl_version = function() "2026-11-13",
    .map_ols_search = function(term, rows) {
      data.frame(label = cl$name[2], obo_id = cl$id[2])
    },
    .package = "CellOnTools"
  )
  auto <- CLmap("Mo.6c+II", clData = cl, source = "auto", verbose = FALSE)
  expect_identical(auto$cl_id, cl$id[3])
  expect_identical(auto$mapping_source, "local")
  expect_identical(attr(auto, "candidate_audit")$mapping_source, c("ols", "local"))
  strict <- CLmap("Mo.6c+II", clData = cl, source = "ols", verbose = FALSE)
  expect_true(is.na(strict$cl_id))
  expect_identical(strict$match_status, "review_required")
})

test_that("literal targets take precedence over weaker normalised collisions", {
  cl <- .polarity_ontology()
  cl$synonym[[cl$id[2]]] <- '"type-A" EXACT []'
  cl$synonym[[cl$id[3]]] <- '"type A" EXACT []'
  q <- c("type A", "type-A", "type_A")
  for (i in list(1:3, 3:1)) {
    z <- CLmap(q[i], clData = cl, source = "local", verbose = FALSE)
    auto <- suppressMessages(CLmapInteractive(q[i], clData = cl, source = "local", auto_accept = TRUE))
    expect_identical(z$cl_id, c(cl$id[3:2], NA_character_)[i])
    expect_identical(auto$cl_id, z$cl_id)
    expect_identical(z$match_status[2], "matched")
    expect_identical(auto$selection_mode[match("type_A", q[i])], "review_required")
    expect_identical(auto$query_actual, rep("type a", 3L))
    audit <- attr(z, "candidate_audit")
    expect_true(all(audit$query_actual == "type a"))
    expect_setequal(audit$cl_id[audit$query_display == "type_A"], cl$id[2:3])
  }
})

test_that("shared EXACT synonyms need manual review unless replacements converge", {
  cl <- .polarity_ontology()
  cl$synonym[1:2] <- list('"shared-" EXACT []')
  pending <- CLmap("shared-", clData = cl, source = "local", verbose = FALSE)
  expect_identical(pending$match_status, "review_required")
  expect_true(is.na(pending$cl_id))
  expect_setequal(attr(pending, "candidate_audit")$cl_id, cl$id[2:3])
  testthat::local_mocked_bindings(
    .map_is_interactive = function() TRUE,
    .read_map_selection = function(...) list(action = "select", choice = 2L),
    .package = "CellOnTools"
  )
  capture.output(chosen <- suppressMessages(CLmapInteractive("shared-", clData = cl, source = "local")))
  expect_identical(chosen$cl_id, cl$id[3])
  expect_true(chosen$user_selected)
  cl$obsolete <- stats::setNames(c(FALSE, TRUE, FALSE, FALSE), cl$id)
  cl$replaced_by <- stats::setNames(list(cl$id[3]), cl$id[2])
  converged <- CLmap("shared-", clData = cl, source = "local", verbose = FALSE)
  expect_identical(converged$cl_id, cl$id[3])
  expect_identical(converged$match_status, "matched")
})
