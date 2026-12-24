.drift_ontology <- function() {
  cl <- test_cl_data()
  attr(cl, "ontology_release") <- "2026-11-13"
  cl$obsolete <- stats::setNames(c(FALSE, TRUE, TRUE, FALSE), cl$id)
  cl$replaced_by <- list("CL:0000001" = "CL:0000002",
                         "CL:0000002" = "CL:0000003")
  cl$synonym <- list("CL:0000003" = c('"T lymphocyte" EXACT []',
                                      '"immune" BROAD []'))
  cl
}

test_that("stable release resolution separates date, metadata and marker provenance", {
  testthat::local_mocked_bindings(
    .release_digests = new.env(parent = emptyenv()),
    .latest_cl_release = function() "2026-11-13",
    .ols_cl_version = function() "2026-06-08",
    .package = "CellOnTools"
  )
  parse <- CellOnTools:::.parse_cl_release
  expect_error(parse(list(tag_name = "v2026-02-29")), "valid")
  expect_error(parse(list(tag_name = "v2026-04-01", draft = TRUE)), "Invalid")
  expect_error(parse(list(tag_name = "v2026-04-01", prerelease = TRUE)), "Invalid")
  expect_error(parse(list(tag_name = "main")), "Invalid")
  digest <- strrep("a", 64L)
  asset <- list(name = "cl.obo", digest = paste0("sha256:", digest))
  expect_identical(parse(list(tag_name = "v2026-04-01", assets = list(asset))),
                   "2026-04-01")
  expect_identical(CellOnTools:::.release_digests[["2026-04-01"]], digest)
  tmp <- tempfile(fileext = ".obo")
  on.exit(unlink(tmp), add = TRUE)
  writeLines(c("format-version: 1.2", "data-version: releases/2026-04-01",
               "ontology: cl", "", "[Term]", "id: CL:0000000", "name: cell"), tmp)
  expect_error(CellOnTools:::.validate_cl_obo_file(tmp, "2026-04-01"), "SHA-256")
  expect_error(CLdownload(tmp, url = "https://example.org", release = "latest"),
               "only one")
  expect_error(CLdownload(tmp, release = "2026-02-30"), "valid")
  v <- CLversion(.drift_ontology())
  expect_identical(v$package_version, as.character(utils::packageVersion("CellOnTools")))
  expect_identical(v$latest_release, v$ontology_release)
  expect_identical(v$marker_release, "2026-06-08")
  expect_false(v$versions_match)
  expect_true(is.na(CLversion(online = FALSE)$versions_match))
})

test_that("discovery failure only falls back to validated dated cache with warning", {
  d <- tempfile()
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  testthat::local_mocked_bindings(
    .cl_cache_dir = function() d,
    .latest_cl_release = function() stop("offline"),
    .ols_cl_version = function() stop("no service"),
    .package = "CellOnTools"
  )
  resolve <- CellOnTools:::.resolve_cl_release
  expect_error(resolve("latest", TRUE), "offline")
  expect_identical(resolve("2026-06-08"), "2026-06-08")
  writeLines("truncated", file.path(d, "cl-2026-09-01.obo"))
  writeLines(c("format-version: 1.2", "data-version: releases/2026-04-01",
               "ontology: cl", "", "[Term]", "id: CL:0000000", "name: cell"),
             file.path(d, "cl-2026-04-01.obo"))
  expect_warning(date <- resolve("latest", TRUE), "Using cached 2026-04-01")
  expect_identical(date, "2026-04-01")
  expect_error(resolve("latest"), "offline")
  expect_named(CLversion()$lookup_errors, c("latest", "ols"))
  expect_length(CLversion(online = FALSE)$lookup_errors, 0L)
})

test_that("different OLS dates preserve candidates and validate before truncation", {
  cl <- .drift_ontology()
  testthat::local_mocked_bindings(
    CLload = function(...) cl,
    .ols_cl_version = function() "2026-06-08",
    .map_ols_search = function(term, rows) {
      data.frame(label = c("acinar", "old term", "T cell", "old cell"),
                 obo_id = c("CL:9999999", cl$id[c(2, 4, 1)]))
    },
    .package = "CellOnTools"
  )
  expect_warning(out <- CLmap("acinar", max_results = 10, verbose = FALSE),
                 "differs from target")
  expect_equal(out$cl_id, cl$id[c(4, 1)])
  expect_identical(out$rank, 1:2)
  expect_identical(out$validation_status, c("replaced", "renamed"))
  expect_equal(out$original_id, cl$id[c(2, 1)])
  expect_identical(out$cl_label, c("T cell", "cell"))
  expect_true(all(out$ols_release == "2026-06-08"))
  expect_true(all(out$ontology_release == "2026-11-13"))
  expect_identical(attr(out, "candidate_audit")$validation_status,
                   c("unavailable", "replaced", "active", "renamed"))
  expect_warning(sel <- suppressMessages(CLmapInteractive("acinar", auto_accept = TRUE)),
                 "differs from target")
  expect_identical(sel$original_id, cl$id[2])
  expect_identical(sel$cl_id, cl$id[4])
  expect_identical(sel$validation_status, "replaced")
  expect_warning(ids <- CLmap("acinar", "id", verbose = FALSE), "differs")
  expect_identical(ids[[1]], cl$id[4])
  expect_identical(attr(ids, "ontology_release"), "2026-11-13")
})

test_that("ambiguous, cyclic and obsolete terms cannot be auto-accepted", {
  cl <- .drift_ontology()
  testthat::local_mocked_bindings(
    .ols_cl_version = function() "2026-11-13",
    .map_ols_search = function(term, rows) data.frame(label = term, obo_id = cl$id[2]),
    .package = "CellOnTools"
  )
  for (targets in list(cl$id[c(1, 4)], cl$id[2], character(), "CL:9999999")) {
    cl$replaced_by[[cl$id[2]]] <- targets
    out <- CLmap("test", clData = cl, source = "ols", verbose = FALSE)
    expect_true(is.na(out$cl_id))
    expect_true(out$match_status %in% c("review_required", "obsolete", "unavailable"))
    expect_equal(attr(out, "candidate_audit")$original_id, cl$id[2])
  }
})

test_that("local mode and automatic fallback work without OLS", {
  cl <- .drift_ontology()
  testthat::local_mocked_bindings(
    .ols_cl_version = function() stop("offline"),
    .package = "CellOnTools"
  )
  expect_error(CLmap("cell", source = "local", verbose = FALSE), "clData")
  expect_error(CLmap("cell", clData = cl, source = "ols", verbose = FALSE), "offline")
  expect_warning(out <- CLmap("T lymphocyte", clData = cl, verbose = FALSE),
                 "Using local")
  expect_identical(out$mapping_source, "local")
  expect_identical(out$cl_id, cl$id[4])
  local <- CLmap(c("T_cells", "T lymphocyte", "immune", "unknown", ""),
                 clData = cl, source = "local", verbose = FALSE)
  expect_equal(local$cl_id[1:2], rep(cl$id[4], 2))
  expect_equal(local$match_status[4:5], c("no_match", "invalid_input"))
  expect_true(all(is.na(local$ols_release)))
  expect_equal(CLmap("T cell", "label", clData = test_cl_data(), source = "local",
                     verbose = FALSE)[[1]], "T cell")
})

test_that("OLS query failures trigger local search, preserving strict OLS mode", {
  testthat::local_mocked_bindings(
    .ols_cl_version = function() "2026-11-13",
    .map_ols_search = function(...) stop("timeout"),
    .package = "CellOnTools"
  )
  cl <- .drift_ontology()
  expect_warning(out <- CLmap("T cell", clData = cl, verbose = FALSE), "timeout")
  expect_identical(out$mapping_source, "local")
  expect_identical(out$cl_id, cl$id[4])
  strict <- CLmap("T cell", clData = cl, source = "ols", verbose = FALSE)
  expect_identical(strict$match_status, "api_error")
  expect_true(is.na(strict$cl_id))
})

test_that("marker migration preserves source metadata and documents unresolved rows", {
  cl <- .drift_ontology()
  db <- data.frame(CL_ID = c(cl$id[2], cl$id[2], cl$id[1], "CL:9999999"),
                   CL_label = c("old", "old", "base", "missing"))
  testthat::local_mocked_bindings(
    .load_marker_data = function(species) db,
    .package = "CellOnTools"
  )
  expect_error(CLmarkers(clData = cl), "1 unresolved marker")
  expect_warning(x <- CLmarkers(clData = cl, unresolved = "drop"), "Dropping")
  expect_equal(x$CL_ID, cl$id[c(4, 4, 1)])
  expect_equal(x$CL_label, c("T cell", "T cell", "cell"))
  expect_identical(attr(x, "marker_release"), "2026-06-08")
  expect_identical(attr(x, "ontology_release"), "2026-11-13")
  expect_equal(attr(x, "term_audit")$n_rows, c(2, 1, 1))
  expect_identical(CLmarkers(), db)
  expect_error(CLmarkers(clData = "invalid"), "ontology_index")
})

test_that("local partial search respects word starts and exact synonym scope", {
  cl <- test_cl_data()
  cl$name[1] <- "cranial neural crest cell"
  cl$synonym <- list("CL:0000003" = c('"Gamma" BROAD []', '"T lymphocyte" EXACT []'))
  out <- CLmap(c("T cell", "Gamma", "T lymphocyte"), clData = cl, source = "local",
               max_results = 5L, verbose = FALSE)
  expect_identical(out$cl_id, c(cl$id[4], NA_character_, cl$id[4]))
  expect_identical(out$match_status, c("matched", "no_match", "matched"))
})

test_that("manual local re-search validates against the same object and records the new hits", {
  cl <- test_cl_data()
  testthat::local_mocked_bindings(
    .map_is_interactive = function() TRUE,
    .read_map_selection_no_candidates = function() list(action = "new_search", choice = "T cell"),
    .read_map_selection = function(...) list(action = "select", choice = 1L),
    .package = "CellOnTools"
  )
  capture.output(r <- suppressMessages(CLmapInteractive(c("foo", "FOO"), clData = cl,
                                                          source = "local")))
  expect_identical(r$query_original, c("foo", "FOO"))
  expect_identical(r$query_actual, rep("t cell", 2))
  expect_identical(r$cl_id, rep(cl$id[4], 2))
  expect_identical(r$selection_mode, rep("manual", 2))
  expect_identical(attr(r, "candidate_audit")$query_actual, "t cell")
})

test_that("explicit target checks the local header and keeps both file hashes", {
  skip_if_not_installed("ontologyIndex")
  file <- tempfile(fileext = ".obo")
  on.exit(unlink(file), add = TRUE)
  writeLines(c("format-version: 1.2", "data-version: releases/2026-04-02",
               "ontology: cl", "", "[Term]", "id: CL:0000000", "name: cell"), file)
  expect_error(CLload(local_obo = file, prefer_local = TRUE, release = "2026-04-01",
                      verbose = FALSE), "release mismatch")
  cl <- CLload(local_obo = file, prefer_local = TRUE, verbose = FALSE)
  v <- CLversion(cl, online = FALSE)
  expect_identical(v$ontology_release, "2026-04-02")
  expect_identical(v$ontology_sha256, digest::digest(file = file, algo = "sha256"))
  expect_identical(v$ontology_md5, unname(tools::md5sum(file)))
})
