# Every destination and every simulated foreign file lives in a test-only
# directory. No test needs a network connection or the user's ontology cache.
test_that("a directory is refused before discovery and before cached downloads", {
  dest <- tempfile("cl-folder-")
  dir.create(dest)
  on.exit(unlink(dest, recursive = TRUE, expand = FALSE), add = TRUE)
  note <- file.path(dest, "notes.txt")
  writeLines("keep", note)
  testthat::local_mocked_bindings(
    .latest_cl_release = function() stop("unexpected discovery"),
    .download_obo_file = function(...) stop("unexpected download"),
    .package = "CellOnTools"
  )

  expect_error(CLdownload(dest, overwrite = TRUE), "directory")
  expect_error(CLdownload(dest, url = "https://example.invalid/cl.obo"), "directory")
  expect_error(
    CellOnTools:::.download_cl_obo_locked(dest, "https://example.invalid/cl.obo", TRUE),
    "directory"
  )
  expect_identical(readLines(note), "keep")
  expect_false(file.exists(paste0(dest, ".lock")))
})

test_that("a directory appearing during download is never moved aside", {
  folder <- tempfile("cl-commit-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE, expand = FALSE), add = TRUE)
  dest <- file.path(folder, "ontology")
  note <- file.path(dest, "notes.txt")
  testthat::local_mocked_bindings(
    .download_obo_file = function(args) {
      dir.create(dest)
      writeLines("keep", note)
      writeLines(c("format-version: 1.2", "ontology: cl", "",
                   "[Term]", "id: CL:0000000", "name: cell"), args$destfile)
      0L
    },
    .package = "CellOnTools"
  )

  expect_error(suppressMessages(CLdownload(
    dest, url = "https://example.invalid/cl.obo", overwrite = TRUE
  )), "directory")
  expect_true(dir.exists(dest))
  expect_identical(readLines(note), "keep")
  expect_identical(list.files(folder, all.files = TRUE, no.. = TRUE), "ontology")
})

test_that("stale lock paths are preserved regardless of their contents", {
  folder <- tempfile("cl-stale-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE, expand = FALSE), add = TRUE)
  acquire <- CellOnTools:::.acquire_cl_file_lock
  dest <- file.path(folder, "cl.obo")
  sibling <- paste0(dest, ".lock")
  dir.create(sibling)
  note <- file.path(sibling, "other.txt")
  writeLines("keep", note)
  Sys.setFileTime(sibling, Sys.time() - 7200)
  expect_error(acquire(dest, timeout = 0.1), "Stale download lock")
  expect_identical(readLines(note), "keep")
  expect_false(file.exists(file.path(sibling, "owner")))

  other <- file.path(folder, "other.obo")
  regular <- paste0(other, ".lock")
  writeLines("unrelated", regular)
  Sys.setFileTime(regular, Sys.time() - 7200)
  expect_error(acquire(other, timeout = 0.1), "occupied by a file")
  expect_identical(readLines(regular), "unrelated")
})

test_that("writers cannot steal an active lock or release a successor's lock", {
  folder <- tempfile("cl-owner-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE, expand = FALSE), add = TRUE)
  dest <- file.path(folder, "cl.obo")
  acquire <- CellOnTools:::.acquire_cl_file_lock
  release <- CellOnTools:::.release_cl_file_lock
  first <- acquire(dest, timeout = 1)
  marker <- file.path(first, "owner")
  token <- readLines(marker)
  expect_error(acquire(dest, timeout = 0.02), "Timed out")
  Sys.setFileTime(first, Sys.time() - 7200)
  expect_error(acquire(dest, timeout = 0.1), "Stale download lock")
  expect_identical(readLines(marker), token)
  release(first)

  second <- acquire(dest, timeout = 1)
  next_token <- readLines(marker)
  expect_false(identical(next_token, token))
  expect_warning(release(first), "lock changed")
  release(paste0(dest, ".lock"))
  expect_identical(readLines(marker), next_token)
  release(second)
  expect_false(dir.exists(second))
})

test_that("release leaves unexpected entries in place and treats paths literally", {
  folder <- tempfile("cl-literal-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE, expand = FALSE), add = TRUE)
  dest <- file.path(folder, "cl[1].obo")
  unrelated <- file.path(folder, "cl1.obo.lock")
  dir.create(unrelated)
  writeLines("keep", file.path(unrelated, "notes.txt"))
  lock <- CellOnTools:::.acquire_cl_file_lock(dest, timeout = 1)
  extra <- file.path(lock, ".extra")
  writeLines("unexpected", extra)
  expect_warning(CellOnTools:::.release_cl_file_lock(lock), "lock changed")
  expect_identical(readLines(extra), "unexpected")

  expect_true(file.remove(extra))
  CellOnTools:::.release_cl_file_lock(lock)
  expect_false(dir.exists(lock))
  expect_identical(readLines(file.path(unrelated, "notes.txt")), "keep")
  expect_identical(list.files(folder, all.files = TRUE, no.. = TRUE), "cl1.obo.lock")
})
