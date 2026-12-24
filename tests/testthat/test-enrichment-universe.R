test_that("custom backgrounds are cleaned and restricted to annotated genes", {
  prepare <- CellOnTools:::.prepare_enrichment_universe
  genes <- list(A = c("915", "916", "unknown"), B = "915")
  annotated <- c("915", "916", "916", "925")
  bg <- c("915", "916", "unknown", "915", NA, "")
  expect_no_warning(out <- prepare(genes, bg, annotated))
  expect_identical(out$universe, c("915", "916"))
  expect_identical(out$genes, list(A = c("915", "916"), B = "915"))
  expect_identical(out$n_mapped, c(A = 2L, B = 1L))
  expect_identical(out$audit$input_universe, bg[1:3])
  expect_identical(out$audit$input_genes, genes)
  expect_length(out$audit$outside_universe, 0L)
  expect_identical(prepare(genes["B"], c(915, 916), annotated[1:2])$universe,
                   c("915", "916"))
})

test_that("default background preserves the cleaned inputs and counts mapped IDs", {
  genes <- list(A = c("CD3D", "unknown"), B = "CD14")
  expect_no_warning(out <- CellOnTools:::.prepare_enrichment_universe(
    genes, NULL, c("CD3D", "CD14", "CD3D")
  ))
  expect_identical(out$genes, genes)
  expect_identical(out$universe, c("CD3D", "CD14"))
  expect_identical(out$n_mapped, c(A = 1L, B = 1L))
  expect_null(out$audit)
})

test_that("one warning summarises distinct outside IDs across clusters", {
  genes <- list(A = c("CD3D", "CD8A"), B = c("CD8A", "CD14"))
  warnings <- capture_warnings(out <- CellOnTools:::.prepare_enrichment_universe(
    genes, "CD3D", c("CD3D", "CD8A", "CD14")
  ))
  expect_length(warnings, 1L)
  expect_match(warnings, "2 distinct.*outside.*universe.*CD8A.*CD14")
  expect_identical(out$audit$outside_universe, c("CD8A", "CD14"))
  expect_identical(out$n_mapped, c(A = 1L, B = 0L))
})

test_that("single and multi-cluster tests count only draws from the background", {
  skip_if_not_installed("clusterProfiler")
  bg <- c("CD3D", "CD3E", "CD19", "MS4A1", "LYZ", "CD14")
  g <- c("CD3D", "CD3E", "CD8A")
  inside <- intersect(g, bg)
  args <- list(universe = bg, pvalueCutoff = 1, qvalueCutoff = 1)
  expect_warning(
    one <- suppressMessages(do.call(CLenricher, c(list(gene = g), args))),
    "outside.*universe.*CD8A"
  )
  queries <- list(full = g, inside = inside)
  expect_warning(
    multi <- suppressMessages(do.call(CLcompareCluster, c(list(geneClusters = queries), args))),
    "outside.*universe.*CD8A"
  )
  expect_setequal(one@universe, bg)
  expect_identical(one@gene, inside)
  expect_identical(multi@geneClusters, list(full = inside, inside = inside))
  expect_identical(attr(one, "universe_audit")$input_genes$gene, g)
  expect_identical(attr(multi, "universe_audit")$input_genes, queries)
  for (result in list(one, multi)) {
    df <- as.data.frame(result)
    hit <- df[df$ID == "CL:0000084", ]
    n <- if (inherits(result, "enrichResult")) 1L else 2L
    expect_equal(nrow(hit), n)
    expect_equal(hit$GeneRatio, rep("2/2", n))
    expect_equal(hit$BgRatio, rep("4/6", n))
    expected <- stats::phyper(1, 4, 2, 2, lower.tail = FALSE)
    expect_equal(hit$pvalue, rep(expected, n))
    expect_true(all(is.finite(df$pvalue)))
    expect_true(all(df$Count > 0L))
  }
})

test_that("logs distinguish the input background from the tested background", {
  skip_if_not_installed("clusterProfiler")
  bg <- c("CD3D", "MS4A1", "unknown")
  logs <- capture.output(
    result <- CLenricher(c("CD3D", "unknown"), universe = bg,
                         pvalueCutoff = 1, qvalueCutoff = 1),
    type = "message"
  )
  expect_true(any(grepl("Input universe size: +3", logs)))
  expect_true(any(grepl("Effective universe size: +2", logs)))
  expect_true(any(grepl("Mapped to universe: +1 / 2", logs)))
  audit <- attr(result, "universe_audit")
  expect_identical(audit$input_universe, bg)
  expect_setequal(audit$effective_universe, result@universe)
  expect_setequal(result@universe, bg[1:2])
  expect_identical(result@gene, "CD3D")
})

test_that("empty backgrounds and empty filtered queries fail clearly", {
  prepare <- CellOnTools:::.prepare_enrichment_universe
  expect_error(prepare(list(A = "CD3D"), c(NA, ""), "CD3D"), "universe.*valid gene")
  expect_error(prepare(list(A = "CD3D"), "missing", "CD3D"), "universe.*no overlap")
  skip_if_not_installed("clusterProfiler")
  expect_error(CLenricher("unknown", universe = c("CD3D", "unknown")),
               "No annotated query genes.*universe")
  expect_error(CLcompareCluster(list(A = "CD3D"), universe = "unknown"),
               "universe.*no overlap")
})

test_that("cluster dropping is checked again after background restriction", {
  skip_if_not_installed("clusterProfiler")
  bg <- c("CD3D", "CD3E", "CD14", "unknown")
  queries <- list(T = c("CD3D", "CD3E"), empty = "unknown")
  expect_error(CLcompareCluster(queries, universe = bg), "no valid genes.*empty")
  expect_warning(
    out <- suppressMessages(CLcompareCluster(
      queries, universe = bg, drop_empty_clusters = TRUE,
      pvalueCutoff = 1, qvalueCutoff = 1
    )),
    "Dropping empty cluster.*empty"
  )
  expect_identical(out@geneClusters, queries["T"])
  expect_identical(attr(out, "universe_audit")$input_genes, queries)
  expect_error(
    suppressWarnings(CLcompareCluster(queries["empty"], universe = bg,
                                      drop_empty_clusters = TRUE)),
    "No clusters remain"
  )
})
