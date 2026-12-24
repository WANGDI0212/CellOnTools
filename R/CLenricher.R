#' Cell Ontology Marker Gene Enrichment Analysis
#'
#' @description
#' Tests a gene set for over-representation of Cell Ontology cell-type marker
#' genes using \code{clusterProfiler::enricher()}.
#'
#' @param gene Character vector of gene symbols or Entrez IDs.
#' @param geneType Type of gene identifiers: \code{"symbol"} or \code{"entrezid"}.
#' @param species Species: \code{"human"} or \code{"mouse"}.
#' @param pvalueCutoff P-value cutoff (default: \code{0.05}). Must be between
#'   0 and 1.
#' @param pAdjustMethod P-value adjustment method (default: \code{"BH"}).
#' @param universe Background genes in the same identifier format as the
#'   query. The default \code{NULL} uses all annotated genes. A supplied
#'   background is intersected with the marker annotation. Only queries in
#'   this effective background enter the test. Queries outside the supplied
#'   background trigger a warning. An empty effective background or an empty
#'   query after filtering a supplied background triggers an error.
#' @param minGSSize Minimum number of annotated marker genes a cell type must
#'   have to be tested (default: \code{1}).
#' @param maxGSSize Maximum number of annotated marker genes a cell type may
#'   have to be tested (default: \code{10000}).  Must be \code{>= minGSSize}.
#' @param qvalueCutoff Q-value cutoff (default: \code{0.2}). Must be between
#'   0 and 1.
#' @param readable Logical; if \code{TRUE} and \code{geneType = "entrezid"},
#'   convert Entrez IDs to gene symbols in the result (default: \code{FALSE}).
#'
#' @inheritParams CLmarkers
#' @details Supply the analysis ontology to harmonise marker terms before
#'   constructing gene sets. Non-null results record \code{marker_release}
#'   and \code{ontology_release}. With \code{clData}, inspect the
#'   \code{term_audit} attribute for changes or excluded terms.
#'   With a supplied background, the \code{universe_audit} attribute records
#'   the cleaned query list (\code{input_genes}, with one element named
#'   \code{gene}), cleaned \code{input_universe}, \code{effective_universe}
#'   and query IDs \code{outside_universe}.
#' @return An \code{enrichResult} object from \pkg{clusterProfiler}, or
#'   \code{NULL} if no significant enrichment is found.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # Gene symbols
#' result <- CLenricher(c("CD3D", "CD3E", "CD8A", "CD8B"),
#'                      geneType = "symbol", species = "human")
#' library(enrichplot)
#' dotplot(result)
#'
#' # Entrez IDs with readable output
#' result <- CLenricher(c("915", "916", "925", "926"),
#'                      geneType = "entrezid", species = "human", readable = TRUE)
#' }
CLenricher <- function(gene,
                       geneType      = c("symbol", "entrezid"),
                       species       = c("human", "mouse"),
                       pvalueCutoff  = 0.05,
                       pAdjustMethod = "BH",
                       universe      = NULL,
                       minGSSize     = 1L,
                       maxGSSize     = 10000L,
                       qvalueCutoff  = 0.2,
                       readable      = FALSE,
                       clData = NULL,
                       unresolved = c("error", "drop")) {

  # ---- Argument matching ----
  geneType <- match.arg(geneType)
  species  <- match.arg(species)

  # ---- Check dependencies ----
  if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
    stop("Package 'clusterProfiler' is required. Install with:\n",
         "  BiocManager::install('clusterProfiler')", call. = FALSE)
  }

  # ---- Validate gene input ----
  if (missing(gene) || length(gene) == 0L) {
    stop("`gene` must be a non-empty character vector.", call. = FALSE)
  }
  gene <- as.character(gene)
  gene_raw <- gene
  gene <- unique(gene[!is.na(gene) & nzchar(gene)])
  if (length(gene) == 0L) {
    stop("No valid genes after removing NA and empty strings.", call. = FALSE)
  }
  n_dedup <- length(gene_raw) - length(gene)

  # ---- Validate analysis parameters ----
  .validate_enrichment_parameters(
    pvalueCutoff = pvalueCutoff,
    pAdjustMethod = pAdjustMethod,
    minGSSize = minGSSize,
    maxGSSize = maxGSSize,
    qvalueCutoff = qvalueCutoff,
    readable = readable
  )

  # ---- Load marker data and build term maps ----
  unresolved <- match.arg(unresolved)
  marker_data <- .analysis_markers(species, clData, unresolved)
  maps        <- .build_term_maps(marker_data, geneType = geneType)

  # ---- Prepare universe ----
  background <- .prepare_enrichment_universe(
    list(gene = gene), universe, maps$term2gene$gene
  )
  if (!length(background$genes$gene)) {
    stop("No annotated query genes remain in `universe`.", call. = FALSE)
  }

  # ---- Informative messages ----
  message("Running CL enrichment analysis...")
  message("  Input genes:          ", length(gene_raw))
  if (n_dedup > 0L) message("  Missing, blank or duplicate genes removed: ", n_dedup)
  message("  Gene type:            ", geneType)
  message("  Species:              ", species)
  message("  Mapped to universe:   ", background$n_mapped, " / ", length(gene))
  .report_enrichment_universe(background)
  message("  Cell types in DB:     ", length(unique(maps$term2gene$term)))

  # ---- Run enrichment ----
  result <- clusterProfiler::enricher(
    gene          = background$genes$gene,
    pvalueCutoff  = pvalueCutoff,
    pAdjustMethod = pAdjustMethod,
    universe      = background$universe,
    minGSSize     = minGSSize,
    maxGSSize     = maxGSSize,
    qvalueCutoff  = qvalueCutoff,
    TERM2GENE     = maps$term2gene,
    TERM2NAME     = maps$term2name
  )

  # ---- Convert to readable ----
  if (readable && geneType == "entrezid" &&
      !is.null(result) && nrow(result@result) > 0L) {
    entrez2symbol <- .make_entrez2symbol_map(marker_data)
    result <- .convert_result_gene_ids(result, entrez2symbol, slot = "result")
    message("Converted Entrez IDs to gene symbols.")
  }

  # ---- Summary ----
  if (!is.null(result) && nrow(result@result) > 0L) {
    message("Enrichment completed: ", nrow(as.data.frame(result)),
            " cell type(s) passed the reporting cutoffs.")
  } else {
    message("No significant enrichment found.")
  }

  .with_marker_provenance(result, marker_data, background$audit)
}
