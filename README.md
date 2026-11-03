# CellOnTools

<!-- badges: start -->
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

**CellOnTools** is an R package for making cell-type annotations easier to
audit, compare, and reuse with the
[Cell Ontology](https://obofoundry.org/ontology/cl.html) (CL). It provides a
consistent interface for loading CL, converting between CL identifiers and
labels, searching and mapping cell-type names, exploring ontology hierarchy,
computing semantic similarity, rolling fine-grained annotations to coarser
terms, and testing gene sets for enrichment of bundled healthy human and mouse
[CellMarkerAccordion](https://github.com/TebaldiLab/cellmarkeraccordion)
markers.

The package is especially useful when you want to turn single-cell cluster
labels such as `"Naive CD4 T"`, `"CD14+ Mono"`, or `"NK"` into explicit CL IDs,
then carry those IDs through downstream plots, metadata tables, enrichment
checks, and cross-dataset comparisons.

## What You Can Do

| Task | Main functions |
|---|---|
| Load Cell Ontology releases | `CLload()`, `CLdownload()` |
| Convert between CL IDs and labels | `CLid2label()`, `CLlabel2id()` |
| Search or map cell-type names | `CLsearchLabel()`, `CLmap()`, `CLmapInteractive()` |
| Inspect ontology relationships | `CLancestors()`, `CLdescendants()`, `CLdepth()`, `CLcommonAncestor()` |
| Build and plot hierarchy subgraphs | `CLhierarchy()`, `CLhierarchyPlot()` |
| Compare terms semantically | `CLsimilarity()`, `CLsimilarityMatrix()` |
| Harmonise annotations to broader terms | `CLrollup()`, `CLsuggestResolution()` |
| Use marker-gene resources | `CLmarkers()`, `CLenricher()`, `CLcompareCluster()` |

## Installation

CellOnTools requires **R >= 4.4.0**.

Install directly from GitHub in R:

```r
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}

remotes::install_github(
  "WANGDI0212/CellOnTools",
  dependencies = NA,
  upgrade = "never",
  build_vignettes = FALSE
)

library(CellOnTools)
packageVersion("CellOnTools")
```

These commands install the required dependencies. Optional workflow dependencies
must be installed separately as needed; see the table and commands below.

Alternatively, build and install from a local source checkout. Run these shell
commands from the parent directory containing the `CellOnTools` folder:

```sh
R CMD build CellOnTools
R CMD INSTALL CellOnTools_0.1.1.tar.gz
```

Or install an existing source tarball from R, using the path to your local file:

```r
install.packages("CellOnTools_0.1.1.tar.gz", repos = NULL, type = "source")
```

CellOnTools keeps several heavier packages in `Suggests` so that the base
install stays lightweight. Install only the pieces needed for your workflow:

| Workflow | Suggested packages |
|---|---|
| Local OBO loading | `ontologyIndex` |
| AnnotationHub loading | `AnnotationHub`, `S4Vectors` |
| Semantic similarity | `ontologySimilarity` |
| Hierarchy plots | `ggraph`, `ggplot2`, `igraph` |
| OLS name mapping | `rols` |
| Marker enrichment and plots | `clusterProfiler`, `enrichplot` |
| Similarity heatmaps | `pheatmap` |

To install the full workflow stack:

```r
install.packages(c("ontologyIndex", "ontologySimilarity", "pheatmap",
                   "ggraph", "ggplot2", "igraph"))

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(c("AnnotationHub", "S4Vectors", "clusterProfiler",
                       "enrichplot", "rols"))
```

## Quick Start

The bundled marker tables work offline and do not require downloading the
ontology:

```r
library(CellOnTools)

human_markers <- CLmarkers("human")
head(human_markers)

data.frame(
  species = "human",
  marker_rows = nrow(human_markers),
  unique_cl_terms = length(unique(human_markers$CL_ID)),
  unique_marker_symbols = length(unique(human_markers$marker_symbol))
)
```

To run enrichment, install `clusterProfiler` first:

```r
if (requireNamespace("clusterProfiler", quietly = TRUE)) {
  t_cell_genes <- c("CD3D", "CD3E", "CD8A", "CD8B", "CD4", "IL7R", "CCR7")

  res <- CLenricher(t_cell_genes, geneType = "symbol", species = "human")

  if (!is.null(res)) {
    head(as.data.frame(res)[, c("ID", "Description", "p.adjust", "Count")])
  }
}
```

Ontology operations use a loaded `ontology_index` object. By default,
`CLload()` downloads once and caches the fixed, checksum-verified Cell Ontology
release `2026-06-08`:

```r
# Fixed 2026-06-08 release (default):
clData <- CLload()

# Or manage the same versioned OBO file explicitly:
CLdownload(dest_file = "cl.obo")
clData <- CLload(local_obo = "cl.obo", prefer_local = TRUE)

# Legacy AnnotationHub loading remains available when requested explicitly:
clData_2023 <- CLload(yearAdded = "2023")

CLid2label("CL:0000084", clData)
CLsearchLabel("T cell", clData, max_results = 5)
CLdepth(c("CL:0000084", "CL:0000236"), clData)
CLcommonAncestor(c("CL:0000084", "CL:0000236"), clData, most_specific = TRUE)
```

Download attempts are bounded to avoid very long waits when ontology servers
are unreachable. The defaults are 60 seconds per attempt and 180 seconds for
the complete fallback sequence; slower networks can raise them explicitly:

```r
options(
  CellOnTools.download_timeout = 90,
  CellOnTools.download_total_timeout = 300
)
```

## Single-Cell Annotation Pattern

A common workflow is to keep the original cluster labels, add reviewed CL IDs,
and then use those CL IDs for hierarchy, similarity, and roll-up operations:

```r
pbmc_terms <- data.frame(
  seurat_label = c("Naive CD4 T", "Memory CD4 T", "CD14+ Mono", "B",
                   "CD8 T", "FCGR3A+ Mono", "NK", "DC", "Platelet"),
  reviewed_cl_label = c(
    "naive thymus-derived CD4-positive, alpha-beta T cell",
    "CD4-positive, alpha-beta memory T cell",
    "CD14-positive monocyte",
    "B cell",
    "CD8-positive, alpha-beta T cell",
    "CD14-low, CD16-positive monocyte",
    "natural killer cell",
    "dendritic cell",
    "platelet"
  )
)

pbmc_terms$cl_id    <- CLlabel2id(pbmc_terms$reviewed_cl_label, clData,
                                  strict = TRUE)
pbmc_terms$cl_label <- CLid2label(pbmc_terms$cl_id, clData)
pbmc_terms$cl_depth <- CLdepth(pbmc_terms$cl_id, clData)
```

The pbmc3k case study uses the 2,700-cell raw SeuratData object only to show the
standard tutorial QC thresholds, and uses the published 2,638-cell
`pbmc3k.final` object for annotation analyses. It is therefore an annotation
standardisation and concordance case study, not an end-to-end benchmark of
normalisation, clustering, or automated cell typing. All 9 Seurat labels were
resolved to reviewed CL IDs. In the current standalone script, platelet is
preserved unchanged and the locked setting (`min_group_size = 2`,
`max_candidate_ancestor_count = 8`) is applied to the other 8 terms. This
produces 3 leukocyte groups and 4 final groups after platelet is restored:

| Seurat label | CL ID | CL label | Roll-up label |
|---|---|---|---|
| Naive CD4 T | `CL:0000895` | naive thymus-derived CD4-positive, alpha-beta T cell | lymphocyte |
| Memory CD4 T | `CL:0000897` | CD4-positive, alpha-beta memory T cell | lymphocyte |
| CD14+ Mono | `CL:0001054` | CD14-positive monocyte | myeloid leukocyte |
| B | `CL:0000236` | B cell | lymphocyte |
| CD8 T | `CL:0000625` | CD8-positive, alpha-beta T cell | lymphocyte |
| FCGR3A+ Mono | `CL:0002396` | CD14-low, CD16-positive monocyte | myeloid leukocyte |
| NK | `CL:0000623` | natural killer cell | lymphocyte |
| DC | `CL:0000451` | dendritic cell | dendritic cell |
| Platelet | `CL:0000233` | platelet | platelet |

## Marker Enrichment As Evidence

`CLenricher()` and `CLcompareCluster()` are best read as marker-based evidence,
not as a replacement for reviewing cell-type annotations. In the pbmc3k
reference workflow, `CLcompareCluster()` produced 674 enriched rows from 3,456
Seurat marker rows when the package default marker-database universe was used.
The script's exploratory concordance rule retains candidates within ten-fold of
the smallest adjusted P value and then prefers the greatest CL-only ancestor
count. It produced an exact ID match for 1 of 9 reviewed annotations, a median
Lin semantic similarity of 0.875, and ancestor-descendant-comparable selected
terms for all 9 groups. This is not an independent automated-annotation
benchmark: markers were calculated for the published Seurat groups and compared
with their reviewed CL terms.

The enrichment universe is part of the analysis definition. A separate
background-sensitivity analysis with the 13,714 genes present in the pbmc3k
assay as `universe` produced 663 enriched rows and changed some top-ranked
terms. For a restricted panel or a study-specific analysis, pass the genes that
could have been detected; always report the selected universe with the results.

```r
gene_clusters <- list(
  "Naive CD4 T" = c("IL7R", "CCR7", "LTB", "CD3D", "CD3E"),
  "B"          = c("MS4A1", "CD79A", "CD79B", "CD74"),
  "NK"         = c("NKG7", "GNLY", "PRF1", "GZMB")
)

if (requireNamespace("clusterProfiler", quietly = TRUE)) {
  cc <- CLcompareCluster(gene_clusters, geneType = "symbol",
                         species = "human")
  head(as.data.frame(cc)[, c("Cluster", "ID", "Description", "p.adjust")])
}
```

## Vignettes

Start with the package overview:

```r
vignette("CellOnTools", package = "CellOnTools")
```

## Ancestor Count And Graph Distance

`CLdepth()` reports a specificity measure called **ancestor count**: the number
of distinct proper `CL:*` ancestors of a term. Imported BFO, CARO, and other
non-CL nodes are excluded. In a directed acyclic graph this count is not the
number of edges to a root.

Graph-neighbourhood functions keep that concept separate:
`CLancestors()`, `CLdescendants()`, `CLhierarchy()`, and `CLhierarchyPlot()` use
`max_hops` to limit direct CL parent/child edges. `CLrollup()` uses
`max_candidate_ancestor_count` only as an optional specificity cap on roll-up
candidates; it is not a distance argument.

Here, "CL-only" is a namespace rule rather than an activity-status filter.
Obsolete CL terms remain addressable when they are present in the loaded
ontology; inspect `clData$obsolete` when an analysis must exclude them.

## Reproducibility Notes

Network-dependent functions (`CLload()`, `CLmap()`, `CLmapInteractive()`) and
functions relying on optional packages validate inputs first and return
actionable dependency or API errors. The default ontology file is pinned by
release header and MD5, while OLS mapping stops if OLS is no longer serving
`2026-06-08`; this prevents silent mixing of releases. For scripted analyses,
guard network calls with `tryCatch()` and export intermediate mapping,
enrichment, and roll-up tables alongside figures.

## Data Provenance And Citation

The `CellMarkerAccordion_HumanHealthy` and `CellMarkerAccordion_MouseHealthy`
datasets are derived from the
[CellMarkerAccordion Shiny data repository](https://github.com/TebaldiLab/shiny_cellmarkeraccordion)
(healthy collections), using source commit
`a2cc870a40df2cdd8f2c9671605b19e3f29229d7` and source-file SHA-256
`53ec885a4e3844c8493d3fb1bb4efde29a8012073b067200d3c9e6b528887857`.
Only positive markers are retained; source database, tissue, and weight fields
are not, so enrichment is pooled and unweighted. Marker CL IDs and labels are
harmonised to active terms in release `2026-06-08` (OBO MD5
`79fcc8bc4dfa70e5de6d3912bcba1f95`), including migration of six obsolete IDs
to their official `replaced_by` terms.
The aggregator repository declares an MIT license for its own material,
copyright 2022 Laboratory of RNA and Disease Data Science (RDDS). The workbook
also combines third-party resources that may carry separate terms; the
repository notice and licensing caveat are shipped as `COPYRIGHTS` in the
installed package.
When using the marker functions, please also cite the original resource:

> Busarello E, Biancon G, Cimignolo I, et al. Cell Marker Accordion:
> interpretable single-cell and spatial omics annotation in health and disease.
> Nature Communications 16, 5399 (2025).
> doi:[10.1038/s41467-025-60900-4](https://doi.org/10.1038/s41467-025-60900-4)

To cite CellOnTools itself:

```r
citation("CellOnTools")
```

## License

GPL-3. See `DESCRIPTION` for details.
