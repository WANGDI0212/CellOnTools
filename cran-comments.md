## CellOnTools 0.2.1 local checks

Windows 10 x64, R 4.4.2, UTF-8, Pandoc 3.1.1. The GitHub Actions matrix
also defines macOS and Ubuntu jobs. The results below describe the local
Windows run only.

## R CMD check results

`R CMD check --no-manual CellOnTools_0.2.1.tar.gz`

0 errors | 0 warnings | 1 note

The data encoding check reported 21 marked UTF-8 strings in the bundled
marker data. The original data and their UTF-8 characters are retained.
Examples, help pages, vignette rebuilding and installed-package tests passed.
The test suite recorded 608 passing assertions across 110 tests, with no failures, skips or warnings.
PDF manual generation and CRAN incoming checks were outside this run.

## Notes for reviewers

* Release discovery and downloads use version-specific URLs. Unit tests mock
  external lookups and use small local fixtures. Network examples are in
  `\dontrun{}` or excluded from vignette evaluation.
* Both mapping functions validate candidate identifiers against the target
  ontology. Local search can run without the optional OLS client.
* The bundled CellMarkerAccordion healthy human and mouse tables retain the
  2026-06-08 Cell Ontology provenance. Explicit target harmonisation keeps
  an audit of changes and unresolved terms. The original tables are unchanged.
