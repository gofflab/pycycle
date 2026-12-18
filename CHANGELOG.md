# Changelog

All notable changes to pycycle are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project
adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.1.0]

First release: a complete Python port of the R/Bioconductor package tricycle
(Zheng et al., Genome Biology 2022), validated against tricycle 1.18.0.

### Added

- `project_cycle_space`, `estimate_cycle_position`, `fit_periodic_loess`,
  `diagnose_totalumi`, `estimate_schwabe_stage` (alias
  `estimate_Schwabe_stage`) and `run_pca_cc_genes`, accepting AnnData objects,
  pandas DataFrames, NumPy arrays and SciPy sparse matrices.
- Plotting functions `plot_emb_circle_scale`, `plot_ccposition_den` and
  `circle_scale_legend` (matplotlib), and the cyclic colour scale
  `pl.cyclic_cmap` / `pl.cyclic_colors`.
- `pycycle.core`: array-level implementations of every algorithm for reuse.
- `pycycle.datasets`: the `neuroRef` reference, the `RevelioGeneList` marker
  genes and the `neurosphere_example` dataset of the R package.
- Annotation snapshots from org.Mm.eg.db and org.Hs.eg.db 3.22.0 (GO cell
  cycle gene sets and Ensembl-to-symbol maps), so that every call of the R
  package works without Bioconductor; each can be overridden (`cc_genes`,
  `ensembl_to_symbol`).
- All analysis functions accept any valid AnnData directly: dense, CSR, CSC
  or sparse-array matrices, single precision, views, objects read from
  `.h5ad`, and file-backed objects (tested for each).
- Helpers without a direct R counterpart: `get_rotation`,
  `ccposition_density`, `circular_correlation`.
- Regression tests comparing every numerical output with reference output of
  the R package, and the R scripts that generate that reference.
