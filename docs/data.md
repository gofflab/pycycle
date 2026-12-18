# Bundled data

Everything shipped inside pycycle is data created and published by the
tricycle authors (Zheng et al. 2022) as part of the
[R/Bioconductor package](https://bioconductor.org/packages/tricycle), or a
small extract of public annotation needed to reproduce the package's behaviour.
No value has been altered. Please credit the original sources
([Credits](credits.md)).

## Provenance

The data were exported from the installed R package by
`tools/r_reference/export_package_data.R`, writing every number with 17
significant digits, and converted by `tools/r_reference/build_package_data.py`.
The package version, R version and SHA-256 digest of every file are recorded
in `MANIFEST.json`, available at run time:

```python
import pycycle as pc

pc.datasets.data_manifest()["provenance"]
# {'source': 'Bioconductor tricycle', 'tricycle_version': '1.18.0', ...}
```

The regression suite checks the digests and compares the reference matrix
with the one R uses ([Validation](validation.md)).

## The reference embedding: `neuro_ref()`

R object: `neuroRef`.

The pre-learned cell cycle embedding at the heart of tricycle: the loadings of
the first two principal components of the GO cell cycle genes in the mouse
neurosphere dataset, for the 500 genes the authors retained.

| Column | Content |
|---|---|
| index | versioned Ensembl gene ID (the R row names) |
| `pc1.rot`, `pc2.rot` | weights on the first and second principal component |
| `ensembl` | Ensembl gene ID without version |
| `symbol` | mouse gene symbol |
| `SYMBOL` | upper-cased symbol, used to match human genes |

## The example dataset: `neurosphere_example()`

R object: `neurosphere_example`.

A subset of the mouse neurosphere single-cell RNA-seq data of Zheng et al.:
200 randomly sampled cells from each of two samples (AX1, AX2) and 1,500 genes
(the GO cell cycle genes, the Revelio marker genes and 573 random genes),
chosen by the authors to keep the package small. Returned as an `AnnData` of
400 cells × 1,500 genes with

* `X` and `layers["logcounts"]`: library-size-normalised log2 expression,
* `layers["counts"]`: the `counts` assay of the R object,
* `obs`: `TotalUMIs`, `sample`,
* `var`: `Gene` (symbol), `Accession` (Ensembl ID); `var_names` are Ensembl IDs.

For the full dataset, see the data availability statement of
[Zheng et al. (2022)](https://doi.org/10.1186/s13059-021-02581-y).

## The stage marker genes: `revelio_gene_list()`

R object: `RevelioGeneList`.

Marker genes (human symbols) for five cell cycle stages, G1.S, S, G2, G2.M and
M.G1, used by `estimate_schwabe_stage`. The list was taken by the tricycle
authors from the Revelio package of Schwabe et al. (2020) and goes back to
Whitfield et al. (2002).

## Annotation snapshots

The R package queries `org.Mm.eg.db` and `org.Hs.eg.db` at run time for three
things. So that the same calls work in Python without Bioconductor, pycycle
carries frozen extracts of those databases, restricted to what the package
needs:

| Loader | File | Content | Used by |
|---|---|---|---|
| `go_cell_cycle_genes(species, gene_type)` | `annotation/go_cell_cycle_{mouse,human}.csv` | Ensembl IDs and symbols of genes annotated to GO:0007049 (*cell cycle*) or a descendant term | `run_pca_cc_genes` |
| `ensembl_to_symbol(species)` | `annotation/ensembl_symbol_{mouse,human}.csv` | Ensembl ID to symbol, for the genes of the reference and of the marker list | `project_cycle_space` (human Ensembl IDs), `estimate_schwabe_stage` (Ensembl IDs) |

The snapshots were taken from **org.Mm.eg.db 3.22.0** and **org.Hs.eg.db
3.22.0** (Bioconductor 3.22; GO source dated 2025-07-22) by
`tools/r_reference/export_annotation.R`, which evaluates the same
`AnnotationDbi` queries the R package issues. The versions are recorded under
`provenance["annotation"]` in the manifest.

| | Mouse | Human |
|---|---|---|
| GO cell cycle genes, Ensembl IDs | 1,712 | 1,895 |
| GO cell cycle genes, symbols | 1,724 | 1,709 |
| Ensembl ID to symbol entries | 1,042 | 1,192 |

The Ensembl-to-symbol tables are restricted to genes whose symbol occurs in
the reference or in the marker list. A gene outside that set can never be
matched by either function, so the restriction cannot alter a result; the
regression tests confirm this by comparing with R runs that used the complete
databases.

Gene annotation changes between releases. A frozen snapshot makes pycycle
reproducible, but it will not track new annotation; R users have the same
dependence on whichever `org.*.eg.db` release they have installed. To use a
different annotation, pass it explicitly:

```python
pc.run_pca_cc_genes(adata, cc_genes=my_go_cell_cycle_ids)
pc.project_cycle_space(adata, species="human", ensembl_to_symbol=my_mapping)
pc.estimate_schwabe_stage(adata, ensembl_to_symbol=my_mapping)
```

`ensembl_to_symbol` accepts a `dict` or a `pandas.Series` indexed by Ensembl
ID. One way to build it is from the gene annotation of your own data, for
example `dict(zip(adata.var["gene_ids"], adata.var_names))` for objects read
with `scanpy.read_10x_h5`.

## File formats

Data live in `src/pycycle/datasets/data` in plain, diff-friendly formats: CSV
for tables, JSON for lists, and SciPy `.npz` for the two sparse matrices.
They are read with `importlib.resources`, so they work from a wheel or a zip
import.

## License

The tricycle data are distributed, like the R package they come from, under
GPL-3. The annotation snapshots are extracts of the Bioconductor packages
org.Mm.eg.db and org.Hs.eg.db (Artistic-2.0), which compile public data from
NCBI Entrez Gene, Ensembl and the Gene Ontology Consortium (GO annotations are
released under CC BY 4.0). See
[`NOTICE.md`](https://github.com/gofflab/pycycle/blob/main/NOTICE.md).
