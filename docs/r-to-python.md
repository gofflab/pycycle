# From R tricycle to pycycle

pycycle keeps the function names of the
[R package](https://bioconductor.org/packages/tricycle) and renames arguments
only as far as Python conventions require. This page is the complete map. The
R package is the work of Zheng et al. ([Credits](credits.md)); nothing here
changes what is computed.

## Objects

| R | Python |
|---|---|
| `SingleCellExperiment` / `SummarizedExperiment` | `anndata.AnnData` |
| `assay(sce, "logcounts")`, selected by `exprs_values` | `adata.X`, or `adata.layers[layer]` |
| genes × cells matrix | **cells × genes** matrix |
| `rownames(sce)` / `rowData(sce)[[gname]]` | `adata.var_names` / `adata.var[gene_names]` |
| `reducedDim(sce, "tricycleEmbedding")` | `adata.obsm["tricycleEmbedding"]` |
| `attr(reducedDim(sce, ...), "rotation")` | `pc.get_rotation(adata, key)` |
| `sce$tricyclePosition` | `adata.obs["tricyclePosition"]` |
| `sce$CCStage` (factor with `NA`) | `adata.obs["CCStage"]` (categorical with `NaN`) |
| `neuroRef` | `pc.datasets.neuro_ref()` |
| `neurosphere_example` | `pc.datasets.neurosphere_example()` |
| `RevelioGeneList` | `pc.datasets.revelio_gene_list()` |

## Functions

| R | Python |
|---|---|
| `project_cycle_space(x)` | `pc.project_cycle_space(adata)` |
| `estimate_cycle_position(x)` | `pc.estimate_cycle_position(adata)` |
| `estimate_Schwabe_stage(x)` | `pc.estimate_schwabe_stage(adata)` (alias `pc.estimate_Schwabe_stage`) |
| `fit_periodic_loess(theta.v, y)` | `pc.fit_periodic_loess(theta, y)` |
| `diagnose_totalumi(theta.v, totalumis)` | `pc.diagnose_totalumi(theta, totalumis)` |
| `run_pca_cc_genes(sce.o)` | `pc.run_pca_cc_genes(adata)` |
| `plot_emb_circle_scale(sce.o)` | `pc.plot_emb_circle_scale(adata)` |
| `circle_scale_legend()` | `pc.circle_scale_legend()` |
| `plot_ccposition_den(theta.v, color_var.v, color_name)` | `pc.plot_ccposition_den(theta, color_var, color_name)` |
| `circular::cor.circular(a, b)` (used in the vignette) | `pc.circular_correlation(a, b)` |

Additions with no R counterpart, each a piece of an R function exposed on its
own: `pc.get_rotation`, `pc.ccposition_density` (the curves behind
`plot_ccposition_den`), `pc.pl.cyclic_colors` and `pc.pl.cyclic_cmap` (the
colour scale of the plots), and the array-level functions in
[`pycycle.core`](api/core.md).

## Arguments

Except for the first one or two, arguments are keyword-only in Python.

| R | Python | Notes |
|---|---|---|
| `x`, `sce.o` | `data`, `adata` | AnnData, DataFrame, NumPy array or SciPy sparse matrix |
| `exprs_values = "logcounts"` | `layer=None` | `None` means `adata.X` |
| `ref.m` | `ref` | DataFrame, genes × dimensions, indexed by gene |
| `gname` | `gene_names` | column of `adata.var`, or a sequence |
| `gname.type = "ENSEMBL"` | `gene_type="ensembl"` | case-insensitive |
| `species = "mouse"` | `species="mouse"` | |
| `AnnotationDb` | `ensembl_to_symbol`, `cc_genes` | see [Annotation](#annotation) |
| `name` | `key_added` | |
| `dimred` | `embedding_key` (analysis), `dimred` (plotting) | |
| `center.pc1`, `center.pc2` | `center_pc1`, `center_pc2` | |
| `altexp` | none | see [Differences](#deliberate-differences) |
| `batch.v` | `batch` | column of `adata.obs`, or a sequence |
| `cycleGene.l` | `cycle_genes` | mapping stage → genes, in cycle order |
| `corThres` | `cor_threshold` | |
| `tolerance` | `tolerance` | |
| `theta.v` | `theta` | |
| `span`, `length.out` | `span`, `length_out` | |
| `plot` | `plot` | |
| `fig.title`, `point.size`, `point.alpha`, `line.size`, `line.alpha` | `fig_title`, `point_size`, `point_alpha`, `line_size`, `line_alpha` | sizes in ggplot2 units |
| `color.vars`, `color.name` | `color_vars`, `color_name` | |
| `x_lab`, `y_lab` | `x_lab`, `y_lab` | |
| `hue.colors`, `hue.n` | `hue_colors`, `hue_n` | |
| `...` (to `loess`) | `**loess_kwargs` | R names: `degree`, `family`, `iterations`, `surface`, ... |
| `color_by`, `facet_by` | `color_by`, `facet_by` | |
| `dim = 1:2` | `dims=(0, 1)` | **zero-based** |
| `plot.legend` | `plot_legend` | |
| `color_var.v`, `palette.v`, `RugPalette.v` | `color_var`, `palette`, `rug_palette` | |
| `type`, `bw`, `weighted`, `addRug` | `type`, `bw`, `weighted`, `add_rug` | |
| `y.inner`, `y.outer`, `y.text`, `ymax`, `text.size` | `y_inner`, `y_outer`, `y_text`, `ymax`, `text_size` | |
| `addStageLabel`, `G1.pos`, `S.pos`, `G2M.pos` | `add_stage_label`, `g1_pos`, `s_pos`, `g2m_pos` | |
| `top.genes` (`run_pca_cc_genes`) | `n_top` | |
| `ntop`, `ncomponents` (via `...` to `scater::runPCA`) | `n_top`, `n_comps` | |

## Return values

| R | Python |
|---|---|
| SCE input: a modified copy of the object | AnnData input: modified **in place**, returns `None`; `copy=True` returns a modified copy |
| matrix input: matrix / numeric vector / factor | DataFrame / `ndarray` / `pandas.Categorical` |
| `fit_periodic_loess`: list with `fitted`, `residual`, `pred.df`, `loess.o`, `rsquared`, `fig` | `PeriodicLoessFit` with attributes `fitted`, `residual`, `pred_df`, `loess`, `rsquared`, `fig` |
| `diagnose_totalumi`: the same list | `TotalUMIDiagnosis`: the same, plus `peak`, `valley`, `difference`, `fraction_s_to_m`, `passed` |
| `run_pca_cc_genes`: SCE subset to GO genes, with `reducedDim "PCA"` | new AnnData subset to GO genes, with `obsm["PCA"]`; loadings via `pc.get_rotation(gocc, "PCA")` |
| plotting functions: `ggplot` object | matplotlib `Axes` |
| `message(...)` | `logging` at INFO level on the `pycycle` logger |
| `warning(...)` | `warnings.warn` with a `PycycleWarning` subclass |

## Annotation

The R package looks up gene annotation in `org.Mm.eg.db` or `org.Hs.eg.db`
through `AnnotationDbi`, in three places. Python has no equivalent of these
Bioconductor annotation packages, so pycycle bundles small snapshots of
exactly the mappings needed and lets you override each of them.

| Used by | Needed when | Override |
|---|---|---|
| `project_cycle_space` | `species="human"` with `gene_type="ensembl"` | `ensembl_to_symbol=` |
| `estimate_schwabe_stage` | `gene_type="ensembl"` (the marker list is in symbols) | `ensembl_to_symbol=`, or pass symbols |
| `run_pca_cc_genes` | always (the GO:0007049 gene set) | `cc_genes=` |

The default path of the method (mouse data with Ensembl IDs, or any data with
gene symbols) needs no annotation. See
[Bundled data](data.md#annotation-snapshots) for what the snapshots contain.

## Deliberate differences

These are the places where pycycle does not do literally what the R code does.
None changes a number that both implementations compute.

1. **Orientation.** Matrices are cells × genes.
2. **In-place modification** of AnnData objects, following scanpy.
3. **No `altexp` argument.** AnnData has no alternative experiments. Pass the
   relevant AnnData (or layer) directly.
4. **Zero-based `dims`** in `plot_emb_circle_scale`.
5. **PCA solver in `run_pca_cc_genes`.** R calls `scater::runPCA`, whose
   default solver for this problem size is IRLBA, an approximate method started
   from a random vector (which is why the R result depends on `set.seed`).
   pycycle computes the exact SVD, which is deterministic. The two agree to
   round-off on the leading components, including the two used as a reference,
   and to IRLBA's convergence tolerance on the trailing ones. The signs of the
   components are arbitrary in both and, in R, change with the seed. Details
   are in [Validation](validation.md#principal-component-analysis).
6. **Zero-variance marker genes in `estimate_schwabe_stage`.** If a marker gene
   is constant within a batch, its correlation with the stage mean is
   undefined and the R code stops with an error. pycycle treats such a gene as
   failing the correlation threshold and continues.
7. **Constant response in `fit_periodic_loess`.** The coefficient of
   determination is non-finite, as in R, rather than an exception.
8. **Plots are matplotlib figures.** They show the same data with the same
   colours, labels and layout choices, but are not pixel-identical to the
   ggplot2 originals. What is validated against R is the data drawn (loess
   curves, density curves, the palette), not the rendering.
9. **`iterations` for robust loess** keeps its R meaning (total number of
   fits, default 4). The underlying Python library counts robustness passes
   instead; pycycle translates.

## Side by side

=== "R"

    ```r
    library(tricycle)
    data(neurosphere_example)
    sce <- estimate_cycle_position(neurosphere_example)
    sce <- estimate_Schwabe_stage(sce, gname.type = "ENSEMBL", species = "mouse")
    fit <- fit_periodic_loess(sce$tricyclePosition,
                              assay(sce, "logcounts")[top2a.idx, ], plot = TRUE)
    plot_emb_circle_scale(sce, dimred = "tricycleEmbedding")
    plot_ccposition_den(sce$tricyclePosition, sce$sample, "sample", bw = 10)
    ```

=== "Python"

    ```python
    import pycycle as pc

    adata = pc.datasets.neurosphere_example()
    pc.estimate_cycle_position(adata)
    pc.estimate_schwabe_stage(adata, gene_type="ensembl", species="mouse")
    fit = pc.fit_periodic_loess(
        adata.obs["tricyclePosition"], adata.X[:, top2a_idx].toarray().ravel(), plot=True
    )
    pc.plot_emb_circle_scale(adata, dimred="tricycleEmbedding")
    pc.plot_ccposition_den(adata.obs["tricyclePosition"], adata.obs["sample"], "sample", bw=10)
    ```
