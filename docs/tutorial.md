# Tutorial

This page follows the
[tricycle vignette](https://bioconductor.org/packages/release/bioc/vignettes/tricycle/inst/doc/tricycle.html)
by Shijie C. Zheng and Kasper D. Hansen step by step, in Python. The
explanations paraphrase theirs; the analysis and its interpretation are the
tricycle authors'. A runnable version of everything below is
[`examples/neurosphere_tutorial.py`](https://github.com/gofflab/pycycle/blob/main/examples/neurosphere_tutorial.py),
which also produced the figures.

## The idea

A pre-learned cell cycle embedding, obtained by PCA of cell cycle genes in a
mouse neurosphere dataset, serves as a reference. New data are projected into
that embedding, where proliferating cells trace out an ellipsoid around the
origin, and the cell cycle position θ of a cell is its polar angle. Because the
embedding transfers across datasets, no dataset-specific fitting is needed.

## Input data

tricycle needs **library-size-normalised, log-transformed expression**. In R
that is the `logcounts` assay of a `SingleCellExperiment`; in Python it is
whatever you store in `adata.X` (or a layer) after, for example,
`scanpy.pp.normalize_total` and `scanpy.pp.log1p`. The tricycle authors'
recommendation carries over unchanged: do not standardise the genes, and if
you have several batches, do not remove batch effects before projecting.

The example data are the 400 cells and 1,500 genes the R package ships as
`neurosphere_example`.

```python
import pycycle as pc

adata = pc.datasets.neurosphere_example()
adata
```

```text
AnnData object with n_obs × n_vars = 400 × 1500
    obs: 'TotalUMIs', 'sample'
    var: 'Gene', 'Accession'
    layers: 'logcounts', 'counts'
```

`adata.X` holds the log-normalised expression. Genes are named by Ensembl ID,
and `adata.var["Gene"]` holds the gene symbols.

## Project into the cell cycle embedding

```python
pc.project_cycle_space(adata)
adata.obsm["tricycleEmbedding"][:3]
```

```text
array([[ 3.83559941,  1.65017911],
       [-4.59893806,  5.85373188],
       [ 5.28744731,  0.11657366]])
```

The built-in reference, `pc.datasets.neuro_ref()`, has weights for 500 genes.
Genes are matched by Ensembl ID or by gene symbol:

```python
# symbols held in a column of adata.var
pc.project_cycle_space(adata, gene_names="Gene", gene_type="symbol")

# a plain matrix (cells x genes) returns the embedding as a DataFrame
emb = pc.project_cycle_space(adata.X, gene_names=adata.var_names)
```

For human data, set `species="human"`: the mouse reference genes are then
matched to human genes by upper-cased symbol, exactly as in the R package.

The loadings actually used (the reference restricted to the genes found in
your data) are kept alongside the embedding:

```python
pc.get_rotation(adata).head(3)
```

## Infer the cell cycle position

```python
pc.estimate_cycle_position(adata)
adata.obs["tricyclePosition"].head(3)
```

```text
AX1_CTACGTCCAAACCCAT    0.406290
AX1_AACTCTTTCATTCACT    2.236721
AX1_CACCTTGTCATCGGAT    0.022044
```

`estimate_cycle_position` performs the projection itself if the embedding is
not there yet, so this one call is the whole method. θ is bound between 0 and
2π. The tricycle authors give this guide: roughly **0.5π is the start of S,
π the start of G2/M, 1.5π the middle of M, and 1.75π to 0.25π is G1/G0**.

## Assess the result

### The embedding

Because θ is circular, it must be coloured with a cyclic palette.
`plot_emb_circle_scale` uses the palette of the R package, and
`circle_scale_legend` draws the matching circular legend.

```python
import matplotlib.pyplot as plt

fig = plt.figure(figsize=(7.5, 4), layout="constrained")
grid = fig.add_gridspec(1, 2, width_ratios=[1, 0.42])
pc.plot_emb_circle_scale(adata, point_size=3.5, point_alpha=0.9, ax=fig.add_subplot(grid[0]))
pc.circle_scale_legend(
    add_stage_label=True, alpha=0.9, ax=fig.add_subplot(grid[1], projection="polar")
)
```

![Cell cycle embedding coloured by position](img/embedding.png)

### Marker genes along θ

A quick check is the expression of well-known cell cycle genes as a function
of θ. `fit_periodic_loess` fits a loess curve that respects the periodicity of
θ (the data are concatenated three times before fitting) and reports the
coefficient of determination.

```python
top2a = adata[:, adata.var["Gene"] == "Top2a"].X.toarray().ravel()
fit = pc.fit_periodic_loess(
    adata.obs["tricyclePosition"],
    top2a,
    plot=True,
    x_lab="Cell cycle position θ",
    y_lab="log2(Top2a)",
    fig_title=f"Expression of Top2a along θ (n={adata.n_obs})",
)
fit.rsquared  # 0.722
```

![Top2a expression along theta with periodic loess](img/top2a_loess.png)

The returned object carries what the R function returns in a list: `fitted`,
`residual`, `pred_df`, `rsquared`, the underlying loess object and the figure.
Top2a should peak near π and Smc4 near 1.5π.

### A diagnostic for UMI data

Total UMI counts rise through S phase and drop at mitosis. The tricycle authors
use this to check whether the default origin `(0, 0)` suits a dataset:
`diagnose_totalumi` fits a periodic loess of log2(total UMIs) on θ and warns
if the pattern is not the expected one, in which case shifting the centre
(`center_pc1`, `center_pc2` of `estimate_cycle_position`) may help.

```python
diag = pc.diagnose_totalumi(adata.obs["tricyclePosition"], adata.obs["TotalUMIs"])
diag.passed, diag.difference  # (True, 0.44)
```

![Total UMI diagnostic](img/diagnose_totalumi.png)

## Alternative: discrete stages

For convenience the R package includes a re-implementation of the discrete
stage assignment of Schwabe et al. (2020), and so does pycycle. It is **not
the tricycle method**; cite Schwabe et al. if you use it. Cells whose two
best-scoring stages are not adjacent, or score too similarly, are left
unassigned.

```python
pc.estimate_schwabe_stage(adata, gene_names="Gene", gene_type="symbol")
adata.obs["CCStage"].value_counts(dropna=False)
```

```text
NaN     198
G1.S     66
M.G1     63
G2.M     28
S        24
G2       21
```

## Kernel density of θ

To compare samples or conditions, estimate the density of θ with a von Mises
kernel, which respects the circular support.

```python
theta = adata.obs["tricyclePosition"]
fig = plt.figure(figsize=(10, 3.6), layout="constrained")
pc.plot_ccposition_den(
    theta,
    adata.obs["sample"],
    "sample",
    bw=10,
    fig_title="Kernel density of θ",
    ax=fig.add_subplot(1, 2, 1),
)
pc.plot_ccposition_den(
    theta,
    adata.obs["CCStage"],
    "CCStage",
    bw=10,
    type="circular",
    fig_title="Kernel density of θ",
    ax=fig.add_subplot(1, 2, 2, projection="polar"),
)
```

![Kernel density of theta by sample and by stage](img/density.png)

The curves themselves, without a plot, come from `pc.ccposition_density`.

## Learning a new reference

Users are not expected to need this, but a reference can be learned from your
own data: run PCA on the most variable genes annotated with the Gene Ontology
term *cell cycle* (GO:0007049), inspect the components, and use the loadings
of the two that capture the cell cycle as `ref`.

```python
gocc = pc.run_pca_cc_genes(adata)  # a new AnnData restricted to the GO cell cycle genes
new_ref = pc.get_rotation(gocc, "PCA").iloc[:, :2].copy()  # loadings of PC1 and PC2
```

```text
559 out of 1712 Gene Ontology cell cycle (GO:0007049) genes found in your data.
```

!!! warning "Orient the components before using them"
    The sign of a principal component is arbitrary. A flipped PC1 or PC2
    reverses the direction in which θ runs, so that the cycle appears to go
    backwards. This is true of the R package as well: there the solver starts
    from a random vector, and the signs change with the random seed. Always
    check a newly learned reference, either against marker genes or, as here,
    against the default reference.

```python
import numpy as np

default_ref = pc.datasets.neuro_ref().set_index("ensembl")
shared = new_ref.index.intersection(default_ref.index)
for new, old in (("PC1", "pc1.rot"), ("PC2", "pc2.rot")):
    if np.corrcoef(new_ref.loc[shared, new], default_ref.loc[shared, old])[0, 1] < 0:
        new_ref[new] *= -1

pc.estimate_cycle_position(
    adata, ref=new_ref, embedding_key="tricycleEmbedding2", key_added="tricyclePosition2"
)
pc.circular_correlation(adata.obs["tricyclePosition"], adata.obs["tricyclePosition2"])
# 0.966
```

![Positions from the default and the re-learned reference](img/new_reference.png)

The positions from the reference learned on these 400 cells agree closely with
those from the built-in reference, as in the vignette.

By default `run_pca_cc_genes` takes the GO gene set from a snapshot of
`org.Mm.eg.db` or `org.Hs.eg.db` bundled with pycycle (see
[Bundled data](data.md#annotation-snapshots)). The `cc_genes` argument
accepts any collection of gene identifiers instead, which lets you use a
current or organism-specific annotation:

```python
gocc = pc.run_pca_cc_genes(adata, cc_genes=my_cell_cycle_ensembl_ids)
```

One more caution from the tricycle authors: if the data contain batches,
remove batch effects *before* this PCA (in contrast to projection, where you
should not), and then expect to recentre the embedding.

## Working with scanpy

pycycle does not require scanpy, but the two compose. A typical session:

```python
import scanpy as sc
import pycycle as pc

adata = sc.read_h5ad("my_data.h5ad")  # raw counts in .X
adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata)
sc.pp.log1p(adata)

pc.estimate_cycle_position(adata, gene_type="symbol", species="human")
pc.diagnose_totalumi(adata.obs["tricyclePosition"], adata.layers["counts"].sum(axis=1))

sc.pp.neighbors(adata)
sc.tl.umap(adata)
sc.pl.umap(
    adata, color="tricyclePosition", cmap=pc.pl.cyclic_cmap(), vmin=0, vmax=2 * 3.141592653589793
)
```

The vignette normalises with `scuttle::logNormCounts`, which uses log2 and a
pseudo-count of one. The projection is linear, so a different logarithm base
only rescales the embedding uniformly and leaves θ unchanged; natural-log
`log1p` data are therefore fine. The scale to which library sizes are
normalised is a separate choice and does affect the values slightly, in R as
in Python.
