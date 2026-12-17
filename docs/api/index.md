# API reference

pycycle is organised in four sub-packages. Everything a typical analysis needs
is re-exported from the top-level namespace, so `import pycycle as pc` followed
by `pc.estimate_cycle_position(...)` is the usual entry point.

| Module | Contents | Typical user |
|---|---|---|
| [`pycycle.tl`](tl.md) | Analysis functions taking AnnData or matrices | everyone |
| [`pycycle.pl`](pl.md) | matplotlib plotting functions | everyone |
| [`pycycle.datasets`](datasets.md) | Reference, marker genes, example data | everyone |
| [`pycycle.core`](core.md) | Array-level algorithms | method developers |

## Conventions

**Matrix orientation.** Expression matrices are **cells × genes**, the AnnData
and scikit-learn convention. This is the transpose of R, where rows are genes.

**AnnData in, AnnData modified.** Given an `AnnData`, functions write their
result into the object and return `None` (pass `copy=True` to get a modified
copy instead), like scanpy. Given a DataFrame or array, they return the result.

| Result | Stored in | R equivalent |
|---|---|---|
| Cell cycle embedding | `adata.obsm["tricycleEmbedding"]` | `reducedDim(sce, "tricycleEmbedding")` |
| Rotation used | `adata.uns["tricycleEmbedding"]`, via `pc.get_rotation` | `attr(reducedDim(...), "rotation")` |
| Position θ | `adata.obs["tricyclePosition"]` | `sce$tricyclePosition` |
| Schwabe stage | `adata.obs["CCStage"]` | `sce$CCStage` |

**Gene identifiers.** `gene_type` is `"ensembl"` or `"symbol"` (case
insensitive, so the R spellings work), `species` is `"mouse"` or `"human"`.
`gene_names` supplies identifiers other than `adata.var_names`, either as a
column name of `adata.var` or as a sequence.

**Messages.** What R prints with `message()` goes to the `pycycle` logger at
`INFO` level and is silent by default:

```python
import logging

logging.basicConfig(level=logging.INFO)
```

Conditions that R signals with `warning()` are Python warnings of class
`pycycle.exceptions.PycycleWarning` (or a subclass).

## Top-level namespace

::: pycycle
    options:
      members: false
      show_root_heading: false
      show_source: false

## Warnings

::: pycycle.exceptions
    options:
      show_root_heading: false
      heading_level: 3
