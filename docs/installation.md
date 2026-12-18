# Installation

## From PyPI

```bash
pip install pycycle-sc
```

!!! note "Why `pycycle-sc`?"
    The names `pycycle` and `tricycle` on PyPI belong to unrelated projects (an
    import-cycle finder and a set of Trio utilities). The distribution is
    therefore published as **`pycycle-sc`**, while the package you import is
    **`pycycle`**:

    ```python
    import pycycle as pc
    ```

    Do not `pip install pycycle`; that installs the unrelated project, which
    also provides a top-level module named `pycycle` and cannot be installed
    alongside this package.

## From source

```bash
git clone https://github.com/gofflab/pycycle.git
cd pycycle
pip install -e ".[dev]"
```

## Requirements

Python 3.10 or later, and

| Package | Used for |
|---|---|
| `numpy`, `scipy`, `pandas` | numerics and tables |
| `anndata` | the single-cell container (counterpart of `SingleCellExperiment`) |
| `scikit-misc` | loess; wraps the same Fortran code as `stats::loess` in R |
| `matplotlib` | plotting |

pycycle does not depend on scanpy, but its results are stored in the places
scanpy expects (`adata.obsm`, `adata.obs`), so for instance
`sc.pl.embedding(adata, basis="tricycleEmbedding", color="CCStage")` works.

## Optional extras

| Extra | Installs |
|---|---|
| `pycycle-sc[test]` | pytest and coverage, to run the test suite |
| `pycycle-sc[docs]` | MkDocs and plugins, to build this documentation |
| `pycycle-sc[dev]` | both of the above plus ruff, mypy, build and twine |

## Checking the installation

```bash
python -c "import pycycle as pc; a = pc.datasets.neurosphere_example(); pc.estimate_cycle_position(a); print(a.obs['tricyclePosition'].describe())"
```

To confirm that your installation reproduces the R package on your platform,
run the regression tests from a source checkout:

```bash
pytest -m regression
```
