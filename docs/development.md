# Development

## Layout

```text
pycycle/
├── src/pycycle/
│   ├── core/          array-level algorithms; no AnnData, no plotting
│   │   ├── projection.py    reference_rotation, calc_projection
│   │   ├── position.py      cycle_position
│   │   ├── loess.py         loess_fit, periodic_loess
│   │   ├── circular.py      vonmises_density, circular_correlation
│   │   ├── stage.py         schwabe_stage
│   │   └── pca.py           pca_top_variable
│   ├── tl/            analysis API on AnnData or matrices ("tools")
│   ├── pl/            matplotlib plotting
│   ├── datasets/      loaders and the bundled data
│   ├── _io.py         extraction of matrices and gene names from inputs
│   ├── _validation.py argument checking
│   ├── _constants.py  key names, palettes
│   ├── _logging.py    the "pycycle" logger
│   └── exceptions.py  warning classes
├── tests/
│   ├── unit/          behaviour, edge cases, error messages
│   ├── regression/    parity with R tricycle (marker: regression)
│   └── fixtures/r_reference/   output of the R package
├── tools/r_reference/ scripts that export data and reference output from R
├── examples/          runnable tutorial
└── docs/              this documentation (MkDocs)
```

The split into `core`, `tl` and `pl` follows the convention of the scverse
ecosystem (scanpy's `pp`/`tl`/`pl`):

* **`core`** holds the numerics, as functions of NumPy arrays, SciPy sparse
  matrices and pandas objects. This is the layer validated against R. It has
  no knowledge of AnnData, and nothing here draws.
* **`tl`** adapts `core` to user-facing containers: it extracts the matrix and
  gene names, calls `core`, and stores the result under a documented key.
* **`pl`** draws. Plotting functions take data or an AnnData, accept an `ax`,
  and return the `Axes`.
* **`datasets`** owns everything read from disk.

Dependencies point one way: `tl` and `pl` import `core`; `core` imports
neither.

## Setting up

```bash
git clone https://github.com/gofflab/pycycle.git
cd pycycle
pip install -e ".[dev]"
pre-commit install
```

## Checks

```bash
pytest                    # everything
pytest -m regression      # parity with R only
pytest -m "not regression"
ruff check . && ruff format --check .
mypy
mkdocs build --strict
python -m build && twine check dist/*
```

Warnings are errors in the test suite. Continuous integration runs these on
Python 3.10 to 3.13, and separately regenerates the R reference and re-runs
the regression tests against it.

## Adding functionality

pycycle currently contains exactly what tricycle contains. New methods,
visualisations and outputs are welcome; the structure is meant to make them
cheap to add and hard to add badly.

### A new analysis

1. Write the computation in `core/` as a function of arrays, with a NumPy-style
   docstring. Keep it free of AnnData and matplotlib.
2. Add a thin wrapper in `tl/` that accepts `data`, `layer`, `key_added` and
   `copy` in the same way the existing functions do (see `tl/_position.py` for
   the smallest complete example), and export it from `tl/__init__.py` and,
   if it belongs in the top-level namespace, from `pycycle/__init__.py`.
3. Add unit tests in `tests/unit`. If the feature has an R counterpart, add a
   case to `tools/r_reference/generate_reference.R` and a regression test.
4. Add the function to the relevant page under `docs/api/` and to
   `CHANGELOG.md`.

### A new plot

Put it in `pl/`, give it an `ax=None` argument, create axes through
`pl._style.new_axes`, apply `pl._style.apply_theme`, and return the `Axes`.
Compute anything non-trivial in `core/` or `tl/` so that it can be tested
without rendering, as `plot_ccposition_den` does with `ccposition_density`.

### A new reference or dataset

Add the files under `datasets/data/`, a loader in `datasets/_loaders.py`, and
an entry (with digest and provenance) in `MANIFEST.json`. Large data should
not be added to the wheel; provide a downloading loader instead and keep the
download out of the default test run. A reference for another tissue or
organism needs no code change at all: any gene-indexed DataFrame can be passed
as `ref`.

### Extensions outside tricycle

Anything that is not in the R package should say so in its docstring, so that
users can tell the validated port from later additions, and should not change
the output of the existing functions. The regression suite enforces the
latter.

## Rules that keep parity

* Do not change a default without checking the R package.
* A change that moves any number in `tests/regression` beyond its tolerance is
  a behavioural change, not a refactoring. Tolerances are defined once, in
  `tests/conftest.py`, and should not be loosened to make a test pass.
* Never edit files in `tests/fixtures/r_reference` by hand. Regenerate them
  ([Validation](validation.md#regenerating-the-reference)).
* When tricycle is updated on Bioconductor, regenerate the fixtures and the
  bundled data, review the diff, and record the new version in the changelog.

## Releasing

1. Update `src/pycycle/_version.py` and `CHANGELOG.md`.
2. Confirm the checks above pass and the R-parity workflow is green.
3. Tag the commit `vX.Y.Z` and publish a GitHub release.
4. The `release` workflow builds the sdist and wheel, checks them with twine,
   and uploads to PyPI by
   [trusted publishing](https://docs.pypi.org/trusted-publishers/). This
   requires a one-time configuration on PyPI: a pending publisher for project
   `pycycle-sc`, repository `gofflab/pycycle`, workflow `release.yml`,
   environment `pypi`.

To try a release first, run the workflow manually with the TestPyPI target.

## Versioning

Semantic versioning. Until 1.0, minor versions may change the API. The
version of tricycle against which a release was validated is recorded in the
fixture manifest and in the changelog.
