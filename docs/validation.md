# Validation against R tricycle

pycycle is useful only if it returns what the
[R/Bioconductor package](https://bioconductor.org/packages/tricycle) of Zheng
et al. returns. This page states precisely what is claimed, how it is tested,
what was measured, and how to repeat the measurement.

## The claim

On the same input, every numerical quantity computed by pycycle agrees with
the output of Bioconductor tricycle **to floating-point round-off** (observed
differences of order 10⁻¹⁴ on values of order 1 to 10), and every discrete
quantity (stage labels, gene sets and their order, colour strings) is
**identical**.

There is one qualified case, [PCA](#principal-component-analysis), where the R
package itself uses an approximate, randomly initialised solver.

!!! note "Why not bitwise identity?"
    Two correct implementations of the same floating-point computation in
    different languages cannot be expected to agree in the last bit. The order
    in which a BLAS library adds 500 products, the `atan2` of the C library,
    and fused multiply-add instructions all change the final unit in the last
    place, and they do so between two R installations as well. Agreement to
    about 10⁻¹⁴ is what "the same output" means for IEEE double precision,
    and it is some twelve orders of magnitude below anything that could alter
    a biological conclusion. Where the output is discrete, the tests do demand
    exact equality.

## How it is tested

```text
Bioconductor tricycle (R)                       pycycle (Python)
        │                                             │
tools/r_reference/generate_reference.R        tests/regression/test_r_*.py
        │  runs the real R package on its             │  runs pycycle on the same
        │  own example data                           │  data
        ▼                                             ▼
tests/fixtures/r_reference/*.csv  ───────────►  compared with numpy.testing
        + manifest.json                         at the tolerances below
```

1. **Reference generation.** `tools/r_reference/generate_reference.R` loads the
   installed Bioconductor tricycle and calls its exported functions on
   `neurosphere_example`, the mouse neurosphere data shipped with the package.
   Each result is written as a CSV table with 17 significant digits (`%.17g`),
   which round-trips an IEEE double exactly. A `manifest.json` records, for
   every table, the R call that produced it, together with the versions of R,
   tricycle and the packages it relies on.
2. **Fixtures.** The tables are committed under `tests/fixtures/r_reference`,
   so the regression tests run anywhere without R.
3. **Regression tests.** `tests/regression` recomputes each quantity with
   pycycle from the bundled copy of the same data and compares. The tests carry
   the pytest marker `regression`:

    ```bash
    pytest -m regression
    ```

4. **Continuous verification.** A GitHub Actions workflow
   (`.github/workflows/r-parity.yml`) installs R and Bioconductor tricycle,
   regenerates the reference from scratch, and runs the regression tests
   against the fresh tables. This guards against stale fixtures and reports
   when a new tricycle release changes behaviour.

Two further checks close the loop:

* **The input is the same.** `test_r_bundled_data.py` verifies that the bundled
  data are byte-identical to what was exported from R (SHA-256 digests), that
  the bundled reference equals the `rotation` attribute R attaches to its
  projection, and that cell names and order agree.
* **The reference is the released package.** The fixtures were generated with
  the Bioconductor release build of tricycle, and the function bodies of that
  build were compared with the
  [GitHub source](https://github.com/hansenlab/tricycle) from which pycycle was
  ported: they are identical.

## What is covered

| R function | Cases in the reference set | Test module |
|---|---|---|
| `project_cycle_space` | default (Ensembl, built-in reference); the `rotation` attribute; gene symbols via `gname`; human symbols; a subset of cells and genes; a custom `ref.m` with three dimensions and reordered genes; duplicated gene names; dense, CSR, CSC and DataFrame inputs; human Ensembl IDs through an annotation database | `test_r_projection.py` |
| `estimate_cycle_position` | default; matrix input; shifted centre; θ recomputed from R's own embedding; θ on a newly learned reference | `test_r_position.py` |
| `estimate_Schwabe_stage` | symbols; per-batch assignment (column name and vector); non-default `corThres` and `tolerance`; a custom `cycleGene.l`; human symbols; mouse and human Ensembl IDs through an annotation database | `test_r_stage.py` |
| `fit_periodic_loess` | default; other `span` and `length.out`; `degree = 1`; `family = "symmetric"` with default and non-default `iterations`; a second gene. Fitted values, residuals, prediction grid and R² | `test_r_loess.py` |
| `diagnose_totalumi` | fit, prediction grid and R² on the example data; the warning path, with a shifted centre | `test_r_loess.py` |
| `run_pca_cc_genes` | gene selection and its order; scores, loadings, variance explained against R's exact and default solvers; the GO gene subset; Ensembl and symbol inputs | `test_r_pca.py` |
| `plot_ccposition_den` | the density curves drawn (stratified and overall) for two bandwidths, with and without weighting, and with missing labels | `test_r_density_palette.py` |
| `plot_emb_circle_scale`, `circle_scale_legend` | the 500-colour cyclic palette, as hex strings, for the default and for arbitrary anchor colours | `test_r_density_palette.py` |
| `circular::cor.circular` (vignette) | circular correlation of two position vectors | `test_r_density_palette.py` |
| bundled data | digests, reference matrix, cell order, version consistency | `test_r_bundled_data.py` |

The committed reference contains every case (52 tables). Cases that need
`org.Mm.eg.db` or `org.Hs.eg.db` are generated only when those packages are
installed in the R environment; if you regenerate without them, the manifest
lists the cases that were skipped and the corresponding tests skip with the
reason.

For the annotation-dependent cases, R used the complete annotation databases
while pycycle used its bundled snapshots, so these tests also verify the
snapshots.

## What was measured

The table is the output of `tools/r_reference/parity_report.py`, which
recomputes every quantity and reports the largest absolute difference from
the R reference.

--8<-- "docs/_generated/parity.md"

For scale: embedding coordinates range over roughly ±10, θ over 0 to 2π, loess
fits over 0 to 4 (log2 expression), densities over 0 to 1.

## Tolerances

The tests assert agreement within the following bounds (defined once, in
`tests/conftest.py`). They sit two to four orders of magnitude above the
observed differences, to absorb variation between BLAS libraries and
platforms, and remain far below any meaningful change.

| Quantity | Absolute tolerance | Relative tolerance |
|---|---|---|
| Embedding coordinates | 10⁻¹¹ | 0 |
| Position θ (radians) | 10⁻¹¹ | 0 |
| Loess fitted values, residuals, predictions | 10⁻¹⁰ | 0 |
| Kernel densities | 10⁻¹³ | 10⁻¹¹ |
| Scalars (R², circular correlation) | 10⁻¹³ | 10⁻¹¹ |
| PCA against R's exact solver | 10⁻⁹ | 0 |
| PCA variance explained | 0 | 10⁻⁹ |
| PCA, PC1 and PC2, against R's default solver | 10⁻⁹ | 0 |
| PCA, all 20 PCs, against R's default solver | 10⁻³ | 0 |
| Stage labels, gene sets, gene order, palette strings | exact | exact |

## Why the numbers agree

Agreement at this level is not luck; each step uses the same arithmetic.

* **Projection** is a mean-centring and one matrix product. Genes are matched
  with the same rules as R (first occurrence of a duplicated name, the
  reference restricted to genes present, the order of genes as they appear in
  the data).
* **Position** is `atan2(y, x) mod 2π`, which is what
  `circular::coord2rad` evaluates.
* **Loess** uses [scikit-misc](https://has2k1.github.io/scikit-misc/), which
  wraps the same Fortran routines (Cleveland, Grosse and Shyu's `dloess`) that
  `stats::loess` calls, with the same defaults.
* **Kernel density** re-implements the von Mises kernel of
  `circular::density.circular` on the same 512-point grid.
* **Stage assignment** reproduces the order of operations of the R code,
  including the double standardisation and the tie-breaking of R's `order`.
* **The palette** mirrors `grDevices::colorRampPalette` down to the truncation
  of each channel to an integer.

## Principal component analysis

`run_pca_cc_genes` is not part of estimating θ with the built-in reference; it
serves only to learn a new reference. It needs a separate statement because
the R function is not deterministic to round-off.

R delegates to `scater::runPCA`, whose default solver for a matrix of this
size is IRLBA: an iterative, approximate method started from a random vector.
Its result depends on the random seed and is accurate only to its convergence
tolerance. pycycle computes the exact singular value decomposition. The
reference set therefore contains R's answer twice, once with its default
solver (after `set.seed(100)`) and once with `BSPARAM = ExactParam()`.

| Comparison | Largest absolute difference |
|---|---|
| pycycle vs R exact solver, all 20 components | of order 10⁻¹³ |
| pycycle vs R default solver, PC1 and PC2 | of order 10⁻¹⁴ |
| pycycle vs R default solver, all 20 components | of order 10⁻⁵ |
| `run_pca_cc_genes`, PC1 and PC2 | of order 10⁻¹⁴ |
| `run_pca_cc_genes`, all 20 components | of order 10⁻⁵ |
| `run_pca_cc_genes`, genes retained | identical |

The last line measures the approximation error of IRLBA in R, not a
discrepancy in pycycle: pycycle and R's exact solver agree on all components.
The two leading components, which are the ones used as a reference embedding,
agree to round-off in every comparison. The selection of the most variable
genes, and its order, is identical.

### Signs of the components

The sign of a principal component is arbitrary in any implementation, and in
R it is not even stable: because the solver starts from a random vector,
repeating `run_pca_cc_genes(neurosphere_example)` under different seeds flips
the signs of the leading components.

| `set.seed` | 100 | 1 | 2 | 3 | 42 | 2022 | 7 | 99 |
|---|---|---|---|---|---|---|---|---|
| sign of PC1 relative to seed 100 | + | − | + | − | + | + | + | − |
| sign of PC2 relative to seed 100 | + | + | − | + | + | − | + | − |

A flipped PC1 or PC2 reverses the direction of θ computed on that reference.
No port can therefore "match R" in sign, and the tests align signs with the
reference run before comparing. After alignment, θ on the re-learned reference
agrees with R to round-off (last rows of the table above). pycycle's exact
solver is deterministic for a given LAPACK, which removes the seed dependence
but not the arbitrariness: on this dataset its PC1 has the opposite sign to
R's run with seed 100. The [tutorial](tutorial.md#learning-a-new-reference)
shows how to orient a new reference, following the tricycle authors' advice to
check the direction of θ whenever a reference is learned.

## What is not covered

* **Rendering of plots.** ggplot2 and matplotlib draw differently. The data
  behind each plot are validated (loess curves, density curves, colours); the
  images are tested only for being produced without error and with the
  expected elements.
* **Other datasets.** The reference set uses the example data of the R
  package, covering both samples and all code paths listed above. Because the
  operations are deterministic linear algebra, agreement does not depend on
  the dataset, but if you want direct evidence on your own data, the generator
  script is short and easily pointed at another `SingleCellExperiment`.
* **Annotation versions.** When gene identifiers are translated through an
  annotation database, results depend on the database release, in R as in
  Python. The tests fix the release recorded in the manifest.

## Regenerating the reference

You need R with Bioconductor tricycle. The conda environment in
`tools/r_reference/environment.yml` provides it:

```bash
micromamba create -f tools/r_reference/environment.yml
micromamba run -n pycycle-r-reference Rscript tools/r_reference/generate_reference.R
pytest -m regression
python tools/r_reference/parity_report.py > docs/_generated/parity.md
```

To test against a reference in another location, without touching the
committed fixtures:

```bash
Rscript tools/r_reference/generate_reference.R /tmp/r_reference
PYCYCLE_R_REFERENCE_DIR=/tmp/r_reference pytest -m regression
```

The versions behind the committed fixtures are recorded in
`tests/fixtures/r_reference/manifest.json` and printed at the top of the table
above. `tools/r_reference/README.md` describes the scripts in detail.
