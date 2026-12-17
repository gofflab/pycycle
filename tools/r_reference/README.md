# R reference tooling

Scripts that connect pycycle to the original R/Bioconductor package
[tricycle](https://bioconductor.org/packages/tricycle) (Zheng et al. 2022).
They are needed only by maintainers: users and the default test run rely on
the files these scripts produce, which are committed to the repository.

| Script | Reads | Writes |
|---|---|---|
| `export_package_data.R` | the data objects of the installed R package (`neuroRef`, `neurosphere_example`, `RevelioGeneList`) | plain-text export in a scratch directory |
| `build_package_data.py` | that export | `src/pycycle/datasets/data/` and its `MANIFEST.json` |
| `export_annotation.R` | `org.Mm.eg.db`, `org.Hs.eg.db` | `src/pycycle/datasets/data/annotation/` |
| `generate_reference.R` | the installed R package | `tests/fixtures/r_reference/` (CSV tables and `manifest.json`) |
| `parity_report.py` | the fixtures, and pycycle | a Markdown table of measured differences (`docs/_generated/parity.md`) |

## Environment

```bash
micromamba create -f tools/r_reference/environment.yml
micromamba activate pycycle-r-reference
```

Any R installation with Bioconductor tricycle works; the conda environment is
simply a reproducible way to get one. All commands below are run from the
repository root.

## Regenerating the regression reference

```bash
Rscript tools/r_reference/generate_reference.R            # into tests/fixtures/r_reference
pytest -m regression
python tools/r_reference/parity_report.py > docs/_generated/parity.md
```

Pass a directory to write elsewhere, and point the tests at it with
`PYCYCLE_R_REFERENCE_DIR`:

```bash
Rscript tools/r_reference/generate_reference.R /tmp/r_reference
PYCYCLE_R_REFERENCE_DIR=/tmp/r_reference pytest -m regression
```

Notes on the generator:

* Every table is written with `%.17g`, which round-trips IEEE doubles exactly.
* `manifest.json` records the R call behind each table and the versions of R
  and of the packages involved. Tests read file names from the manifest.
* Cases that need `org.Mm.eg.db` or `org.Hs.eg.db` are generated only if those
  packages are installed. Otherwise they are listed under `skipped` in the
  manifest, and the corresponding tests skip, citing the reason.
* `run_pca_cc_genes` in R uses a randomly initialised approximate solver. The
  generator calls `set.seed(100)` first and also writes the result of the exact
  solver (`BiocSingular::ExactParam()`), so both can be compared.
* Adding a case: compute it in the generator, register it with `write_case`,
  and add a test in `tests/regression`. Keep inputs derivable from
  `neurosphere_example` so the Python side can reconstruct them.

## Rebuilding the bundled data

Needed only when the data objects of the R package change, or to move the
annotation snapshots to a newer Bioconductor release.

```bash
Rscript tools/r_reference/export_package_data.R /tmp/tricycle_export
python tools/r_reference/build_package_data.py /tmp/tricycle_export
Rscript tools/r_reference/export_annotation.R
python tools/r_reference/build_package_data.py --manifest-only
```

Then regenerate the reference, run the whole test suite and review the diff.
