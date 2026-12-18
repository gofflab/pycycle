#!/usr/bin/env python
"""Build the data files bundled with pycycle from an export of tricycle's data.

Converts the tables written by ``export_package_data.R`` into the files under
``src/pycycle/datasets/data``.

Usage::

    Rscript tools/r_reference/export_package_data.R /tmp/tricycle_export
    python tools/r_reference/build_package_data.py /tmp/tricycle_export

After the annotation snapshots have been (re)written by
``export_annotation.R``, refresh the digests without rebuilding the data::

    python tools/r_reference/build_package_data.py --manifest-only

The conversion is lossless: every double is written by R with 17 significant
digits and stored here as float64 (``.npz``) or with ``repr`` precision
(``.csv``). ``MANIFEST.json`` records SHA-256 digests and provenance so that
the test-suite can detect accidental modification of the bundled data.
"""

from __future__ import annotations

import hashlib
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

REPO = Path(__file__).resolve().parents[2]
DATA_DIR = REPO / "src" / "pycycle" / "datasets" / "data"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _read_triplets(path: Path, shape: tuple[int, int]) -> sparse.csr_matrix:
    """Read a genes x cells triplet table and return a cells x genes CSR matrix."""
    # The values must be converted exactly: a CSV parser that is accurate only
    # to about one ulp would silently alter the data.
    trip = pd.read_csv(path, dtype=str)
    value = np.array([float(v) for v in trip["value"]], dtype=np.float64)
    gene = trip["gene"].to_numpy(dtype=np.int64)
    cell = trip["cell"].to_numpy(dtype=np.int64)
    n_genes, n_cells = shape
    mat = sparse.coo_matrix(
        (value, (cell, gene)),
        shape=(n_cells, n_genes),
    ).tocsr()
    mat.sort_indices()
    return mat


def main(export_dir: str) -> None:
    src = Path(export_dir)
    DATA_DIR.mkdir(parents=True, exist_ok=True)

    # --- neuroRef: keep text so the reference is diffable and human-readable.
    ref = pd.read_csv(src / "neuroRef.csv", dtype=str)
    assert list(ref.columns) == ["id", "pc1.rot", "pc2.rot", "ensembl", "symbol", "SYMBOL"]
    assert len(ref) == 500
    out = DATA_DIR / "neuroRef.csv"
    ref.to_csv(out, index=False, lineterminator="\n")

    # --- RevelioGeneList
    with open(src / "RevelioGeneList.json") as fh:
        revelio = json.load(fh)
    assert list(revelio) == ["G1.S", "S", "G2", "G2.M", "M.G1"]
    out = DATA_DIR / "RevelioGeneList.json"
    out.write_text(json.dumps(revelio, indent=1) + "\n")

    # --- neurosphere_example
    obs = pd.read_csv(src / "neurosphere_example_obs.csv", dtype=str)
    var = pd.read_csv(src / "neurosphere_example_var.csv", dtype=str)
    shape = (len(var), len(obs))
    assert shape == (1500, 400)
    ex_dir = DATA_DIR / "neurosphere_example"
    ex_dir.mkdir(exist_ok=True)
    obs.to_csv(ex_dir / "obs.csv", index=False, lineterminator="\n")
    var.to_csv(ex_dir / "var.csv", index=False, lineterminator="\n")
    for assay in ("logcounts", "counts"):
        mat = _read_triplets(src / f"neurosphere_example_{assay}.csv", shape)
        out = ex_dir / f"{assay}.npz"
        sparse.save_npz(out, mat, compressed=True)

    shutil.copyfile(src / "provenance.json", DATA_DIR / "provenance.json")
    write_manifest()


def write_manifest() -> None:
    """Record provenance and the digest of every bundled data file."""
    provenance = json.loads((DATA_DIR / "provenance.json").read_text())
    annotation = DATA_DIR / "annotation" / "provenance.json"
    if annotation.is_file():
        provenance["annotation"] = json.loads(annotation.read_text())
    excluded = {DATA_DIR / "MANIFEST.json", DATA_DIR / "provenance.json", annotation}
    files = sorted(p for p in DATA_DIR.rglob("*") if p.is_file() and p not in excluded)
    manifest = {
        "provenance": provenance,
        "files": {p.relative_to(DATA_DIR).as_posix(): _sha256(p) for p in files},
    }
    (DATA_DIR / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n")
    for p in files:
        print(f"{p.relative_to(REPO)}  {p.stat().st_size / 1024:.1f} kB")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    if sys.argv[1] == "--manifest-only":
        write_manifest()
    else:
        main(sys.argv[1])
