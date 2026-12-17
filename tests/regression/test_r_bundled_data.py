"""The bundled data are the data of the R package, and the fixtures are sane."""

from __future__ import annotations

import hashlib
from importlib import resources

import numpy as np
import pytest

import pycycle as pc

pytestmark = pytest.mark.regression


def test_manifest_records_r_environment(r_ref):
    packages = r_ref.manifest["packages"]
    assert packages["tricycle"], "tricycle version must be recorded"
    assert r_ref.manifest["r_version"].startswith("R version")
    assert r_ref.manifest["number_format"] == "%.17g"


def test_all_reference_files_exist(r_ref):
    for name, case in r_ref.cases.items():
        assert (r_ref.directory / case["file"]).is_file(), name


def test_bundled_data_digests():
    """Bundled files are byte-identical to what was exported from R."""
    manifest = pc.datasets.data_manifest()
    root = resources.files("pycycle.datasets").joinpath("data")
    assert manifest["provenance"]["tricycle_version"]
    for rel, digest in manifest["files"].items():
        path = root.joinpath(*rel.split("/"))
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest, rel


def test_bundled_data_and_fixtures_share_tricycle_version(r_ref):
    data_version = pc.datasets.data_manifest()["provenance"]["tricycle_version"]
    assert data_version == r_ref.manifest["packages"]["tricycle"]


def test_neuro_ref_matches_r_rotation(r_ref):
    expected = r_ref.matrix("projection_default_rotation")
    ref = pc.datasets.neuro_ref().set_index("ensembl")
    np.testing.assert_array_equal(
        ref.loc[expected.index, ["pc1.rot", "pc2.rot"]].to_numpy(), expected.to_numpy()
    )


def test_example_cells_match_r(adata, r_ref):
    assert list(adata.obs_names) == r_ref.table("position")["cell"].tolist()


def test_annotation_snapshots_share_org_db_versions(r_ref):
    """The bundled annotation comes from the org.db releases R used for the reference."""
    annotation = pc.datasets.data_manifest()["provenance"]["annotation"]
    packages = r_ref.manifest["packages"]
    for species, package in (("mouse", "org.Mm.eg.db"), ("human", "org.Hs.eg.db")):
        if packages.get(package) is None:
            pytest.skip(f"{package} was not installed when the reference was generated")
        assert annotation[species]["version"] == packages[package]


def test_go_cell_cycle_snapshot_matches_r(adata, r_ref):
    """Genes selected through the GO snapshot are those R selects through org.Mm.eg.db."""
    expected = r_ref.table("pca_cc_genes_subset")["gene"].tolist()
    go = set(pc.datasets.go_cell_cycle_genes("mouse"))
    assert [g for g in adata.var_names if g in go] == expected
