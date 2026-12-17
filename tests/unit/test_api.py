"""Public API surface."""

from __future__ import annotations

import re

import pycycle as pc

R_EXPORTS = {
    "circle_scale_legend",
    "diagnose_totalumi",
    "estimate_Schwabe_stage",
    "estimate_cycle_position",
    "fit_periodic_loess",
    "plot_ccposition_den",
    "plot_emb_circle_scale",
    "project_cycle_space",
    "run_pca_cc_genes",
}


def test_version_is_pep440():
    assert re.fullmatch(r"\d+\.\d+\.\d+([a-z]+\d+)?(\.dev\d+)?", pc.__version__)


def test_every_r_export_has_a_counterpart():
    """All nine functions exported by tricycle's NAMESPACE exist in pycycle."""
    for name in R_EXPORTS:
        assert callable(getattr(pc, name)), name


def test_all_is_unique_and_resolvable():
    assert len(pc.__all__) == len(set(pc.__all__))
    for name in pc.__all__:
        assert hasattr(pc, name), name


def test_schwabe_alias():
    assert pc.estimate_Schwabe_stage is pc.estimate_schwabe_stage


def test_subpackage_exports():
    for module in (pc.tl, pc.pl, pc.core, pc.datasets):
        for name in module.__all__:
            assert hasattr(module, name), f"{module.__name__}.{name}"


def test_default_keys_match_r_names():
    assert pc.EMBEDDING_KEY == "tricycleEmbedding"
    assert pc.POSITION_KEY == "tricyclePosition"
    assert pc.STAGE_KEY == "CCStage"


def test_public_callables_are_documented():
    for module in (pc, pc.tl, pc.pl, pc.core, pc.datasets):
        for name in module.__all__:
            obj = getattr(module, name)
            if callable(obj):
                assert obj.__doc__ and obj.__doc__.strip(), f"{module.__name__}.{name}"
