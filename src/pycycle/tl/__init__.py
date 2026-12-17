"""Tools: the user-facing analysis functions of pycycle.

Each function is the Python counterpart of the exported R function of the
same name in tricycle (Zheng et al., 2022) and accepts either an
:class:`~anndata.AnnData` (results are stored in the object, as with a
``SingleCellExperiment`` in R) or plain matrices (results are returned).

All functions here are also available from the top-level :mod:`pycycle`
namespace.
"""

from ._density import ccposition_density
from ._diagnose import TotalUMIDiagnosis, diagnose_totalumi
from ._loess import fit_periodic_loess
from ._pca import run_pca_cc_genes
from ._position import estimate_cycle_position
from ._project import get_rotation, project_cycle_space
from ._stage import estimate_schwabe_stage

__all__ = [
    "TotalUMIDiagnosis",
    "ccposition_density",
    "diagnose_totalumi",
    "estimate_cycle_position",
    "estimate_schwabe_stage",
    "fit_periodic_loess",
    "get_rotation",
    "project_cycle_space",
    "run_pca_cc_genes",
]
