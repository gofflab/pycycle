"""pycycle: a Python port of tricycle.

*tricycle* (Transferable Representation and Inference of Cell Cycle) infers a
continuous cell cycle position for every cell of a single-cell RNA-seq dataset
by projecting the data into a pre-learned cell cycle embedding.

**The method, the reference embedding and the original R/Bioconductor package
are the work of Shijie C. Zheng, Genevieve Stein-O'Brien, Jonathan J. Augustin,
Jared Slosberg, Giovanni A. Carosso, Briana Winer, Gloria Shin, Hans T.
Bjornsson, Loyal A. Goff and Kasper D. Hansen.** pycycle is a faithful
re-implementation of that package for the Python / AnnData ecosystem; it adds
no new methodology. If you use pycycle, please cite the original publication:

    Zheng SC, Stein-O'Brien G, Augustin JJ, Slosberg J, Carosso GA, Winer B,
    Shin G, Bjornsson HT, Goff LA, Hansen KD. *Universal prediction of cell
    cycle position using transfer learning.* Genome Biology 23, 41 (2022).
    https://doi.org/10.1186/s13059-021-02581-y

The public API mirrors the exported functions of the R package:

=================================  ====================================
pycycle                            tricycle (R)
=================================  ====================================
:func:`project_cycle_space`        ``project_cycle_space``
:func:`estimate_cycle_position`    ``estimate_cycle_position``
:func:`estimate_schwabe_stage`     ``estimate_Schwabe_stage``
:func:`fit_periodic_loess`         ``fit_periodic_loess``
:func:`diagnose_totalumi`          ``diagnose_totalumi``
:func:`run_pca_cc_genes`           ``run_pca_cc_genes``
:func:`plot_emb_circle_scale`      ``plot_emb_circle_scale``
:func:`plot_ccposition_den`        ``plot_ccposition_den``
:func:`circle_scale_legend`        ``circle_scale_legend``
=================================  ====================================

Sub-packages
------------
:mod:`pycycle.tl`
    Analysis functions (AnnData or array input).
:mod:`pycycle.pl`
    Plotting functions (matplotlib).
:mod:`pycycle.core`
    Array-level algorithms, for building new methods.
:mod:`pycycle.datasets`
    The reference and example data of the R package.
"""

from . import core, datasets, exceptions, pl, tl
from ._constants import CYCLIC_PALETTE, EMBEDDING_KEY, POSITION_KEY, STAGE_KEY
from ._version import __version__
from .core import PeriodicLoessFit, circular_correlation
from .pl import circle_scale_legend, plot_ccposition_den, plot_emb_circle_scale
from .tl import (
    TotalUMIDiagnosis,
    ccposition_density,
    diagnose_totalumi,
    estimate_cycle_position,
    estimate_schwabe_stage,
    fit_periodic_loess,
    get_rotation,
    project_cycle_space,
    run_pca_cc_genes,
)

#: Alias with the exact capitalisation of the R function name.
estimate_Schwabe_stage = estimate_schwabe_stage

__all__ = [
    "CYCLIC_PALETTE",
    "EMBEDDING_KEY",
    "POSITION_KEY",
    "STAGE_KEY",
    "PeriodicLoessFit",
    "TotalUMIDiagnosis",
    "__version__",
    "ccposition_density",
    "circle_scale_legend",
    "circular_correlation",
    "core",
    "datasets",
    "diagnose_totalumi",
    "estimate_Schwabe_stage",
    "estimate_cycle_position",
    "estimate_schwabe_stage",
    "exceptions",
    "fit_periodic_loess",
    "get_rotation",
    "pl",
    "plot_ccposition_den",
    "plot_emb_circle_scale",
    "project_cycle_space",
    "run_pca_cc_genes",
    "tl",
]
