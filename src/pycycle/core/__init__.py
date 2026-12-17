"""Array-level implementations of the tricycle algorithms.

The functions in :mod:`pycycle.core` operate on plain NumPy / SciPy / pandas
objects and know nothing about :class:`~anndata.AnnData`. They are the
numerical heart of the package: every one of them is a line-by-line port of
the corresponding internal R function of tricycle (Zheng et al., 2022) and is
covered by regression tests against output of the R package.

Most users should prefer the high-level functions exported from the top-level
:mod:`pycycle` namespace. Use :mod:`pycycle.core` when building new methods on
top of the tricycle primitives.

.. note::
   Expression matrices are **cells x genes** throughout pycycle (the
   AnnData / scikit-learn convention), i.e. the transpose of the genes x cells
   layout used in R.
"""

from .circular import circular_correlation, vonmises_density
from .loess import LoessFit, PeriodicLoessFit, loess_fit, periodic_loess
from .pca import PCAResult, pca_top_variable
from .position import cycle_position
from .projection import calc_projection, reference_rotation
from .stage import schwabe_stage

__all__ = [
    "LoessFit",
    "PCAResult",
    "PeriodicLoessFit",
    "calc_projection",
    "circular_correlation",
    "cycle_position",
    "loess_fit",
    "pca_top_variable",
    "periodic_loess",
    "reference_rotation",
    "schwabe_stage",
    "vonmises_density",
]
