"""Plotting functions (matplotlib).

Counterparts of the ggplot2-based visualisations of tricycle (Zheng et al.,
2022). The figures are designed to convey the same information as the R
originals, not to be pixel-identical.

All functions here are also available from the top-level :mod:`pycycle`
namespace.
"""

from ._density import plot_ccposition_den
from ._embedding import plot_emb_circle_scale
from ._legend import circle_scale_legend
from ._palettes import cyclic_cmap, cyclic_colors

__all__ = [
    "circle_scale_legend",
    "cyclic_cmap",
    "cyclic_colors",
    "plot_ccposition_den",
    "plot_emb_circle_scale",
]
