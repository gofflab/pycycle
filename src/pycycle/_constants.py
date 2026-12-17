"""Package-wide constants.

The default keys deliberately mirror the names used by the R/Bioconductor
package so that objects converted between ``SingleCellExperiment`` and
``AnnData`` keep working with either implementation.
"""

from __future__ import annotations

from typing import Final

#: ``adata.obsm`` key of the cell cycle embedding (R: ``reducedDim(x, "tricycleEmbedding")``).
EMBEDDING_KEY: Final = "tricycleEmbedding"
#: ``adata.obs`` key of the cell cycle position θ (R: ``x$tricyclePosition``).
POSITION_KEY: Final = "tricyclePosition"
#: ``adata.obs`` key of the discrete Schwabe stage (R: ``x$CCStage``).
STAGE_KEY: Final = "CCStage"
#: ``adata.obsm`` key used by :func:`pycycle.run_pca_cc_genes` (R: ``reducedDim(x, "PCA")``).
PCA_KEY: Final = "PCA"

#: Gene Ontology term used to select cell cycle genes when learning a new reference.
GO_CELL_CYCLE: Final = "GO:0007049"

#: Cyclic colour palette used by tricycle; the first and last colours nearly coincide.
CYCLIC_PALETTE: Final[tuple[str, ...]] = (
    "#2E22EA",
    "#9E3DFB",
    "#F86BE2",
    "#FCCE7B",
    "#C4E416",
    "#4BBA0F",
    "#447D87",
    "#2C24E9",
)

#: RColorBrewer ``Set1`` (qualitative), used for stratified density plots.
SET1_PALETTE: Final[tuple[str, ...]] = (
    "#E41A1C",
    "#377EB8",
    "#4DAF4A",
    "#984EA3",
    "#FF7F00",
    "#FFFF33",
    "#A65628",
    "#F781BF",
    "#999999",
)

SPECIES: Final = ("mouse", "human")
GENE_TYPES: Final = ("ensembl", "symbol")

TWO_PI: Final = 6.283185307179586  # 2 * math.pi
