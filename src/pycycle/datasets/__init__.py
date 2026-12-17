"""Datasets bundled with pycycle.

Everything in this module is a lossless conversion of the data objects shipped
with the original R/Bioconductor package *tricycle* (Zheng et al., 2022); see
``NOTICE.md`` and :doc:`/data` for provenance.

=================================  ==========================================
pycycle                            tricycle (R)
=================================  ==========================================
:func:`neuro_ref`                  ``data(neuroRef)``
:func:`revelio_gene_list`          ``data(RevelioGeneList)``
:func:`neurosphere_example`        ``data(neurosphere_example)``
:func:`go_cell_cycle_genes`        ``AnnotationDbi::select(org.*.eg.db, "GO:0007049", ...)``
:func:`ensembl_to_symbol`          ``AnnotationDbi::mapIds(org.*.eg.db, ...)``
=================================  ==========================================
"""

from ._loaders import (
    data_manifest,
    ensembl_to_symbol,
    go_cell_cycle_genes,
    neuro_ref,
    neurosphere_example,
    revelio_gene_list,
)

__all__ = [
    "data_manifest",
    "ensembl_to_symbol",
    "go_cell_cycle_genes",
    "neuro_ref",
    "neurosphere_example",
    "revelio_gene_list",
]
