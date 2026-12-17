"""Argument validation shared across the package."""

from __future__ import annotations

from ._constants import GENE_TYPES, SPECIES


def check_species(species: str) -> str:
    """Normalise and validate a ``species`` argument (``"mouse"`` or ``"human"``)."""
    value = str(species).lower()
    if value not in SPECIES:
        raise ValueError(f"species must be one of {SPECIES}, got {species!r}.")
    return value


def check_gene_type(gene_type: str) -> str:
    """Normalise and validate a ``gene_type`` argument.

    Accepts the R spellings ``"ENSEMBL"`` / ``"SYMBOL"`` in any letter case.
    """
    value = str(gene_type).lower()
    if value not in GENE_TYPES:
        raise ValueError(f"gene_type must be one of {GENE_TYPES}, got {gene_type!r}.")
    return value
