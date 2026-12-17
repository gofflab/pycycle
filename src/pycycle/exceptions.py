"""Warning categories raised by pycycle."""

from __future__ import annotations


class PycycleWarning(UserWarning):
    """Base class for all warnings emitted by pycycle."""


class DiagnosticWarning(PycycleWarning):
    """A diagnostic check suggests that the inferred positions may be unreliable.

    Emitted by :func:`pycycle.diagnose_totalumi`, mirroring the ``warning()``
    calls of the R implementation.
    """


class StageAssignmentWarning(PycycleWarning):
    """Too few informative marker genes for a Schwabe stage within a batch."""
