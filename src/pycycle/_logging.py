"""Logging helpers.

The R package reports progress with ``message()``. pycycle routes the same
information through the standard :mod:`logging` module on the ``"pycycle"``
logger at ``INFO`` level, so it is silent by default and trivially enabled::

    import logging
    logging.basicConfig(level=logging.INFO)
"""

from __future__ import annotations

import logging

logger = logging.getLogger("pycycle")
logger.addHandler(logging.NullHandler())
