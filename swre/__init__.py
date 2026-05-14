"""swre — depth- and width-averaged 1D shallow water solver."""

from __future__ import annotations

from .domain import Domain
from .model import ShallowWaterModel

__all__ = ["Domain", "ShallowWaterModel"]
__version__ = "0.1.0"
