"""Domain definition for the 1D shallow-water river-estuary model.

The :class:`Domain` class holds all geometric parameters (along-channel
coordinate, channel width, bathymetry) and physical constants (gravity,
bottom drag) required to construct a :class:`~swre.model.ShallowWaterModel`.

Grid convention
---------------
The solver uses a staggered Arakawa C-grid (ROMS-style):

* **eta-points** (outside): hold thickness ``h``, bathymetry ``H``,
  width ``W``, position ``x``.
* **u-points** (interior): hold velocity ``u``, staggered between eta-points.

If there are ``N`` eta-points there are ``N-1`` u-points.

Sign convention
---------------
``H`` is bed elevation **positive up**, measured relative to a fixed datum
(mean sea level at the ocean mouth). The free-surface elevation relative
to the datum is ``h + H``. ``H_mouth`` is the mean water depth at the
ocean end and is used to define the sea-level anomaly in the radiation
boundary condition.

``h`` is the water column thickness (always positive).
"""

from __future__ import annotations

from dataclasses import dataclass, field, asdict
from pathlib import Path
from typing import Optional

import numpy as np
import xarray as xr
import yaml


@dataclass
class Domain:
    """1D river-estuary domain.

    Parameters
    ----------
    x : np.ndarray
        Along-channel coordinate on eta-points [m]. Must be uniformly spaced.
    W : np.ndarray
        Channel width on eta-points [m]. Same length as ``x``.
    H : np.ndarray
        Bed elevation on eta-points [m, positive up], same length as ``x``.
        At the ocean end, ``H`` should approach ``-H_mouth`` so that the
        rest free surface (``h+H``) is approximately the datum (zero).
    H_mouth : float
        Mean water depth at the ocean (downstream) end [m]. Used in the
        Flather radiation boundary condition.
    g : float
        Gravitational acceleration [m s\u207b\u00b2]. Default 9.81.
    cd : float
        Quadratic bottom drag coefficient [-]. Default 1e-3.
    name : str
        Optional human-readable identifier.
    """

    x: np.ndarray
    W: np.ndarray
    H: np.ndarray
    H_mouth: float
    g: float = 9.81
    cd: float = 1e-3
    name: str = "river-estuary"

    # Derived (filled in __post_init__)
    dx: float = field(init=False, repr=False)
    slope_river: float = field(init=False, repr=False)

    def __post_init__(self) -> None:
        self.x = np.asarray(self.x, dtype=float)
        self.W = np.asarray(self.W, dtype=float)
        self.H = np.asarray(self.H, dtype=float)

        if self.x.ndim != 1:
            raise ValueError("x must be 1-D")
        if not (self.x.shape == self.W.shape == self.H.shape):
            raise ValueError("x, W, H must have the same shape")
        if self.x.size < 4:
            raise ValueError("Need at least 4 grid points")
        if not np.isfinite(self.x).all():
            raise ValueError("All x coordinates must be finite")
        if not np.isfinite(self.W).all():
            raise ValueError("All channel widths W must be finite")
        if not np.isfinite(self.H).all():
            raise ValueError("All bed elevations H must be finite")

        diffs = np.diff(self.x)
        self.dx = float(np.mean(diffs))
        if not np.allclose(diffs, self.dx, rtol=1e-6, atol=1e-9):
            raise ValueError("Grid spacing along x must be uniform")
        if self.dx <= 0:
            raise ValueError("Grid must be ordered with increasing x; "
                             "the upstream/river end is at x=0.")

        if np.any(self.W <= 0):
            raise ValueError("All channel widths W must be positive")
        if self.H_mouth <= 0:
            raise ValueError("H_mouth must be positive")
        if not np.isfinite(self.H_mouth):
            raise ValueError("H_mouth must be finite")
        if not np.isfinite(self.g) or self.g <= 0:
            raise ValueError("g must be a positive finite number")
        if not np.isfinite(self.cd) or self.cd <= 0:
            raise ValueError("cd must be a positive finite number")

        # River slope at the upstream end (used for Manning balance BC).
        # H is positive up, the river is at x=0, so H[0] > H[1] gives a
        # positive slope (downhill toward the ocean).
        self.slope_river = float((self.H[0] - self.H[1]) / self.dx)
        if self.slope_river <= 0:
            raise ValueError(
                "River slope at upstream end must be positive (H must "
                "decrease with x near x=0). Got "
                f"slope = {self.slope_river:.3e}."
            )

    # ------------------------------------------------------------------
    # Staggered-grid helpers
    # ------------------------------------------------------------------
    @property
    def xu(self) -> np.ndarray:
        """Along-channel coordinate on u-points [m] (length N-1)."""
        return 0.5 * (self.x[:-1] + self.x[1:])

    @property
    def Wu(self) -> np.ndarray:
        """Channel width on u-points [m] (length N-1)."""
        return 0.5 * (self.W[:-1] + self.W[1:])

    @property
    def Hu(self) -> np.ndarray:
        """Bed elevation on u-points [m, positive up] (length N-1)."""
        return 0.5 * (self.H[:-1] + self.H[1:])

    @property
    def N(self) -> int:
        """Number of eta-points."""
        return self.x.size

    # ------------------------------------------------------------------
    # Convenience constructor for the canonical river-estuary geometry
    # ------------------------------------------------------------------
    @classmethod
    def river_estuary(
        cls,
        L: float,
        dx: float,
        H_mouth: float,
        W_estuary: float,
        W_river: float,
        river_slope: float,
        transition_x: Optional[float] = None,
        transition_scale: Optional[float] = None,
        g: float = 9.81,
        cd: float = 1e-3,
        name: str = "river-estuary",
    ) -> "Domain":
        """Build a canonical river-estuary domain.

        The domain runs from ``x=0`` (river / upstream end) to ``x=L``
        (ocean / downstream end). Width transitions smoothly from
        ``W_river`` upstream to ``W_estuary`` downstream via a ``tanh``
        profile centred at ``transition_x``. Bathymetry consists of a
        sloping river reach (``river_slope``) blended into a flat estuary
        of mean depth ``H_mouth``.

        Parameters
        ----------
        L : float
            Total domain length [m].
        dx : float
            Uniform grid spacing on eta-points [m].
        H_mouth : float
            Mean depth at the ocean end [m].
        W_estuary, W_river : float
            Estuary and river widths [m].
        river_slope : float
            Bed slope of the river reach [-]. Must be positive.
        transition_x : float, optional
            Centre of the river\u2192estuary transition [m]. Default ``L/3``.
        transition_scale : float, optional
            Length scale of the transition [m]. Default ``L/15``.
        g, cd : float
            Physical constants (see class docstring).
        name : str
            Domain identifier.

        Returns
        -------
        Domain
        """
        if transition_x is None:
            transition_x = L / 3.0
        if transition_scale is None:
            transition_scale = L / 15.0
        if river_slope <= 0:
            raise ValueError("river_slope must be positive")

        # Eta-point grid (one extra point so [0, dx, 2dx, ..., L]).
        x = np.arange(0.0, L + 0.5 * dx, dx)

        # Smooth tanh width transition: W(x=0) ~ W_river, W(x=L) ~ W_estuary.
        s = np.tanh((x - transition_x) / transition_scale)
        W = W_river + (W_estuary - W_river) * 0.5 * (1.0 + s)

        # Bathymetry: linearly sloping river reach upstream of the
        # transition, flat ocean of depth H_mouth downstream.
        # Build raw river bed elevation rising at `river_slope` upstream
        # of `transition_x`, then take the maximum with the estuary bed
        # (-H_mouth) to get a smooth profile that levels off downstream.
        H_river = -H_mouth + river_slope * (transition_x - x)
        H = np.maximum(H_river, -H_mouth)

        # Smooth the bed corner where the slope joins the flat estuary
        # using a few passes of a 1-2-1 filter on the interior.
        for _ in range(200):
            H[1:-1] = H[1:-1] + 0.1 * (H[2:] - 2.0 * H[1:-1] + H[:-2])

        return cls(
            x=x, W=W, H=H, H_mouth=H_mouth, g=g, cd=cd, name=name,
        )

    # ------------------------------------------------------------------
    # Configuration I/O (YAML)
    # ------------------------------------------------------------------
    def to_yaml(self, path: str | Path) -> None:
        """Save the domain definition to a YAML configuration file.

        The arrays ``x``, ``W``, ``H`` are stored as plain lists; for
        large grids prefer :meth:`~swre.model.ShallowWaterModel.to_netcdf`
        on model output instead.
        """
        cfg = {
            "x": self.x.tolist(),
            "W": self.W.tolist(),
            "H": self.H.tolist(),
            "H_mouth": float(self.H_mouth),
            "g": float(self.g),
            "cd": float(self.cd),
            "name": self.name,
        }
        with open(path, "w") as f:
            yaml.safe_dump(cfg, f, sort_keys=False)

    @classmethod
    def from_yaml(cls, path: str | Path) -> "Domain":
        """Load a domain previously saved with :meth:`to_yaml`."""
        with open(path) as f:
            cfg = yaml.safe_load(f)
        return cls(
            x=np.asarray(cfg["x"], dtype=float),
            W=np.asarray(cfg["W"], dtype=float),
            H=np.asarray(cfg["H"], dtype=float),
            H_mouth=float(cfg["H_mouth"]),
            g=float(cfg.get("g", 9.81)),
            cd=float(cfg.get("cd", 1e-3)),
            name=str(cfg.get("name", "river-estuary")),
        )

    def to_dataset(self) -> xr.Dataset:
        """Return the geometry as an :class:`xarray.Dataset`."""
        return xr.Dataset(
            data_vars=dict(
                W=(["x"], self.W),
                H=(["x"], self.H),
                Wu=(["xu"], self.Wu),
                Hu=(["xu"], self.Hu),
            ),
            coords=dict(x=self.x, xu=self.xu),
            attrs=dict(
                name=self.name,
                description="swre 1D river-estuary domain",
                H_mouth=self.H_mouth,
                g=self.g,
                cd=self.cd,
                dx=self.dx,
                slope_river=self.slope_river,
            ),
        )
