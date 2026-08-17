"""Numerical solver for the depth- and width-averaged 1D shallow-water
equations.

The :class:`ShallowWaterModel` class wraps a :class:`~swre.domain.Domain`
and provides:

* :meth:`step` — advance the state by ``N`` timesteps.
* :meth:`run` — convenience wrapper that builds an output
  :class:`xarray.Dataset` and integrates over a target physical duration.
* :meth:`to_netcdf` / :meth:`from_netcdf` — persist results.
* :meth:`plot_snapshot`, :meth:`plot_snapshot_interactive`,
  :meth:`plot_hovmoller` — quick-look plots.

Equations
---------
Depth- and width-averaged shallow water (e.g. Cushman-Roisin & Beckers
2011, Ch. 9):

.. math::

    \\frac{\\partial u}{\\partial t}
        + u \\frac{\\partial u}{\\partial x}
        = -g \\frac{\\partial \\eta}{\\partial x}
          - \\frac{c_d |u| u}{h}
          + \\nu \\frac{\\partial^2 u}{\\partial x^2}

.. math::

    \\frac{\\partial h}{\\partial t}
        = -\\frac{1}{W} \\frac{\\partial (u h W)}{\\partial x}

where :math:`\\eta = h + H` is the free-surface elevation and :math:`H` is
the bed elevation positive up. The advection term is implemented in
conservative flux form, :math:`\\partial(u^2/2)/\\partial x`.

Boundary conditions
-------------------
Upstream (river): a Manning balance fixes the steady-state depth and
velocity for a given discharge ``Q``:

.. math::

    h_0 = \\left( \\frac{c_d Q^2}{g\\, S\\, W^2} \\right)^{1/3}, \\qquad
    u_0 = \\frac{Q}{h_0 W}

where ``S`` is the bed slope at the river end.

Downstream (ocean): a Flather/Chapman radiation condition lets outgoing
waves leave the domain while clamping the surface to a prescribed tide:

.. math::

    u_{N-1} = \\sqrt{g/\\bar h} \\; (\\eta_{N-1} - \\eta_{\\rm tide}(t))

with :math:`\\eta_{N-1} = h_{N-2} + \\bar H_{N-1}` the sea-level anomaly
at the boundary u-point (here ``H`` is bed elevation positive up
relative to a datum at the rest free surface, so ``h + H`` is the
elevation anomaly directly). The thickness at the very last eta-point
is filled by a zero-gradient extrapolation (``h[-1] = h[-2]``).
"""

from __future__ import annotations

from pathlib import Path
from typing import Callable, Optional

import numpy as np
import xarray as xr
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.widgets import Slider

from .domain import Domain


ForcingFn = Callable[[float], float]


class ShallowWaterModel:
    """1D depth- and width-averaged shallow water solver.

    Parameters
    ----------
    domain : Domain
        Geometry and physical constants.
    nu : float
        Constant horizontal eddy viscosity for momentum diffusion
        [m\u00b2 s\u207b\u00b9]. Defaults to ``1.0``, which on a 100 m grid
        corresponds to a friction velocity of roughly 1 cm s\u207b\u00b9 and
        is enough to keep the explicit scheme well-behaved.

    Attributes
    ----------
    domain : Domain
    h, u : np.ndarray
        Current state on eta-points (length N) and u-points (length N-1).
    t : float
        Current model time [s].
    dt : float | None
        Timestep used by the most recent :meth:`run` (None until set).
    """

    def __init__(self, domain: Domain, nu: float = 1.0) -> None:
        self.domain = domain
        self.nu = float(nu)

        # State allocated lazily; initialise to a steady river-balance state
        # so partial workflows (just plotting the geometry) work too.
        self.h = self._steady_river_h(Q=0.0)  # placeholder (clamped to H_mouth)
        self.u = np.zeros(domain.x.size - 1)
        self.t = 0.0
        self.dt: Optional[float] = None

    # ------------------------------------------------------------------
    # Internal helpers
    # ------------------------------------------------------------------
    def _steady_river_h(self, Q: float) -> np.ndarray:
        """Manning-balance thickness profile for a uniform discharge ``Q``.

        Returns a thickness profile such that the rest free surface
        ``h + H`` is at the datum (z = 0) wherever the bed is below the
        datum, and at a Manning-balance river depth above the bed
        wherever the bed is above the datum.
        """
        d = self.domain
        if not np.isfinite(Q):
            raise ValueError("River discharge must be finite")
        if Q == 0:
            h_man = np.full_like(d.x, d.H_mouth)
        else:
            h_man = ((d.cd * Q**2) / (d.g * d.slope_river * d.W**2)) ** (1.0 / 3.0)
        # Wherever bed is below datum (-H >= 0), fill water column up to
        # the datum. Elsewhere (river reach, H > 0) use Manning depth.
        return np.maximum(h_man, -d.H)

    def _check_cfl(self, dt: float) -> float:
        d = self.domain
        # Use h+H_mouth as conservative max water column (rest depth).
        H_max = float(np.max(self.h)) if np.any(self.h > 0) else d.H_mouth
        cfl = (d.dx / dt) / np.sqrt(d.g * H_max)
        if cfl < 1.0:
            raise ValueError(
                f"CFL violated: (dx/dt)/sqrt(g*H_max) = {cfl:.3f} < 1. "
                f"Reduce dt below {d.dx / np.sqrt(d.g * H_max):.3f} s "
                f"or coarsen dx."
            )
        # Diffusive stability: nu*dt/dx^2 <= 0.5
        diff_stab = self.nu * dt / d.dx**2
        if diff_stab > 0.5:
            raise ValueError(
                f"Diffusion stability violated: nu*dt/dx^2 = {diff_stab:.3f} "
                f"> 0.5. Reduce nu or dt."
            )
        return cfl

    def _river_boundary_state(self, Q: float) -> tuple[float, float]:
        """Return Manning-balance depth and velocity for discharge ``Q``.

        The Manning formula degenerates at exactly zero discharge. In that
        case, retain the package's still-water initial depth and set the
        boundary velocity to zero.
        """
        if not np.isfinite(Q):
            raise ValueError("River discharge forcing must be finite")
        if Q == 0.0:
            return float(self._steady_river_h(0.0)[0]), 0.0

        d = self.domain
        h0 = ((d.cd * Q**2) / (d.g * d.slope_river * d.Wu[0] ** 2)) ** (
            1.0 / 3.0
        )
        return float(h0), float(Q / (h0 * d.Wu[0]))

    def configure_step(
        self,
        dt: float,
        Q_frc: ForcingFn,
        sl_frc: ForcingFn,
    ) -> float:
        """Configure the timestep and forcing used by :meth:`step`.

        This is useful when continuing a model loaded by
        :meth:`from_netcdf`. It also checks advective and diffusive
        stability against the model's current state.

        Returns
        -------
        float
            The inverse gravity-wave CFL ratio
            ``(dx/dt) / sqrt(g*max(h))``; stable values are at least one.
        """
        dt = float(dt)
        if not np.isfinite(dt) or dt <= 0.0:
            raise ValueError("dt must be a positive finite number")
        if not callable(Q_frc) or not callable(sl_frc):
            raise TypeError("Q_frc and sl_frc must be callable")

        cfl = self._check_cfl(dt)
        self.dt = dt
        self._Q_frc = Q_frc
        self._sl_frc = sl_frc
        return cfl

    # ------------------------------------------------------------------
    # State setters
    # ------------------------------------------------------------------
    def initialise(
        self,
        h: Optional[np.ndarray] = None,
        u: Optional[np.ndarray] = None,
        Q0: float = 0.0,
    ) -> None:
        """Set the initial state.

        If ``h`` or ``u`` is omitted, a steady Manning-balance profile for
        discharge ``Q0`` is used (clamped to the estuary mouth depth).
        """
        d = self.domain
        if h is None:
            h = self._steady_river_h(Q0)
        h = np.asarray(h, dtype=float).copy()
        if h.shape != d.x.shape:
            raise ValueError(
                f"Initial h has shape {h.shape}; expected {d.x.shape}"
            )

        if u is None:
            if Q0 != 0:
                hu = 0.5 * (h[1:] + h[:-1])
                u = Q0 / (hu * d.Wu)
            else:
                u = np.zeros(d.x.size - 1)
        else:
            u = np.asarray(u, dtype=float).copy()
            if u.size == d.x.size:
                # User passed eta-point velocities; recast onto u-points.
                u = 0.5 * (u[:-1] + u[1:])
            if u.shape != (d.x.size - 1,):
                raise ValueError(
                    f"Initial u has shape {u.shape}; expected "
                    f"({d.x.size - 1},)"
                )

        if not np.isfinite(h).all() or np.any(h <= 0.0):
            raise ValueError("Initial h must contain positive finite values")
        if not np.isfinite(u).all():
            raise ValueError("Initial u must contain finite values")

        self.h = h
        self.u = u
        self.t = 0.0

    # ------------------------------------------------------------------
    # Time stepping
    # ------------------------------------------------------------------
    def step(self, n_steps: int = 1) -> None:
        """Advance the model by ``n_steps`` timesteps.

        Requires that :meth:`run` or :meth:`configure_step` has first
        configured the timestep and forcing functions.
        """
        if isinstance(n_steps, bool) or not isinstance(n_steps, (int, np.integer)):
            raise TypeError("n_steps must be an integer")
        if n_steps < 0:
            raise ValueError("n_steps must be non-negative")
        if self.dt is None or not hasattr(self, "_Q_frc") or not hasattr(
            self, "_sl_frc"
        ):
            raise RuntimeError(
                "Timestep and forcing are not configured. Call run(...) or "
                "configure_step(...) first."
            )

        d = self.domain
        dt = self.dt
        cff = dt / d.dx
        Wu = d.Wu
        Heta = d.H
        Weta = d.W
        Hu = d.Hu
        g = d.g
        cd = d.cd
        nu = self.nu
        Q_frc = self._Q_frc
        sl_frc = self._sl_frc

        h = self.h
        u = self.u

        for _ in range(n_steps):
            # ---------------- River boundary condition --------------------
            Q0 = float(Q_frc(self.t))
            # Manning-balance depth and velocity at the upstream u-point.
            h0, u0 = self._river_boundary_state(Q0)

            # ---------------- Momentum equation on u-points ---------------
            hu = 0.5 * (h[1:] + h[:-1])  # thickness at u-points

            # Pressure gradient: -g * d(h+H)/dx
            u[:] += -cff * g * np.diff(h + Heta)

            # Quadratic bottom friction (explicit).
            u[:] += -dt * cd * np.abs(u) * u / hu

            # Conservative momentum advection: -d(u^2/2)/dx
            # On u-points using neighbour squared values.
            u[1:-1] += -0.25 * cff * (u[2:] ** 2 - u[:-2] ** 2)

            # Laplacian momentum diffusion: nu * d2u/dx2 (explicit).
            # nu*dt/dx^2 simplifies to (nu/dx) * cff.
            u[1:-1] += (nu / d.dx) * cff * (u[2:] - 2.0 * u[1:-1] + u[:-2])

            # ---------------- Boundary updates ----------------------------
            u[0] = u0  # river BC

            # Flather/Chapman radiation at the ocean end.
            # Sea-level anomaly at the boundary u-point. Since ``H`` is bed
            # elevation positive up relative to the datum (z=0 is mean
            # sea level at rest), the absolute free surface is ``h+H`` and
            # its anomaly equals ``h+H`` directly. We use h[-2] (last
            # interior eta-point) and Hu[-1] (boundary u-point bed).
            eta_bnd = h[-2] + Hu[-1]
            h_bnd = 0.5 * (h[-2] + h[-1])
            sea_level = float(sl_frc(self.t))
            if not np.isfinite(sea_level):
                raise ValueError("Sea-level forcing must be finite")
            u[-1] = np.sqrt(g / h_bnd) * (eta_bnd - sea_level)

            # ---------------- Continuity equation -------------------------
            qu = u * Wu * hu
            h[1:-1] += -cff * np.diff(qu) / Weta[1:-1]
            h[0] = h0  # river BC
            h[-1] = h[-2]  # zero-gradient at ocean end

            self.t += dt

        self.h = h
        self.u = u

    # ------------------------------------------------------------------
    # Driver
    # ------------------------------------------------------------------
    def run(
        self,
        dt: float,
        T: float,
        save_every: int,
        Q_frc: ForcingFn,
        sl_frc: ForcingFn,
        h0: Optional[np.ndarray] = None,
        u0: Optional[np.ndarray] = None,
        verbose: bool = False,
    ) -> xr.Dataset:
        """Integrate the model over ``[0, T]``.

        Output is saved every ``save_every`` steps and at the final step.
        ``T`` must be an integer multiple of ``dt`` because the solver does
        not take partial timesteps.

        Parameters
        ----------
        dt : float
            Timestep [s].
        T : float
            Total integration time [s].
        save_every : int
            Positive number of timesteps between saved output frames. The
            final state is also saved when it does not fall on this interval.
        Q_frc : callable
            River discharge forcing, ``Q_frc(t)`` -> [m\u00b3 s\u207b\u00b9].
        sl_frc : callable
            Sea-level forcing at the ocean boundary, ``sl_frc(t)`` -> [m].
        h0, u0 : np.ndarray, optional
            Initial conditions on eta- and u-points respectively.
            If not provided, a steady Manning-balance profile is built
            from ``Q_frc(0)``.
        verbose : bool
            If True, print run progress.

        Returns
        -------
        xarray.Dataset
            Dataset with dims ``(t, x)``, ``(t, xu)`` containing
            ``h``, ``u``, the geometry, and run metadata. The dataset is
            also stored as :attr:`output`.
        """
        d = self.domain

        dt = float(dt)
        T = float(T)
        if not np.isfinite(T) or T < 0.0:
            raise ValueError("T must be a non-negative finite number")
        if isinstance(save_every, bool) or not isinstance(
            save_every, (int, np.integer)
        ):
            raise TypeError("save_every must be an integer")
        if save_every <= 0:
            raise ValueError("save_every must be positive")
        if not np.isfinite(dt) or dt <= 0.0:
            raise ValueError("dt must be a positive finite number")
        if not callable(Q_frc) or not callable(sl_frc):
            raise TypeError("Q_frc and sl_frc must be callable")
        n_steps_float = T / dt
        n_steps = int(round(n_steps_float))
        if not np.isclose(n_steps_float, n_steps, rtol=1e-12, atol=1e-12):
            raise ValueError("T must be an integer multiple of dt")

        # Initial state.
        if h0 is None and u0 is None:
            self.initialise(Q0=float(Q_frc(0.0)))
        else:
            self.initialise(h=h0, u=u0, Q0=float(Q_frc(0.0)))

        cfl = self.configure_step(dt, Q_frc, sl_frc)

        save_steps = list(range(save_every, n_steps + 1, save_every))
        if n_steps and (not save_steps or save_steps[-1] != n_steps):
            save_steps.append(n_steps)

        t_out = [0.0]
        h_out = [self.h.copy()]
        u_out = [self.u.copy()]
        completed = 0
        for target in save_steps:
            self.step(target - completed)
            completed = target
            t_out.append(self.t)
            h_out.append(self.h.copy())
            u_out.append(self.u.copy())
            if verbose:
                print(
                    f"[swre] step {completed}/{n_steps}  "
                    f"t={self.t/3600:.2f} h"
                )

        t_out_array = np.asarray(t_out)
        h_out_array = np.asarray(h_out)
        u_out_array = np.asarray(u_out)

        ds = xr.Dataset(
            data_vars=dict(
                h=(["t", "x"], h_out_array, {
                    "long_name": "water column thickness",
                    "units": "m",
                }),
                u=(["t", "xu"], u_out_array, {
                    "long_name": "depth-averaged along-channel velocity",
                    "units": "m s-1",
                }),
                eta=(["t", "x"], h_out_array + d.H[None, :], {
                    "long_name": "free-surface elevation",
                    "units": "m",
                }),
                H=(["x"], d.H, {"long_name": "bed elevation (positive up)",
                                 "units": "m"}),
                W=(["x"], d.W, {"long_name": "channel width", "units": "m"}),
                Hu=(["xu"], d.Hu, {"units": "m"}),
                Wu=(["xu"], d.Wu, {"units": "m"}),
            ),
            coords=dict(
                t=("t", t_out_array, {"units": "s", "long_name": "time"}),
                x=("x", d.x, {"units": "m",
                              "long_name": "along-channel position"}),
                xu=("xu", d.xu, {"units": "m"}),
            ),
            attrs=dict(
                description="swre run output",
                domain_name=d.name,
                H_mouth=d.H_mouth,
                g=d.g,
                cd=d.cd,
                nu=self.nu,
                dx=d.dx,
                slope_river=d.slope_river,
                dt=dt,
                save_every=save_every,
                cfl=cfl,
            ),
        )
        self.output = ds
        return ds

    # ------------------------------------------------------------------
    # I/O
    # ------------------------------------------------------------------
    def to_netcdf(self, path: str | Path) -> None:
        """Write the most recent run output to NetCDF."""
        if not hasattr(self, "output"):
            raise RuntimeError("No output to save; call run(...) first.")
        self.output.to_netcdf(path)

    @classmethod
    def from_netcdf(cls, path: str | Path) -> "ShallowWaterModel":
        """Reconstruct a :class:`ShallowWaterModel` from a saved NetCDF
        run. The geometry stored in the file is used to build the
        :class:`Domain`. The final time level is loaded as the model's
        current state. Call :meth:`configure_step` with a timestep and new
        forcing functions before resuming with :meth:`step`.
        """
        with xr.open_dataset(path) as opened:
            ds = opened.load()
        domain = Domain(
            x=ds["x"].values,
            W=ds["W"].values,
            H=ds["H"].values,
            H_mouth=float(ds.attrs["H_mouth"]),
            g=float(ds.attrs.get("g", 9.81)),
            cd=float(ds.attrs.get("cd", 1e-3)),
            name=str(ds.attrs.get("domain_name", "river-estuary")),
        )
        model = cls(domain, nu=float(ds.attrs.get("nu", 1.0)))
        model.h = ds["h"].isel(t=-1).values.copy()
        model.u = ds["u"].isel(t=-1).values.copy()
        model.t = float(ds["t"].isel(t=-1).values)
        model.dt = float(ds.attrs.get("dt", 0.0)) or None
        model.output = ds
        return model

    # ------------------------------------------------------------------
    # Plotting
    # ------------------------------------------------------------------
    def plot_snapshot(self, t_index: int = -1, ax=None):
        """Plot bed, free surface and width at a single time slice.

        Returns the matplotlib :class:`~matplotlib.figure.Figure`.
        """
        if not hasattr(self, "output"):
            raise RuntimeError("No output to plot; call run(...) first.")
        ds = self.output
        if ax is None:
            fig, axs = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
        else:
            axs = [ax, ax.figure.add_subplot(2, 1, 2)]
            fig = ax.figure

        x_km = ds["x"].values / 1e3
        H = ds["H"].values
        eta = ds["eta"].isel(t=t_index).values
        h = ds["h"].isel(t=t_index).values
        W = ds["W"].values

        axs[0].plot(x_km, H, "k-", label="bed (H)")
        axs[0].plot(x_km, eta, "C0-", label="free surface (h+H)")
        axs[0].fill_between(x_km, H, eta, alpha=0.2, color="C0")
        axs[0].set_ylabel("elevation [m]")
        axs[0].legend(loc="best")
        axs[0].grid(True)
        axs[0].set_title(
            f"{self.domain.name} — t = {ds['t'].values[t_index]/3600:.2f} h"
        )

        axs[1].fill_between(x_km, W / 2, -W / 2, alpha=0.2, color="C1")
        axs[1].set_ylabel("channel width [m]")
        axs[1].set_xlabel("along-channel distance [km]")
        axs[1].grid(True)

        fig.tight_layout()
        return fig

    def plot_snapshot_interactive(
        self,
        t_index: int = 0,
        velocity_limit: Optional[float] = None,
    ):
        """Plot an interactive elevation and velocity snapshot.

        A slider selects among the saved output frames. Time is displayed in
        days and along-channel distance in kilometres, while the underlying
        dataset coordinates remain in seconds and metres. The lower panel is
        a plan view whose quadrilateral cells are coloured by velocity on the
        staggered u-grid.

        Parameters
        ----------
        t_index : int
            Saved frame shown initially. Defaults to the first frame.
        velocity_limit : float, optional
            Positive symmetric velocity colour limit [m s\N{SUPERSCRIPT MINUS}\N{SUPERSCRIPT ONE}].
            By default, the maximum absolute velocity over the full output is
            used so colours are comparable at every slider position.

        Returns
        -------
        tuple
            ``(figure, slider)``. Keep a reference to the slider while the
            figure is in use so the widget remains responsive.
        """
        if not hasattr(self, "output"):
            raise RuntimeError("No output to plot; call run(...) first.")

        ds = self.output
        n_times = ds.sizes["t"]
        if n_times < 2:
            raise ValueError(
                "Interactive snapshots require at least two saved frames"
            )
        if isinstance(t_index, bool) or not isinstance(
            t_index, (int, np.integer)
        ):
            raise TypeError("t_index must be an integer")
        if not -n_times <= t_index < n_times:
            raise IndexError(
                f"t_index {t_index} is out of bounds for {n_times} frames"
            )
        initial_index = t_index % n_times

        x_km = ds["x"].values / 1e3
        H = ds["H"].values
        W = ds["W"].values
        eta = ds["eta"].values
        velocity = ds["u"].values
        t_days = ds["t"].values / 86400.0

        if velocity_limit is None:
            velocity_limit = float(np.max(np.abs(velocity)))
            velocity_limit = max(velocity_limit, np.finfo(float).eps)
        else:
            velocity_limit = float(velocity_limit)
            if not np.isfinite(velocity_limit) or velocity_limit <= 0.0:
                raise ValueError("velocity_limit must be positive and finite")

        fig, axs = plt.subplots(2, 1, figsize=(9, 7), sharex=True)
        elevation_ax, velocity_ax = axs
        fig.subplots_adjust(bottom=0.16, right=0.88, hspace=0.28)

        def water_vertices(frame_index: int) -> np.ndarray:
            return np.concatenate(
                (
                    np.column_stack((x_km, H)),
                    np.column_stack((x_km[::-1], eta[frame_index, ::-1])),
                )
            )

        elevation_ax.plot(x_km, H, "k-", label="bed (H)")
        surface_line, = elevation_ax.plot(
            x_km,
            eta[initial_index],
            "C0-",
            label="free surface (h+H)",
        )
        water = PolyCollection(
            [water_vertices(initial_index)], alpha=0.2, facecolor="C0"
        )
        elevation_ax.add_collection(water)
        elevation_ax.set_ylabel("elevation [m]")
        elevation_ax.legend(loc="best")
        elevation_ax.grid(True)
        title = elevation_ax.set_title(
            f"{self.domain.name} — t = {t_days[initial_index]:.3f} days"
        )

        elevation_min = float(min(np.min(H), np.min(eta)))
        elevation_max = float(max(np.max(H), np.max(eta)))
        elevation_pad = max(0.05 * (elevation_max - elevation_min), 0.1)
        elevation_ax.set_ylim(
            elevation_min - elevation_pad, elevation_max + elevation_pad
        )

        cell_x = np.vstack((x_km, x_km))
        cell_y = np.vstack((-W / 2.0, W / 2.0))
        velocity_mesh = velocity_ax.pcolormesh(
            cell_x,
            cell_y,
            velocity[initial_index][None, :],
            cmap="RdBu_r",
            vmin=-velocity_limit,
            vmax=velocity_limit,
            shading="flat",
        )
        velocity_ax.set_ylabel("channel width [m]")
        velocity_ax.set_xlabel("along-channel distance [km]")
        velocity_ax.grid(True)
        fig.colorbar(
            velocity_mesh,
            ax=axs,
            label="velocity [m s\N{SUPERSCRIPT MINUS}\N{SUPERSCRIPT ONE}]",
            pad=0.02,
        )

        slider_ax = fig.add_axes((0.15, 0.05, 0.65, 0.035))
        slider = Slider(
            slider_ax,
            "time [days]",
            float(t_days[0]),
            float(t_days[-1]),
            valinit=float(t_days[initial_index]),
            valstep=t_days,
            valfmt="%.3f",
        )

        def update(selected_time: float) -> None:
            frame_index = int(np.argmin(np.abs(t_days - selected_time)))
            surface_line.set_ydata(eta[frame_index])
            water.set_verts([water_vertices(frame_index)])
            velocity_mesh.set_array(velocity[frame_index])
            title.set_text(
                f"{self.domain.name} — t = {t_days[frame_index]:.3f} days"
            )
            slider.valtext.set_text(f"{t_days[frame_index]:.3f}")
            fig.canvas.draw_idle()

        slider.on_changed(update)
        return fig, slider

    def plot_hovmoller(self, var: str = "eta"):
        """Hovmöller (time–space) plot of ``var`` (one of ``eta``, ``h``,
        ``u``).

        The plot displays time in days and along-channel distance in
        kilometres for readability; the underlying dataset coordinates
        remain in seconds and metres.
        """
        if not hasattr(self, "output"):
            raise RuntimeError("No output to plot; call run(...) first.")
        ds = self.output
        if var not in ds.data_vars:
            raise ValueError(f"Unknown variable {var!r}. "
                             f"Available: {list(ds.data_vars)}.")
        da = ds[var]
        if "t" not in da.dims:
            raise ValueError(f"{var!r} has no time dimension")
        # Subtract time-mean for eta/h to make tidal signal visible.
        if var in ("eta", "h"):
            da = da - da.mean("t")
        fig, ax = plt.subplots(figsize=(9, 5))
        x_coord = "x" if "x" in da.dims else "xu"
        x_km = ds[x_coord].values / 1e3
        t_days = ds["t"].values / 86400.0
        mesh = ax.pcolormesh(x_km, t_days, da.values,
                              cmap="RdBu_r", shading="auto")
        fig.colorbar(mesh, ax=ax, label=var)
        ax.set_xlabel("along-channel distance [km]")
        ax.set_ylabel("time [days]")
        ax.set_title(f"{var} (anomaly)" if var in ("eta", "h") else var)
        fig.tight_layout()
        return fig
