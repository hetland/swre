"""Basic swre run: 1 km wide × 10 m deep estuary fed by a 100 m wide
sloping river. Forced with Q = 500 m\u00b3 s\u207b\u00b9 and a 0.5 m M2 tide.

This script reproduces the canonical demonstration from the swre README.
Run it as ``python examples/basic_run.py`` from the repository root.
"""

from __future__ import annotations

import os
import numpy as np
import matplotlib

# Use a non-interactive backend so the script runs headless on CI / docs.
if os.environ.get("SWRE_HEADLESS", "0") == "1":
    matplotlib.use("Agg")

import matplotlib.pyplot as plt

from swre import Domain, ShallowWaterModel


def main() -> None:
    # ---------------------------- Domain ------------------------------
    dom = Domain.river_estuary(
        L=60_000.0,        # 60 km total length
        dx=200.0,          # 200 m grid spacing
        H_mouth=10.0,      # 10 m deep estuary
        W_estuary=1000.0,  # 1 km wide estuary
        W_river=100.0,     # 100 m wide river
        river_slope=5e-4,  # gentle river bed slope
        transition_x=20_000.0,
        transition_scale=5_000.0,
        cd=2.5e-3,         # quadratic drag
    )

    # ----------------------------- Model -----------------------------
    model = ShallowWaterModel(dom, nu=2.0)

    # ---------------------------- Forcing ----------------------------
    Q_RIVER = 500.0  # constant river discharge
    A_TIDE = 0.5     # M2 tidal amplitude
    T_M2 = 12.42 * 3600.0

    def Q_frc(t: float) -> float:
        return Q_RIVER

    def sl_frc(t: float) -> float:
        return A_TIDE * np.sin(2.0 * np.pi * t / T_M2)

    # ----------------------------- Run -------------------------------
    dt = 1.0
    T = 6 * 86400.0          # 6 days
    save_every = 600         # output every 10 minutes of model time
    ds = model.run(dt=dt, T=T, save_every=save_every,
                   Q_frc=Q_frc, sl_frc=sl_frc, verbose=True)

    print()
    print(f"CFL              = {ds.attrs['cfl']:.3f}")
    print(f"output frames    = {ds.sizes['t']}")
    print(f"final mean h+H   = {(ds['h'] + ds['H']).isel(t=-1).mean().item():.3f} m")
    print(f"max |u| over run = {np.abs(ds['u']).max().item():.3f} m/s")

    # ---------------------------- Plots ------------------------------
    out_dir = os.path.join(os.path.dirname(__file__), "output")
    os.makedirs(out_dir, exist_ok=True)

    fig = model.plot_snapshot(t_index=-1)
    fig.savefig(os.path.join(out_dir, "snapshot.png"), dpi=120)
    plt.close(fig)

    fig = model.plot_hovmoller("eta")
    fig.savefig(os.path.join(out_dir, "hovmoller_eta.png"), dpi=120)
    plt.close(fig)

    fig = model.plot_hovmoller("u")
    fig.savefig(os.path.join(out_dir, "hovmoller_u.png"), dpi=120)
    plt.close(fig)

    # --------------------------- NetCDF ------------------------------
    nc_path = os.path.join(out_dir, "basic_run.nc")
    model.to_netcdf(nc_path)
    print(f"\nWrote NetCDF: {nc_path}")

    # --------------------- Round-trip sanity check -------------------
    reloaded = ShallowWaterModel.from_netcdf(nc_path)
    assert np.allclose(reloaded.h, model.h)
    assert np.allclose(reloaded.u, model.u)
    print("Round-trip from NetCDF matches in-memory state.")


if __name__ == "__main__":
    main()
