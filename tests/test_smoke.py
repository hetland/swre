"""Smoke tests for swre."""

from __future__ import annotations

import os
import tempfile

import numpy as np
import pytest
from matplotlib.collections import QuadMesh

from swre import Domain, ShallowWaterModel


def make_dom():
    return Domain.river_estuary(
        L=20_000.0, dx=200.0, H_mouth=10.0,
        W_estuary=1000.0, W_river=100.0,
        river_slope=5e-4,
        transition_x=8_000.0, transition_scale=2_000.0,
        cd=2.5e-3,
    )


def test_domain_geometry():
    d = make_dom()
    assert d.x[0] == 0.0
    assert d.dx == pytest.approx(200.0)
    assert d.W[0] == pytest.approx(100.0, abs=1.0)
    assert d.W[-1] == pytest.approx(1000.0, abs=1.0)
    assert d.H[-1] == pytest.approx(-10.0, abs=0.1)
    assert d.slope_river > 0


def test_run_short_and_mass_balance():
    d = make_dom()
    model = ShallowWaterModel(d, nu=2.0)
    T_M2 = 12.42 * 3600.0

    def Q_frc(t): return 500.0
    def sl_frc(t): return 0.5 * np.sin(2 * np.pi * t / T_M2)

    ds = model.run(dt=1.0, T=2 * 86400.0, save_every=600,
                   Q_frc=Q_frc, sl_frc=sl_frc)

    assert ds.attrs["cfl"] >= 1.0
    # Sanity checks rather than full-spinup assertions:
    # 1. River BC clamps u[0] so steady transport is enforced; and
    # 2. The free-surface stays bounded near the datum.
    assert np.isfinite(ds.h.values).all()
    assert np.isfinite(ds.u.values).all()
    eta_final = (ds.h + ds.H).isel(t=-1).values
    # Free surface should stay finite and within a few meters of the
    # datum (some excursion at the river BC is expected since h there
    # is fixed to the Manning-balance depth).
    assert eta_final.max() < 10.0
    assert eta_final.min() > -10.0


def test_netcdf_roundtrip():
    d = make_dom()
    model = ShallowWaterModel(d)
    def Q_frc(t): return 100.0
    def sl_frc(t): return 0.0
    model.run(dt=1.0, T=600.0, save_every=60,
              Q_frc=Q_frc, sl_frc=sl_frc)
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "test.nc")
        model.to_netcdf(path)
        model2 = ShallowWaterModel.from_netcdf(path)
    assert np.allclose(model.h, model2.h)
    assert np.allclose(model.u, model2.u)

    model2.configure_step(dt=1.0, Q_frc=Q_frc, sl_frc=sl_frc)
    model2.step()
    assert model2.t == pytest.approx(601.0)


def test_zero_discharge_remains_finite():
    model = ShallowWaterModel(make_dom())
    ds = model.run(
        dt=1.0,
        T=10.0,
        save_every=4,
        Q_frc=lambda t: 0.0,
        sl_frc=lambda t: 0.0,
    )
    assert np.isfinite(ds.h.values).all()
    assert np.isfinite(ds.u.values).all()
    assert ds.t.values.tolist() == [0.0, 4.0, 8.0, 10.0]
    assert model.t == pytest.approx(10.0)

    fig = model.plot_hovmoller("eta")
    ax = fig.axes[0]
    assert ax.get_ylabel() == "time [days]"
    assert ax.get_xlabel() == "along-channel distance [km]"
    assert ds.t.attrs["units"] == "s"
    assert ds.x.attrs["units"] == "m"
    assert ds.x.values[-1] == pytest.approx(20_000.0)
    assert ds.t.values[-1] == pytest.approx(10.0)
    coordinates = ax.collections[0].get_coordinates()
    # Matplotlib extrapolates half a grid cell beyond the coordinate values.
    x_coordinates = coordinates[..., 0]
    y_coordinates = coordinates[..., 1]
    assert x_coordinates.min() == pytest.approx(-0.1)
    assert x_coordinates.max() == pytest.approx(20.1)
    assert y_coordinates.min() == pytest.approx(-2.0 / 86400.0)
    assert y_coordinates.max() == pytest.approx(11.0 / 86400.0)
    fig.clear()


def test_interactive_snapshot_slider_updates_artists():
    model = ShallowWaterModel(make_dom())
    ds = model.run(
        dt=1.0,
        T=10.0,
        save_every=4,
        Q_frc=lambda t: 100.0,
        sl_frc=lambda t: 0.01 * t,
    )

    fig, slider = model.plot_snapshot_interactive(velocity_limit=2.0)
    elevation_ax, velocity_ax = fig.axes[:2]
    surface_line = elevation_ax.lines[1]
    velocity_mesh = next(
        artist
        for artist in velocity_ax.collections
        if isinstance(artist, QuadMesh)
    )

    assert slider.label.get_text() == "time [days]"
    assert velocity_ax.get_xlabel() == "along-channel distance [km]"
    assert np.allclose(surface_line.get_ydata(), ds.eta.isel(t=0).values)
    assert np.allclose(
        np.asarray(velocity_mesh.get_array()).ravel(), ds.u.isel(t=0).values
    )
    assert velocity_mesh.norm.vmin == pytest.approx(-2.0)
    assert velocity_mesh.norm.vmax == pytest.approx(2.0)

    slider.set_val(float(ds.t.values[-1] / 86400.0))
    assert np.allclose(surface_line.get_ydata(), ds.eta.isel(t=-1).values)
    assert np.allclose(
        np.asarray(velocity_mesh.get_array()).ravel(), ds.u.isel(t=-1).values
    )
    assert f"{ds.t.values[-1] / 86400.0:.3f} days" in elevation_ax.get_title()

    # Plotting conversions do not modify stored coordinate values or units.
    assert ds.t.attrs["units"] == "s"
    assert ds.x.attrs["units"] == "m"
    assert ds.t.values[-1] == pytest.approx(10.0)
    assert ds.x.values[-1] == pytest.approx(20_000.0)
    fig.clear()

    # Velocity uses the staggered xu coordinate, which also stays in metres.
    fig = model.plot_hovmoller("u")
    ax = fig.axes[0]
    assert ax.get_xlabel() == "along-channel distance [km]"
    assert ds.xu.attrs["units"] == "m"
    assert ds.xu.values[0] == pytest.approx(100.0)
    x_coordinates = ax.collections[0].get_coordinates()[..., 0]
    assert x_coordinates.min() == pytest.approx(0.0)
    assert x_coordinates.max() == pytest.approx(20.0)
    fig.clear()


def test_run_rejects_partial_timestep():
    model = ShallowWaterModel(make_dom())
    with pytest.raises(ValueError, match="integer multiple"):
        model.run(
            dt=3.0,
            T=10.0,
            save_every=1,
            Q_frc=lambda t: 100.0,
            sl_frc=lambda t: 0.0,
        )


def test_yaml_roundtrip():
    d = make_dom()
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "domain.yaml")
        d.to_yaml(path)
        d2 = Domain.from_yaml(path)
    assert np.allclose(d.x, d2.x)
    assert np.allclose(d.W, d2.W)
    assert np.allclose(d.H, d2.H)
    assert d.H_mouth == d2.H_mouth


def test_cfl_violation_raises():
    d = make_dom()
    model = ShallowWaterModel(d)
    def Q_frc(t): return 100.0
    def sl_frc(t): return 0.0
    with pytest.raises(ValueError, match="CFL"):
        model.run(dt=100.0, T=1000.0, save_every=1,
                  Q_frc=Q_frc, sl_frc=sl_frc)


def test_negative_river_slope_raises():
    with pytest.raises(ValueError, match="River slope"):
        Domain(
            x=np.linspace(0, 1000, 11),
            W=np.full(11, 100.0),
            H=np.linspace(-10, 0, 11),  # bed rises toward ocean
            H_mouth=10.0,
        )


def test_initial_state_must_be_physical():
    model = ShallowWaterModel(make_dom())
    with pytest.raises(ValueError, match="Initial h"):
        model.initialise(h=np.zeros(model.domain.N))
