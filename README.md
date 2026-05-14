# swre — 1D Shallow-Water River-Estuary Model

`swre` is a depth- and cross-channel-averaged 1D shallow water solver for
river–estuary systems. It is designed to study how river discharge modulates
tidal propagation upstream (and vice versa).

The numerical scheme is a staggered Arakawa C-grid finite-difference
discretization with quadratic bottom drag, conservative momentum advection,
Laplacian momentum diffusion, a Manning-balance river boundary condition at
the upstream end, and a Flather/Chapman radiation boundary condition at the
ocean end.

## Quick start

```python
import numpy as np
from swre import Domain, ShallowWaterModel

# Build a 60 km estuary–river domain: 10 m deep estuary mouth, 1 km wide,
# transitioning to a 100 m wide sloping river.
dom = Domain.river_estuary(
    L=60_000.0,        # m
    dx=200.0,          # m
    H_mouth=10.0,      # m, mean depth at ocean end
    W_estuary=1000.0,  # m
    W_river=100.0,     # m
    river_slope=5e-4,  # bed slope of river reach
    transition_x=20_000.0,  # m, midpoint of width/depth transition
    transition_scale=5_000.0,  # m, transition length scale
)

model = ShallowWaterModel(dom)

# Force with constant 500 m^3/s discharge and 0.5 m M2 tide.
def Q_frc(t):
    return 500.0

T_M2 = 12.42 * 3600.0  # s
def sl_frc(t):
    return 0.5 * np.sin(2 * np.pi * t / T_M2)

ds = model.run(dt=1.0, T=10*86400.0, save_every=600,
               Q_frc=Q_frc, sl_frc=sl_frc)

model.to_netcdf("run.nc")
model.plot_snapshot()
```

See `examples/basic_run.py` for a complete, runnable example.

## Documentation

Full documentation (theory, API, examples) is built with Sphinx and hosted on
Read the Docs. To build locally:

```bash
pip install -e ".[docs]"
sphinx-build -b html docs/source docs/build/html
```

## Heritage

The numerics are adapted from `rivest/sw_river_estuary.py` (a ROMS-style
C-grid solver), with several silent bugs corrected. See `docs/source/theory.rst`
for the full equations and `docs/source/changelog.rst` for the bug-fix list.

## License

MIT.
