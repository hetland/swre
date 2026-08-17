# swre — 1D Shallow-Water River-Estuary Model

`swre` is a depth- and cross-channel-averaged 1D shallow water solver for
river–estuary systems. It is designed to study how river discharge modulates
tidal propagation upstream (and vice versa).

The numerical scheme is a staggered Arakawa C-grid finite-difference
discretization with quadratic bottom drag, conservative momentum advection,
Laplacian momentum diffusion, a Manning-balance river boundary condition at
the upstream end, and a Flather/Chapman radiation boundary condition at the
ocean end.

## Installation

If Conda is not installed, download the installer for your operating system
and processor from the official [Miniconda installation
page](https://www.anaconda.com/docs/getting-started/miniconda/install). Run
the installer, allow it to initialize Conda when prompted, open a new
terminal, and verify the installation:

```bash
conda --version
```

Clone the repository, then create the regular-user environment. This minimal
environment contains the model, numerical and plotting dependencies,
JupyterLab, and the `ipympl` interactive backend; it does not install testing
or documentation tools.

```bash
git clone https://github.com/example/swre.git
cd swre
conda env create -f environment.yaml
conda activate swre
```

To synchronize an existing environment after `environment.yaml` changes:

```bash
conda env update -f environment.yaml --prune
conda activate swre
```

Developers who need to run the tests or build the documentation should use
the separate environment instead:

```bash
conda env create -f environment_dev.yaml
conda activate swre-dev
```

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

See `examples/basic_run.py` for a complete script, or launch the interactive
snapshot notebook with:

```bash
jupyter lab examples/interactive_snapshot.ipynb
```

## Documentation

Full documentation (theory, API, examples) is built with Sphinx and hosted on
Read the Docs. To build locally from the developer environment:

```bash
conda activate swre-dev
sphinx-build -b html docs/source docs/build/html
```

## Heritage

The numerics are adapted from `rivest/sw_river_estuary.py` (a ROMS-style
C-grid solver), with several silent bugs corrected. See `docs/source/theory.rst`
for the full equations and `docs/source/changelog.rst` for the bug-fix list.

## License

MIT.
