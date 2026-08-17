Examples
========

The ``examples/`` directory in the repository contains runnable scripts.

Interactive snapshot notebook
-----------------------------

The notebook ``examples/interactive_snapshot.ipynb`` demonstrates the
time-slider snapshot and velocity-coloured plan view for a seven-day river
discharge pulse. The recommended ``environment.yaml`` includes the
``ipympl`` package required by ``%matplotlib widget``. After creating and
activating that environment, launch the notebook from the repository root:

.. code-block:: bash

   jupyter lab examples/interactive_snapshot.ipynb

Basic river-estuary run
-----------------------

The script ``examples/basic_run.py`` reproduces the canonical
demonstration:

* 60 km channel with a 100 m wide sloping river upstream and a 1 km
  wide × 10 m deep estuary downstream.
* Forced with a constant 500 m³ s\ :sup:`-1` river discharge and a 0.5 m
  amplitude M2 tide.
* Integrated for six days at ``dt = 1 s`` with output every 10 model
  minutes.
* Saves three diagnostic plots and a NetCDF file.

Run it:

.. code-block:: bash

   SWRE_HEADLESS=1 python examples/basic_run.py

It prints CFL numbers, the final mean free surface (which should sit
near the datum, with a small backwater offset), the maximum tidal
current speed, and confirms a NetCDF round-trip.

Investigating river–tide interaction
------------------------------------

To study how river discharge modulates tidal propagation, sweep the
river forcing while keeping the tide constant and inspect the tidal
range at fixed cross-sections:

.. code-block:: python

   import numpy as np
   from swre import Domain, ShallowWaterModel

   dom = Domain.river_estuary(
       L=60_000., dx=200., H_mouth=10.,
       W_estuary=1000., W_river=100.,
       river_slope=5e-4,
       transition_x=20_000., transition_scale=5_000.,
       cd=2.5e-3,
   )
   T_M2 = 12.42 * 3600.
   def sl_frc(t): return 0.5 * np.sin(2 * np.pi * t / T_M2)

   for Q in [100., 500., 2000.]:
       model = ShallowWaterModel(dom, nu=2.0)
       model.run(dt=1.0, T=4 * 86400., save_every=600,
                 Q_frc=lambda t, Q=Q: Q, sl_frc=sl_frc)
       last24h = model.output.eta.isel(t=slice(-145, None))
       tidal_range = (last24h.max("t") - last24h.min("t"))
       print(f"Q = {Q:6.0f} m^3/s   range at x=30 km: "
             f"{float(tidal_range.sel(x=30_000., method='nearest')):.3f} m")

Larger river discharge tends to suppress tidal amplitudes upstream
through a combination of mean-flow advection, increased water-column
depth, and enhanced bottom drag in the river reach.
