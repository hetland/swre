Quick start
===========

Build a 60 km river-estuary domain (1 km wide × 10 m deep estuary, 100 m
wide sloping river), force it with a constant 500 m³ s\ :sup:`-1`
discharge and a 0.5 m M2 tide, integrate for six days and save NetCDF
output:

.. code-block:: python

   import numpy as np
   from swre import Domain, ShallowWaterModel

   dom = Domain.river_estuary(
       L=60_000.0,        # m
       dx=200.0,          # m
       H_mouth=10.0,      # m
       W_estuary=1000.0,  # m
       W_river=100.0,     # m
       river_slope=5e-4,
       transition_x=20_000.0,
       transition_scale=5_000.0,
       cd=2.5e-3,
   )
   model = ShallowWaterModel(dom, nu=2.0)

   T_M2 = 12.42 * 3600.0
   def Q_frc(t): return 500.0
   def sl_frc(t): return 0.5 * np.sin(2 * np.pi * t / T_M2)

   ds = model.run(dt=1.0, T=6 * 86400.0, save_every=600,
                  Q_frc=Q_frc, sl_frc=sl_frc)

   model.to_netcdf("run.nc")
   fig = model.plot_snapshot()
   interactive_fig, time_slider = model.plot_snapshot_interactive()
   fig = model.plot_hovmoller("eta")

The interactive snapshot uses a discrete time slider to update the free
surface and a velocity-coloured plan view. Its velocity colour scale is
fixed across the full run so colours can be compared between frames. Keep a
reference to ``time_slider`` while using the figure; in Jupyter, select an
interactive Matplotlib backend such as ``%matplotlib widget``.

Hovmöller plots display time in days and along-channel distance in
kilometres for readability. The ``t`` coordinate in the returned dataset
remains in seconds, and the ``x`` and ``xu`` coordinates remain in metres.

What happens during a run
-------------------------

1. ``initialise`` builds a steady Manning-balance state for ``Q_frc(0)``.
2. The CFL number ``(dx/dt)/√(g·max(h))`` and the diffusive stability
   ``ν·dt/dx²`` are checked. Violations raise :class:`ValueError` before
   any time stepping happens.
3. ``T`` must be an integer multiple of ``dt``. The forward-backward
   integrator runs for exactly ``T/dt`` steps, snapshotting ``h``, ``u``,
   and the free-surface elevation ``η = h + H`` every ``save_every``
   steps and at the final step.
4. The result is returned as an :class:`xarray.Dataset` and stored on
   the model as ``model.output``.
5. :meth:`~swre.model.ShallowWaterModel.to_netcdf` persists the whole
   thing; :meth:`~swre.model.ShallowWaterModel.from_netcdf` reconstitutes
   a model that can be stepped again.

Configuration round-trip
------------------------

Domain geometry can be saved and reloaded as YAML:

.. code-block:: python

   dom.to_yaml("domain.yaml")
   dom2 = Domain.from_yaml("domain.yaml")

For full state persistence (geometry **and** the time series), use the
NetCDF round-trip:

.. code-block:: python

   model.to_netcdf("run.nc")
   model2 = ShallowWaterModel.from_netcdf("run.nc")

To continue a reloaded model, supply new forcing functions and a timestep,
then advance it:

.. code-block:: python

   model2.configure_step(dt=1.0, Q_frc=Q_frc, sl_frc=sl_frc)
   model2.step(600)
