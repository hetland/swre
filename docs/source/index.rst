swre — 1D shallow-water river-estuary model
=============================================

``swre`` is a depth- and cross-channel-averaged 1D shallow-water solver
for studying tidal propagation up rivers and the back-effect of river
discharge on tides.

Highlights
----------

* Modern, object-oriented API: a :class:`~swre.domain.Domain` carries
  the geometry, a :class:`~swre.model.ShallowWaterModel` carries the
  state and integrates it.
* ROMS-style staggered Arakawa C-grid with a forward-backward time
  integration, conservative momentum advection, quadratic bottom drag
  and Laplacian momentum diffusion.
* Manning-balance river boundary condition upstream and a
  Flather/Chapman radiation boundary condition at the ocean end.
* NetCDF output via :mod:`xarray`, YAML configuration round-trip, and
  built-in matplotlib quick-look plots.

.. toctree::
   :maxdepth: 2
   :caption: User guide

   installation
   quickstart
   theory
   examples
   api
   changelog
