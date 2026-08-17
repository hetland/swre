Changelog
=========

Unreleased
----------

* Handle zero river discharge without producing a ``0/0`` boundary
  velocity.
* Run exactly through ``T`` and save a final output frame when ``T`` is not
  a multiple of the output interval.
* Add :meth:`~swre.model.ShallowWaterModel.configure_step` for continuing a
  model loaded from NetCDF.
* Validate timestepping inputs, forcing values, physical constants, and
  initial state arrays.
* Display Hovmöller plot axes in days and kilometres while retaining seconds
  and metres in the output dataset.
* Add an interactive snapshot with a time slider, an updating free surface,
  and a velocity-coloured ``QuadMesh`` plan view.
* Add a runnable notebook demonstrating the interactive plot for a seven-day
  river discharge pulse.
* Add a minimal regular-user Conda ``environment.yaml`` and a separate
  ``environment_dev.yaml`` containing the testing and documentation tools.

Versus the ``rivest`` reference
-------------------------------

``swre`` is a clean rewrite of ``rivest/sw_river_estuary.py`` with the
following corrections:

* **Assertion bug** in the uniform-grid check (``assert (cond, msg)``
  is always truthy) — replaced with a proper ``raise ValueError``.
* **Diffusion coefficient** is now a physical eddy viscosity
  ``nu`` (m² s⁻¹) and the discrete operator is ``(nu/dx) · cff · Δ²u``,
  consistent with explicit Laplacian diffusion. The original
  ``dt·dx·v_fric · Δ²u`` had effective diffusivity ``dx² · v_fric``.
* **Datum convention** is explicit: the bed elevation ``H`` is positive
  up relative to the rest free surface (z=0). The Flather BC anomaly
  is ``h[-2] + Hu[-1]`` directly, no ``-H_mouth`` correction needed.
* **Initial condition** clamps the rest free surface to the datum
  (``np.maximum(h_manning, -H)``) instead of the mouth depth.
* Domain geometry, physical constants and run state are encapsulated
  in proper classes (:class:`~swre.domain.Domain`,
  :class:`~swre.model.ShallowWaterModel`); YAML and NetCDF round-trip
  are first-class citizens.
