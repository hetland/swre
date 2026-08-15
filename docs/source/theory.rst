Theory and numerics
====================

Governing equations
-------------------

The model solves the depth- and width-averaged 1D shallow-water
equations along a channel of along-stream coordinate :math:`x`:

.. math::

   \frac{\partial u}{\partial t}
       + u\,\frac{\partial u}{\partial x}
       = -g\,\frac{\partial \eta}{\partial x}
         - \frac{c_d\,|u|\,u}{h}
         + \nu\,\frac{\partial^2 u}{\partial x^2},

.. math::

   \frac{\partial h}{\partial t}
       = -\frac{1}{W}\,\frac{\partial}{\partial x}(u\,h\,W),

with :math:`u(x,t)` the depth- and width-averaged along-channel
velocity, :math:`h(x,t)` the water column thickness, :math:`\eta = h + H`
the free-surface elevation, :math:`H(x)` the bed elevation positive up
relative to the rest free-surface datum, :math:`W(x)` the channel width,
:math:`g` gravity, :math:`c_d` the quadratic bottom drag coefficient and
:math:`\nu` a constant horizontal eddy viscosity.

The advection term :math:`u\,\partial_x u` is implemented in
conservative flux form, :math:`\partial_x(u^2/2)`.

Sign conventions
^^^^^^^^^^^^^^^^

* :math:`H` is **bed elevation positive up** measured from a datum at
  mean sea level on the ocean side. Thus :math:`H \approx -H_{\rm mouth}`
  in the estuary and rises (slopes upward) into the river.
* :math:`h` is the water column thickness, always positive.
* :math:`\eta = h + H` is the free-surface elevation. At rest, :math:`\eta
  \approx 0` everywhere except for a steady backwater building up over
  the river reach.

Discretization — Arakawa C-grid
-------------------------------

The grid is staggered ROMS-style. Eta-points carry :math:`h, H, W`,
u-points carry :math:`u`. With :math:`N` eta-points there are
:math:`N-1` u-points:

.. code-block:: text

   eta:  *---*---*---*---* ... *---*---*    (N points,  x[0..N-1])
   u:      |   |   |   |        |   |       (N-1 points, between)

Variables on the staggered grid are obtained by simple averaging:

.. math::

   H_u = \tfrac{1}{2}\,(H_{\eta,i} + H_{\eta,i+1}),
   \qquad
   W_u = \tfrac{1}{2}\,(W_{\eta,i} + W_{\eta,i+1}).

The grid spacing :math:`dx` must be uniform; this is enforced in
:meth:`~swre.domain.Domain.__post_init__`.

Time integration
----------------

The integrator is a classic forward-backward scheme: at each step the
momentum equation is updated first (using the current :math:`h`), then
the continuity equation (using the freshly updated :math:`u`). On a C
grid this scheme exactly reproduces linear gravity waves with
:math:`{\rm CFL} = \sqrt{gH}\,\Delta t / \Delta x \le 1`.

The CFL condition is checked once at the start of
:meth:`~swre.model.ShallowWaterModel.run`. Diffusive stability of the
explicit Laplacian requires :math:`\nu\,\Delta t / \Delta x^2 \le 1/2`,
also checked.

The reported ``cfl`` metadata uses the inverse form
:math:`\Delta x / (\Delta t\sqrt{gH})`, so stable values are greater than
or equal to one. A run covers exactly ``T/dt`` whole timesteps; ``T`` must
therefore be an integer multiple of ``dt``.

Boundary conditions
-------------------

Upstream (river end, :math:`x = 0`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A Manning-style steady-state balance fixes both the depth and the
velocity from the prescribed discharge :math:`Q(t)`:

.. math::

   h_0(t) = \left( \frac{c_d\,Q(t)^2}{g\,S\,W^2}\right)^{1/3},
   \qquad
   u_0(t) = \frac{Q(t)}{h_0(t)\,W},

where :math:`S = (H_0 - H_1)/\Delta x` is the bed slope at the river
end. This makes the upstream end a pure Dirichlet condition; sub-grid
backwater dynamics (the M1 etc. profiles) develop spontaneously
downstream of :math:`x=0`.

At exactly zero discharge the Manning expression is degenerate. The model
sets the boundary velocity to zero and uses its still-water initialization
depth at the river boundary.

Downstream (ocean end, :math:`x = L`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A Flather/Chapman radiation condition lets gravity waves leave the
domain while clamping the surface to a prescribed tidal forcing
:math:`\eta_{\rm tide}(t)`:

.. math::

   u_{N-1}(t) = \sqrt{\frac{g}{\bar h_{N-1}}}\,
                \bigl(\eta_{N-1}(t) - \eta_{\rm tide}(t)\bigr),

with :math:`\eta_{N-1} = h_{N-2} + H_{u,N-1}` the local sea-surface
anomaly evaluated at the boundary u-point, and :math:`\bar h_{N-1} =
\tfrac{1}{2}(h_{N-2} + h_{N-1})`. The thickness at the very last
eta-point is set by zero-gradient extrapolation, :math:`h_{N-1} =
h_{N-2}`.

Heritage and bug fixes
----------------------

The numerical scheme is adapted from the reference implementation
``rivest/sw_river_estuary.py``. Three concrete issues were corrected
during the port:

1. **Always-true assertion.** The original ``assert(np.allclose(...),
   'msg')`` evaluates the truthiness of a tuple — non-empty tuples are
   always truthy, so the uniform-grid check silently passed. Replaced
   with ``assert np.allclose(...), 'msg'`` and finally with an explicit
   ``raise ValueError`` in :meth:`Domain.__post_init__`.

2. **Diffusion coefficient units.** The original
   ``self.dt*(self.dx*self.fric_vel)*np.diff(np.diff(u))`` implements a
   discrete Laplacian with effective diffusivity :math:`\nu = \Delta
   x^2 \cdot v_{\rm fric}`, which is dimensionally peculiar (m³ s⁻¹).
   ``swre`` exposes a clean physical eddy viscosity ``nu`` (m² s⁻¹) and
   uses ``(nu/dx) * cff * Δ²u``.

3. **Datum / Flather BC clarification.** The original code subtracts
   ``H_mouth`` from the boundary surface elevation. That works under
   the rivest convention where the ocean bed sits at :math:`z=0` and
   the rest free surface is at :math:`z = H_{\rm mouth}`. ``swre``
   chooses the more conventional datum where the rest free surface is
   at :math:`z=0` (so :math:`H \approx -H_{\rm mouth}` in the estuary),
   and the boundary anomaly becomes :math:`h_{N-2} + H_{u,N-1}`
   directly. Both are correct under their own conventions; ``swre``
   makes the choice explicit and documents it.

References
----------

* Cushman-Roisin, B. and Beckers, J.-M. (2011). *Introduction to
  Geophysical Fluid Dynamics*, Academic Press, Ch. 9.
* Flather, R. A. (1976). A tidal model of the north-west European
  continental shelf. *Mémoires de la Société Royale des Sciences de
  Liège*, 6 (10), 141–164.
* Shchepetkin, A. F. and McWilliams, J. C. (2005). The Regional Oceanic
  Modeling System (ROMS). *Ocean Modelling*, 9, 347–404.
