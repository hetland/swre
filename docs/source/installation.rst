Installation
============

``swre`` is a small pure-Python package. The runtime dependencies are
``numpy``, ``xarray``, ``netCDF4``, ``matplotlib`` and ``pyyaml``.

From source
-----------

.. code-block:: bash

   git clone https://github.com/example/swre.git
   cd swre
   pip install -e .

Optional extras:

.. code-block:: bash

   pip install -e ".[docs]"   # build the documentation locally
   pip install -e ".[test]"   # run the test suite

Verifying the install
---------------------

.. code-block:: python

   import swre
   print(swre.__version__)

   from swre import Domain, ShallowWaterModel
   dom = Domain.river_estuary(L=60_000., dx=200., H_mouth=10.,
                              W_estuary=1000., W_river=100.,
                              river_slope=5e-4)
   model = ShallowWaterModel(dom)

If both lines run without error you're ready.
