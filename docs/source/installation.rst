Installation
============

``swre`` is a small pure-Python package. The runtime dependencies are
``numpy``, ``xarray``, ``netCDF4``, ``matplotlib`` and ``pyyaml``.

Install Miniconda
-----------------

If ``conda`` is not already installed, download the installer matching your
operating system and processor from the `official Miniconda installation
page <https://www.anaconda.com/docs/getting-started/miniconda/install>`_.

On macOS or Linux, download the shell installer, run it from a terminal, and
follow its prompts. For example, an Apple silicon Mac uses the ``arm64``
installer:

.. code-block:: bash

   bash ~/Downloads/Miniconda3-latest-MacOSX-arm64.sh

Linux users should run the downloaded Linux installer instead. On Windows,
run the downloaded ``.exe`` installer and then use the Miniconda Prompt or a
terminal initialized by Conda. The defaults are suitable for most users; when
the shell installer asks whether to initialize Conda, answer ``yes``.

Close and reopen the terminal, then verify the installation:

.. code-block:: bash

   conda --version

Additional platform-specific installation and troubleshooting details are
available in the `Conda installation guide
<https://docs.conda.io/projects/conda/en/stable/user-guide/install/index.html>`_.

Get the source
--------------

.. code-block:: bash

   git clone https://github.com/example/swre.git
   cd swre

Conda environment (recommended)
-------------------------------

From the repository root, create and activate the regular-user environment:

.. code-block:: bash

   conda env create -f environment.yaml
   conda activate swre

The environment installs ``swre`` in editable mode and includes the model's
runtime dependencies, JupyterLab, and ``ipympl`` for interactive Matplotlib
figures. It intentionally omits testing and documentation-build packages.

To update an existing environment and remove packages no longer declared in
the file:

.. code-block:: bash

   conda env update -f environment.yaml --prune
   conda activate swre

Then launch the interactive example notebook from the repository root:

.. code-block:: bash

   jupyter lab examples/interactive_snapshot.ipynb

Developer environment
---------------------

Contributors who need pytest and the Sphinx documentation toolchain should
create the separate developer environment:

.. code-block:: bash

   conda env create -f environment_dev.yaml
   conda activate swre-dev

Keep it synchronized with:

.. code-block:: bash

   conda env update -f environment_dev.yaml --prune
   conda activate swre-dev

Run the tests and build the documentation from the repository root:

.. code-block:: bash

   python -m pytest
   sphinx-build -b html docs/source docs/build/html

Pip installation
----------------

.. code-block:: bash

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
