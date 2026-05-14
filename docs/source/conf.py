# Sphinx configuration for swre.
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.abspath("../.."))

project = "swre"
author = "swre contributors"
copyright = "2026, swre contributors"
release = "0.1.0"

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
    "sphinx.ext.mathjax",
    "sphinx.ext.intersphinx",
    "sphinx_autodoc_typehints",
    "myst_parser",
]

templates_path = ["_templates"]
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store"]

# Napoleon (numpy-style docstrings)
napoleon_numpy_docstring = True
napoleon_google_docstring = False
napoleon_use_rtype = False

# Autodoc
autodoc_member_order = "bysource"
autodoc_typehints = "description"

# Intersphinx
intersphinx_mapping = {
    "python": ("https://docs.python.org/3", None),
    "numpy": ("https://numpy.org/doc/stable/", None),
    "xarray": ("https://docs.xarray.dev/en/stable/", None),
    "matplotlib": ("https://matplotlib.org/stable/", None),
}

# Theme — Furo is the modern default for Read the Docs.
html_theme = "furo"
html_title = f"{project} {release}"
html_static_path = ["_static"]

# MyST: allow Markdown alongside reST.
source_suffix = {".rst": "restructuredtext", ".md": "markdown"}
myst_enable_extensions = ["dollarmath", "deflist", "colon_fence"]

# Math
mathjax3_config = {"chtml": {"mtextInheritFont": True}}
