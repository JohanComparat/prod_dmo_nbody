"""Sphinx configuration for the prod_dmo_nbody documentation.

Read the Docs installs ``pip install .[docs]``.  The build computes nothing but the tables that
``_ext/pdn_tables.py`` writes from ``suite/suite.yaml`` and ``prod_dmo_nbody.site``.
The package is imported from the checkout, beside which ``suite/suite.yaml`` lies: the copy that pip installs
holds the package alone.
"""

import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE / "_ext"))

import prod_dmo_nbody  # noqa: E402

project = "prod_dmo_nbody"
author = "Johan Comparat"
copyright = "2026, Johan Comparat"
# From the package, not from importlib.metadata: an editable install keeps the metadata of its first version.
release = prod_dmo_nbody.__version__
version = ".".join(release.split(".")[:2])

extensions = [
    "myst_parser",
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
    "sphinx.ext.mathjax",
    "sphinx.ext.intersphinx",
    "sphinx_copybutton",
    "pdn_tables",
]

master_doc = "index"
exclude_patterns = ["_build", "_generated", "**.ipynb_checkpoints"]

myst_enable_extensions = ["dollarmath", "amsmath", "colon_fence", "deflist"]
myst_heading_anchors = 3

autodoc_default_options = {"members": True, "undoc-members": False, "show-inheritance": True,
                           "member-order": "bysource"}
autodoc_typehints = "description"
autodoc_mock_imports = ["mpi4py", "camb", "h5py", "numba"]
napoleon_google_docstring = False
napoleon_numpy_docstring = True
napoleon_use_ivar = True

intersphinx_mapping = {
    "python": ("https://docs.python.org/3", None),
    "numpy": ("https://numpy.org/doc/stable", None),
}

html_theme = "furo"
html_title = f"prod_dmo_nbody {release}"
html_theme_options = {
    "source_repository": "https://github.com/JohanComparat/prod_dmo_nbody",
    "source_branch": "production-software",
    "source_directory": "docs/",
}
