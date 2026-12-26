# Configuration file for the Sphinx documentation builder.

import importlib.util
import sys
import tomllib
from pathlib import Path

from sphinx.errors import ConfigError, ExtensionError

# Napoleon reads the NumPy-style docstrings in the public Python package.
napoleon_google_docstring = False
napoleon_numpy_docstring = True
napoleon_use_param = True
napoleon_use_rtype = True
napoleon_preprocess_types = True
autodoc_typehints = "description"
autodoc_member_order = "bysource"

project = "pydseams"
with (Path(__file__).resolve().parents[2] / "pyproject.toml").open("rb") as _fh:
    release = tomllib.load(_fh)["project"]["version"]
version = release

# autodoc reads the compiled package. A failed import there is only a warning
# and leaves an API page without its contents, so import the package here.
try:
    import pydseams
except ImportError as error:
    raise ConfigError(
        f"cannot import the compiled pydseams package: {error}\n"
        "Install the wheel, or build the extension and run Sphinx as in\n"
        "docs/orgmode/contributing/developer/index.org."
    ) from error
if pydseams.__version__ != release:
    raise ConfigError(
        f"pydseams {pydseams.__version__} is installed, but this tree is {release}"
    )

copyright = "2023\u2013present, d-SEAMS developers"
author = "Ruhila S (https://orcid.org/0000-0002-5443-9356)"

extensions = [
    "meerkat.sphinx_site",
    "sphinx.ext.todo",
    "sphinx.ext.githubpages",
    "sphinx.ext.autosummary",
    "sphinx.ext.autodoc",
    "sphinx.ext.doctest",
    "sphinx.ext.napoleon",
    "sphinx_contributors",
    "sphinxcontrib.bibtex",
    "sphinxcontrib.mermaid",
]
autosummary_generate = True
exclude_patterns = [
    "contributing/developer",
    "contributing/developer/**",
    "reference/api.rst",
]
master_doc = "index"

html_title = "pydseams Python API documentation"
html_meta = {
    "description": (
        "Python APIs for d-SEAMS molecular simulation trajectory analysis, "
        "including ice, clathrate, ring, cage, and order-parameter methods."
    ),
}
html_favicon = "_static/dseams/favicon.ico"
html_css_files = [
    "dseams/dseams-tokens.css",
    "dseams/dseams-family.css",
    "dseams/dseams-shibuya.css",
]
meerkat_og_image = "https://dseams.info/images/og-card.png"

mermaid_version = "11.4.0"
mermaid_use_local = "dseams/mermaid.mjs"
mermaid_init_config = {
    "startOnLoad": False,
    "themeVariables": {"fontFamily": "ui-sans-serif, system-ui, sans-serif"},
}

html_theme_options = {
    "accent_color": "blue",
    "toctree_collapse": True,
    "toctree_maxdepth": 3,
    "toctree_titles_only": True,
}

html_sidebars = {
    "**": [
        "sidebars/localtoc.html",
        "sidebars/edit-this-page.html",
    ],
}

_names_path = Path(__file__).resolve().parents[2] / "scripts" / "yoda_public_names.py"
_names_spec = importlib.util.spec_from_file_location("yoda_public_names", _names_path)
if _names_spec is None or _names_spec.loader is None:
    raise RuntimeError(f"cannot load {_names_path}")
_names_mod = importlib.util.module_from_spec(_names_spec)
sys.modules[_names_spec.name] = _names_mod
_names_spec.loader.exec_module(_names_mod)
_yoda_names = _names_mod.public_names()
rst_epilog = (
    f".. |yoda_names| replace:: {len(_yoda_names.exposed)}\n"
    f".. |yoda_functions| replace:: {len(_yoda_names.exposed_functions)}\n"
    f".. |yoda_types| replace:: {len(_yoda_names.exposed_types)}\n"
)

intersphinx_mapping = {
    "python": ("https://docs.python.org/3/", None),
    "numpy": ("https://numpy.org/doc/stable", None),
    "ase": ("https://docs.ase-lib.org/", None),
    "dseams": ("https://docs.dseams.info", None),
    "luadseams": ("https://lua.dseams.info/", None),
}

bibtex_bibfiles = ["bibtex/pyseamsDocs.bib"]
bibtex_reference_style = "author_year"


def _require_public_names(app, env):
    """Fail when a public name has no entry. Autodoc says nothing when it
    skips an object that has no docstring or that it cannot classify."""
    objects = env.get_domain("py").objects
    defined = {
        name.rpartition(".")[2]
        for name, entry in objects.items()
        if entry.objtype in {"class", "data", "function"}
    }
    missing = [
        name
        for name in pydseams.__all__
        if name != "__version__"
        and name not in defined
        and f"pydseams.{name}" not in objects
    ]
    if missing:
        raise ExtensionError(f"public names without an API entry: {', '.join(missing)}")


def setup(app):
    app.connect("env-check-consistency", _require_public_names)
