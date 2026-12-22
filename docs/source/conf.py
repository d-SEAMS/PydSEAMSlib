# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

import importlib.util
import os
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

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

project = "pydseams"
# the release string is the wheel version in pyproject.toml, so the docs
# cannot drift from the package
with (Path(__file__).resolve().parents[2] / "pyproject.toml").open("rb") as _fh:
    release = tomllib.load(_fh)["project"]["version"]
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


# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = [
    "sphinx.ext.intersphinx",
    "sphinx.ext.todo",
    "sphinx.ext.githubpages",
    "sphinx.ext.autosummary",
    "sphinx.ext.autodoc",
    "sphinx.ext.doctest",
    "sphinx.ext.napoleon",
    "sphinx_contributors",
    "sphinx_copybutton",
    "sphinx_design",
    "sphinx_sitemap",
    "sphinxcontrib.bibtex",
    "sphinxcontrib.mermaid",
]
autosummary_generate = True

templates_path = ["_templates"]
exclude_patterns = []

# The suffix(es) of source filenames.
# Authored pages are ox-rst from orgmode/.
source_suffix = {".rst": "restructuredtext"}

# The master toctree document.
master_doc = "index"


# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = "shibuya"
html_title = "pydseams Python API documentation"
html_meta = {
    "description": (
        "Python APIs for d-SEAMS molecular simulation trajectory analysis, "
        "including ice, clathrate, ring, cage, and order-parameter methods."
    ),
}
html_static_path = ["_static"]
# Machine-readable discovery files at the site root.
html_extra_path = ["../../llms.txt", "../robots.txt"]
html_favicon = "_static/dseams/favicon.ico"
html_css_files = [
    "dseams/dseams-tokens.css",
    "dseams/dseams-family.css",
    "dseams/dseams-shibuya.css",
]

html_context = {
    "source_type": "github",
    "source_user": "d-SEAMS",
    "source_repo": "PydSEAMSlib",
    "source_version": "main",
    "source_docs_path": "/docs/orgmode/",
}

# Mermaid: vendored library; diagrams authorable via ``.. mermaid::`` (from Org RST export).
mermaid_version = "11.4.0"
mermaid_use_local = "dseams/mermaid.mjs"
mermaid_init_config = {
    "startOnLoad": False,
    "themeVariables": {"fontFamily": "ui-sans-serif, system-ui, sans-serif"},
}

html_theme_options = {
    "github_url": "https://github.com/d-SEAMS/PydSEAMSlib",
    "accent_color": "blue",
    "show_ai_links": False,
    "dark_code": True,
    "globaltoc_expand_depth": 1,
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

html_baseurl = "https://python.dseams.info/"
sitemap_url_scheme = "{link}"

# --- Plugin options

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


def _org_file_links_to_html(app, doctree, docname):
    """Resolve the ``page.rst`` links that ox-rst writes for
    Org file links to the built pages; Sphinx treats them as external URIs."""
    from docutils import nodes

    srcdir = Path(app.srcdir).resolve()
    for ref in doctree.findall(nodes.reference):
        uri = ref.get("refuri", "")
        path, _, anchor = uri.partition("#")
        if "://" in path or not path.endswith(".rst"):
            continue
        target = (srcdir / os.path.dirname(docname) / path).resolve()
        if not target.is_file() or srcdir not in target.parents:
            continue
        target_doc = target.relative_to(srcdir).with_suffix("").as_posix()
        if target_doc not in app.env.all_docs:
            continue
        new = app.builder.get_relative_uri(docname, target_doc)
        ref["refuri"] = f"{new}#{anchor}" if anchor else new


def _edit_org_source(app, pagename, templatename, context, doctree):
    if context.get("page_source_suffix"):
        context["page_source_suffix"] = ".org"


def _require_public_names(app, env):
    """Fail when a public name has no entry. Autodoc says nothing when it
    skips an object that has no docstring or that it cannot classify."""
    objects = env.get_domain("py").objects
    # A name may have its entry in the module that defines it.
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


def _write_llms_full(app, exception):
    if exception is not None or app.builder.name != "html":
        return
    repo_root = Path(__file__).resolve().parents[2]
    org_root = repo_root / "docs" / "orgmode"
    sections = []
    llms = repo_root / "llms.txt"
    if llms.is_file():
        sections.append(
            f"<!-- source: llms.txt -->\n\n{llms.read_text(encoding='utf-8').strip()}"
        )
    for page in sorted(org_root.rglob("*.org")):
        rel = page.relative_to(repo_root).as_posix()
        sections.append(
            f"<!-- source: {rel} -->\n\n{page.read_text(encoding='utf-8').strip()}"
        )
    (Path(app.outdir) / "llms-full.txt").write_text(
        "\n\n---\n\n".join(sections) + "\n", encoding="utf-8"
    )


def setup(app):
    app.connect("doctree-resolved", _org_file_links_to_html)
    app.connect("env-check-consistency", _require_public_names)
    app.connect("html-page-context", _edit_org_source)
    app.connect("build-finished", _write_llms_full)
