# Nanobind module over libseams, plus the pure-Python package.
# The top-level meson.build sets py, nanobind_dep, limited_api and
# dseams_api_dep (installed libseams, or the seams-core subproject).

dseams_core = py.extension_module(
    '_core',
    files('_core.cpp'),
    dependencies: [nanobind_dep, dseams_api_dep],
    link_args: _link_args,
    install: true,
    subdir: 'pydseams/_native',
    limited_api: limited_api,
)
dseams_lang = py.extension_module(
    '_lang',
    files('_lang.cpp'),
    dependencies: [nanobind_dep, seams_lang_dep],
    link_args: _link_args,
    install: true,
    subdir: 'pydseams/_native',
    limited_api: limited_api,
)
py.install_sources(
    files(
        '__init__.py',
        '__main__.py',
        'frames.py',
        'userframe.py',
    ),
    subdir: 'pydseams/_native',
    pure: false,
)
