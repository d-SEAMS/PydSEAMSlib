"""Run the command-line entry point with ``python -m pydseams``."""

from ._native.__main__ import main

if __name__ == "__main__":
    raise SystemExit(main())
