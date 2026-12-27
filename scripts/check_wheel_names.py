# Copyright (c) d-SEAMS developers
"""Fail when a wheel lists one file more than once.

Two install rules for the same file put it into the wheel twice, and
meson-python only warns about it.
"""

import sys
from collections import Counter
from zipfile import ZipFile


def repeated(path):
    """Names that the archive lists more than once."""
    with ZipFile(path) as wheel:
        return sorted(n for n, count in Counter(wheel.namelist()).items() if count > 1)


def main(paths):
    if not paths:
        raise SystemExit("usage: check_wheel_names.py WHEEL...")
    failed = False
    for path in paths:
        for name in repeated(path):
            print(f"{path} lists {name} more than once", file=sys.stderr)
            failed = True
    raise SystemExit(failed)


if __name__ == "__main__":
    main(sys.argv[1:])
