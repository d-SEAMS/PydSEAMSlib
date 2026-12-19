"""Deprecated. Use pydseams.from_ase / Frame.to_ase."""

import warnings


def to_frame(atoms, select="O", cutoff=3.5, bonded="auto"):
    warnings.warn(
        "pydseams.adapters._ase.to_frame is deprecated; use pydseams.from_ase",
        DeprecationWarning,
        stacklevel=2,
    )
    from pydseams import from_ase

    return from_ase(atoms, select=select, cutoff=cutoff, bonded=bonded)
