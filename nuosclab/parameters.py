"""Published three-flavour parameter sets, each with its source.

``dm3l`` follows the NuFIT convention: Δm²₃₁ for normal ordering, Δm²₃₂ for inverted.
Values are (best fit, +1σ, −1σ). A set may cover one ordering, or only some parameters; the
latter are measurements rather than global fits and are completed from a named fit.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from functools import lru_cache
from importlib.resources import files

import numpy as np

from .physics import PMNSParams


@dataclass(frozen=True)
class ParameterSet:
    """One row of ``parameters.json``."""

    key: str
    name: str
    year: int
    kind: str
    source: str
    url: str
    note: str
    orderings: dict

    def pmns(self, ordering: str = "NO") -> PMNSParams:
        """Best-fit values as :class:`PMNSParams`. Raises if the set does not cover them."""
        row = self.orderings.get(ordering)
        if row is None:
            raise ValueError(f"{self.name} has no {ordering} values here")
        missing = [k for k in ("s12", "s13", "s23", "dcp", "dm21", "dm3l") if k not in row]
        if missing:
            raise ValueError(f"{self.name} does not determine {', '.join(missing)}")
        dm21, dm3l = row["dm21"][0] * 1e-5, row["dm3l"][0] * 1e-3
        s12, s13, s23 = (float(np.arcsin(np.sqrt(row[k][0]))) for k in ("s12", "s13", "s23"))
        return PMNSParams(
            th12=s12, th13=s13, th23=s23, dm21=dm21,
            dm31=dm3l if ordering == "NO" else dm3l + dm21,
            delta_cp=float(np.radians(row["dcp"][0])),
        )


@lru_cache(maxsize=1)
def parameter_sets() -> dict[str, ParameterSet]:
    """All published sets, newest first, keyed by a short id such as ``"nufit60"``."""
    raw = json.loads(files(__package__).joinpath("parameters.json").read_text("utf-8"))
    return {row["key"]: ParameterSet(**row) for row in raw}


def published(key: str = "nufit60", ordering: str = "NO") -> PMNSParams:
    """Best-fit PMNS parameters of a published global fit."""
    sets = parameter_sets()
    if key not in sets:
        raise ValueError(f"Unknown set {key!r}; expected one of: {', '.join(sets)}")
    return sets[key].pmns(ordering)
