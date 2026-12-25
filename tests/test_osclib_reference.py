"""Agreement with OscLib's PMNS_NSI on committed reference points.

600 random points over T2K, NOvA and DUNE baselines, both orderings, both beam modes, all nine
channels, with diagonal and off-diagonal NSI. Regenerate with tools/make_osclib_reference.py.
"""

from pathlib import Path

import numpy as np
import pytest

from nuosclab import NSIParams, PMNSParams, get_engine

CSV = Path(__file__).parent / "data" / "osclib_nsi_reference.csv"
ROWS = np.genfromtxt(CSV, delimiter=",", names=True)


def _point(row):
    pmns = PMNSParams(row["th12"], row["th13"], row["th23"], row["dm21"],
                      row["dm32"] + row["dm21"], row["dcp"])
    nsi = NSIParams(row["emu"], row["etau"], row["mutau"],
                    row["d_emu"], row["d_etau"], row["d_mutau"],
                    row["ee"], row["mumu"], row["tautau"])
    want = np.array([[row[f"P_{a}{b}"] for a in "emt"] for b in "emt"])
    return pmns, nsi, want


@pytest.mark.parametrize("name", ["numpy_ref", "rust", "nufast"])
def test_engine_matches_osclib(name):
    engine = get_engine(name)
    if engine.metadata.availability != "available":
        pytest.skip(engine.metadata.unavailable_reason)
    worst, used = 0.0, 0
    for row in ROWS:
        pmns, nsi, want = _point(row)
        if not nsi.is_zero and not engine.metadata.capabilities.nsi:
            continue
        got = engine.probabilities(
            np.array([row["E"]]), row["L"], row["rho"], pmns, nsi, row["anti"] < 0
        )[0]
        worst = max(worst, np.abs(got - want).max())
        used += 1
    assert used >= 150
    # NuFast hardcodes rounded constants upstream, which sets its floor
    assert worst < (1e-4 if name == "nufast" else 1e-12)


def test_reference_covers_every_configuration():
    seen = {(r["L"], r["anti"], np.sign(r["dm32"])) for r in ROWS}
    assert len(seen) == 12
