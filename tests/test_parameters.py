"""Published parameter sets and the helpers that go with them."""

import numpy as np
import pytest

from nuosclab import NSIParams, PMNSParams, parameter_sets, published
from nuosclab.physics import oscillation_probabilities

FITS = [k for k, s in parameter_sets().items() if s.kind == "global fit"]


def test_defaults_are_nufit51_as_documented():
    fit, default = published("nufit51"), PMNSParams()
    for name, tol in (("th12", 1e-3), ("th13", 1e-3), ("th23", 2e-3)):
        assert getattr(fit, name) == pytest.approx(getattr(default, name), abs=tol)
    assert fit.dm21 == pytest.approx(default.dm21)
    assert fit.dm31 == pytest.approx(default.dm31)


@pytest.mark.parametrize("key", FITS)
def test_global_fits_are_complete_and_physical(key):
    for ordering in parameter_sets()[key].orderings:
        p = published(key, ordering)
        assert (p.dm32 > 0) == (ordering == "NO")
        assert 0.02 < np.sin(p.th13) ** 2 < 0.025
        assert 0.28 < np.sin(p.th12) ** 2 < 0.33
        assert 2.4e-3 < abs(p.dm31) < 2.6e-3


def test_jarlskog_matches_pdg_2026():
    p = published("nufit60")
    j = (np.sin(2 * p.th12) * np.sin(2 * p.th23) * np.sin(2 * p.th13) * np.cos(p.th13)) / 8
    assert j == pytest.approx(0.0333, abs=0.0007)


def test_partial_sets_refuse_to_pretend_they_are_fits():
    with pytest.raises(ValueError, match="does not determine"):
        published("juno26")
    with pytest.raises(ValueError, match="no IO values"):
        published("nufit61", "IO")
    with pytest.raises(ValueError, match="Unknown set"):
        published("nope")


def test_every_set_has_a_source_and_sane_errors():
    for s in parameter_sets().values():
        assert s.url.startswith("http") and s.source and s.note
        for row in s.orderings.values():
            for value, up, down in row.values():
                assert up > 0 and down > 0 and max(up, down) < abs(value)


def test_with_ordering_keeps_abs_dm32():
    p = PMNSParams()
    io = p.with_ordering("IO")
    assert io.dm32 == pytest.approx(-p.dm32)
    assert io.with_ordering("NO").dm31 == pytest.approx(p.dm31)
    with pytest.raises(ValueError, match="ordering"):
        p.with_ordering("inverted")


@pytest.mark.parametrize("rho", [-1.0, np.nan, np.inf])
def test_bad_density_is_rejected(rho):
    with pytest.raises(ValueError, match="rho_gcc"):
        oscillation_probabilities(np.array([1.0]), 810.0, rho, PMNSParams(), NSIParams())
