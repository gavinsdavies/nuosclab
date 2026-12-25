"""Identities and limits that hold whatever the implementation, for every engine that applies."""

from dataclasses import replace

import numpy as np
import pytest

from nuosclab import (
    ExperimentPreset,
    ExplorerConfig,
    NSIParams,
    PMNSParams,
    compute_curves,
    get_engine,
    published,
)

E = np.linspace(0.5, 6.0, 40)
NSI = NSIParams(0.05, 0.2, 0.02, 0.3, 0.7, -0.4, 0.3, -0.2, 0.1)


def _engine(name):
    engine = get_engine(name)
    if engine.metadata.availability != "available":
        pytest.skip(engine.metadata.unavailable_reason)
    return engine


@pytest.fixture(params=["numpy_ref", "rust", "nuprobe"])
def engine(request):
    return _engine(request.param)


@pytest.mark.parametrize("anti", [False, True])
def test_generalized_mass_ordering_degeneracy(engine, anti):
    """Coloma & Schwetz (arXiv:1604.05772): ordering is invisible if eps_ee can shift by -2."""
    p = published()
    q = replace(p, th12=np.pi / 2 - p.th12, dm31=-p.dm32, delta_cp=np.pi - p.delta_cp)
    n = NSIParams(NSI.eps_emu, NSI.eps_etau, NSI.eps_mutau,
                  -NSI.delta_emu, -NSI.delta_etau, np.pi - NSI.delta_mutau,
                  -2.0 - NSI.eps_ee, -NSI.eps_mumu, -NSI.eps_tautau)
    a = engine.probabilities(E, 810.0, 2.74, p, NSI, anti)
    b = engine.probabilities(E, 810.0, 2.74, q, n, anti)
    np.testing.assert_allclose(a, b, atol=1e-9)


@pytest.mark.parametrize("ordering", ["NO", "IO"])
@pytest.mark.parametrize("anti", [False, True])
def test_engines_agree_in_both_orderings(engine, ordering, anti):
    """Regression: the nuprobe adapter used to return NaN for inverted ordering."""
    p = published("nufit60", ordering)
    got = engine.probabilities(E, 1284.9, 2.848, p, NSI, anti)
    want = get_engine("numpy_ref").probabilities(E, 1284.9, 2.848, p, NSI, anti)
    assert np.all(np.isfinite(got))
    np.testing.assert_allclose(got, want, atol=1e-9)


def test_common_diagonal_shift_is_unobservable(engine):
    p = published()
    shifted = replace(NSI, eps_ee=1.3, eps_mumu=0.8, eps_tautau=1.1)
    a = engine.probabilities(E, 810.0, 2.74, p, NSI)
    b = engine.probabilities(E, 810.0, 2.74, p, shifted)
    np.testing.assert_allclose(a, b, atol=1e-9)


def test_cpt_in_vacuum(engine):
    p = published()
    nu = engine.probabilities(E, 810.0, 0.0, p, NSIParams())
    nubar = engine.probabilities(E, 810.0, 0.0, p, NSIParams(), True)
    np.testing.assert_allclose(nu, nubar.transpose(0, 2, 1), atol=1e-9)


def test_nufast_rejects_diagonal_nsi_too():
    with pytest.raises(ValueError, match="standard PMNS only"):
        get_engine("nufast").probabilities(E, 810, 2.74, PMNSParams(), NSIParams(eps_ee=0.1))


def test_custom_experiment():
    hk = ExperimentPreset("Hyper-K", 295.0, 2.6, (0.1, 2.0), 0.6)
    got = compute_curves(ExplorerConfig(experiment=hk))
    want = compute_curves(ExplorerConfig(experiment="T2K"))
    np.testing.assert_array_equal(got.live, want.live)
    assert got.as_dict()["config"]["experiment"] == "Hyper-K"
