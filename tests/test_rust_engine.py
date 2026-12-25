"""The compiled core against the NumPy reference, plus batching, steriles and approximations."""

import numpy as np
import pytest

from nuosclab import NSIParams, SterileParams, get_engine, published
from nuosclab.rust_engine import batch, library_path, pack, textbook

pytestmark = pytest.mark.skipif(library_path() is None, reason="Rust core not built")
E = np.linspace(0.4, 8.0, 60)


def test_batch_equals_one_at_a_time():
    r = np.random.default_rng(1)
    ref, rows, want = get_engine("numpy_ref"), [], []
    for _ in range(100):
        nsi = NSIParams(*r.uniform(0, 0.5, 3), *r.uniform(-3, 3, 3), *r.uniform(-1, 1, 3))
        anti = bool(r.integers(2))
        p = published("nufit60", r.choice(["NO", "IO"]))
        rows.append(pack(1284.9, 2.848, p, nsi, anti))
        want.append(ref.probabilities(E, 1284.9, 2.848, p, nsi, anti))
    np.testing.assert_allclose(batch(np.array(rows), E), want, atol=1e-12)


def test_batch_validates_input():
    p = pack(810, 2.74, published())
    with pytest.raises(ValueError, match="strictly positive"):
        batch(p, np.array([0.0]))
    with pytest.raises(ValueError, match="same number of flavours"):
        batch(np.array([p, pack(810, 2.74, published(), sterile=SterileParams())]), E)
    with pytest.raises(ValueError, match="30 numbers"):
        batch(np.zeros((1, 5)), E)


def _rot(i, j, th, d=0.0):
    m = np.eye(4, dtype=complex)
    m[i, i] = m[j, j] = np.cos(th)
    m[i, j], m[j, i] = np.sin(th) * np.exp(-1j * d), -np.sin(th) * np.exp(1j * d)
    return m


@pytest.mark.parametrize("anti", [False, True])
def test_sterile_matches_an_independent_numpy_version(anti):
    from nuosclab.physics import _HBAR_C_EV_M, _KMATTER

    p, s = published(), SterileParams(0.15, 0.17, 0.3, 1.3, 0.4, 0.9)
    u = (_rot(2, 3, s.th34) @ _rot(1, 3, s.th24, s.d24) @ _rot(0, 3, s.th14, s.d14)
         @ _rot(1, 2, p.th23) @ _rot(0, 2, p.th13, p.delta_cp) @ _rot(0, 1, p.th12))
    u, sign = (u.conj(), -1) if anti else (u, 1)
    m2 = np.array([0, p.dm21, p.dm31, s.dm41]) / 2e9
    v = sign * _KMATTER * 2.848 * np.diag([0.5, 0, 0, 0.25])
    h = np.einsum("ai,i,bi->ab", u, m2, u.conj()) / E[:, None, None] + v
    lam, vec = np.linalg.eigh(h)
    ph = np.exp(-1j * lam * 1284.9e3 / _HBAR_C_EV_M)
    want = np.abs(np.einsum("nai,ni,nbi->nab", vec, ph, vec.conj())) ** 2
    got = batch(pack(1284.9, 2.848, p, None, anti, s), E)[0]
    np.testing.assert_allclose(got, want, atol=1e-10)


def test_sterile_matches_nuprobe():
    prob = pytest.importorskip("nuprobe.probability")
    p, s = published(), SterileParams(0.15, 0.17, 0.3, 1.3, 0.4, 0.9)
    u = (_rot(2, 3, s.th34) @ _rot(1, 3, s.th24, s.d24) @ _rot(0, 3, s.th14, s.d14)
         @ _rot(1, 2, p.th23) @ _rot(0, 2, p.th13, p.delta_cp) @ _rot(0, 1, p.th12))
    mass, old = np.sqrt([0, p.dm21, p.dm31, s.dm41]), prob.rho_const
    prob.rho_const = 2.74
    try:
        for anti in (False, True):
            got = batch(pack(810, 2.74, p, None, anti, s, y_n=prob.Y_n * prob.Y_e), E[::12])[0]
            for i, en in enumerate(E[::12]):
                want = [[prob.nuprobe(a + 1, b + 1, 810.0, float(en), mass, u, antinu=anti)
                         for a in range(4)] for b in range(4)]
                np.testing.assert_allclose(got[i], want, atol=1e-7)
    finally:
        prob.rho_const = old


def test_textbook_formulas_near_first_maximum():
    e = np.linspace(1.2, 3.5, 40)
    point = pack(810, 2.74, published())
    exact, approx = batch(point, e)[0], textbook(point, e)
    np.testing.assert_allclose(approx[:, :3].sum(axis=1), exact[:, 0, 1], atol=4e-3)
    np.testing.assert_allclose(approx[:, 3], exact[:, 1, 1], atol=7e-3)
