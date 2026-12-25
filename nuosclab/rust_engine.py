"""Optional ctypes bindings to the Rust core in ``rust/``.

Build it once with ``cargo build --release --manifest-path rust/Cargo.toml``. The library is
looked up in ``$NUOSC_LIB``, then in ``rust/target/release``. Nothing here is needed to
use nuosclab; without the library the ``rust`` engine simply reports itself unavailable.
"""

from __future__ import annotations

import ctypes
import os
import sys
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import numpy as np

from .physics import _Y_E, NSIParams, PMNSParams

NPAR = 30
_SUFFIX = {"darwin": "libnuosc.dylib", "win32": "nuosc.dll"}
_HINT = "Build it with: cargo build --release --manifest-path rust/Cargo.toml"


@dataclass(frozen=True)
class SterileParams:
    """3+1 parameters for U = R34 R24(d24) R14(d14) R23 R13(dcp) R12. Radians and eV^2."""

    th14: float = 0.0
    th24: float = 0.0
    th34: float = 0.0
    dm41: float = 1.0
    d14: float = 0.0
    d24: float = 0.0


def library_path() -> Path | None:
    """Path to the compiled core, or None when it has not been built."""
    name = _SUFFIX.get(sys.platform, "libnuosc.so")
    env = os.environ.get("NUOSC_LIB")
    paths = [Path(env)] if env else []
    paths.append(Path(__file__).resolve().parent.parent / "rust/target/release" / name)
    return next((p for p in paths if p.is_file()), None)


@lru_cache(maxsize=1)
def _lib() -> ctypes.CDLL:
    path = library_path()
    if path is None:
        raise RuntimeError(f"The Rust core is not built. {_HINT}")
    lib = ctypes.CDLL(str(path))
    ptr, size, dbl = ctypes.c_void_p, ctypes.c_size_t, ctypes.c_double
    lib.nuosc_spectrum.argtypes = [ptr, ptr, size, ptr]
    lib.nuosc_batch.argtypes = [ptr, size, ptr, size, ptr]
    lib.nuosc_textbook.argtypes = [ptr, ptr, size, ptr]
    lib.nuosc_degeneracy.argtypes = [ptr, dbl, size, dbl, size, size, size, ptr]
    for name in ("spectrum", "batch", "textbook", "degeneracy"):
        getattr(lib, f"nuosc_{name}").restype = None
    return lib


def pack(
    baseline_km: float,
    rho_gcc: float,
    pmns: PMNSParams,
    nsi: NSIParams | None = None,
    antineutrino: bool = False,
    sterile: SterileParams | None = None,
    resolution: float = 0.0,
    y_n: float = 0.5,
) -> np.ndarray:
    """Encode one physics point as the 30-number block the core reads."""
    n = nsi or NSIParams()
    s = sterile or SterileParams()
    return np.array([
        baseline_km, rho_gcc, _Y_E, y_n, float(antineutrino),
        pmns.th12, pmns.th13, pmns.th23, pmns.delta_cp, pmns.dm21, pmns.dm31,
        n.eps_ee, n.eps_mumu, n.eps_tautau,
        n.eps_emu, n.delta_emu, n.eps_etau, n.delta_etau, n.eps_mutau, n.delta_mutau,
        3.0 if sterile is None else 4.0,
        s.th14, s.th24, s.th34, s.d14, s.d24, s.dm41, resolution, 0.0, 0.0,
    ])


def batch(points: np.ndarray, energy_gev: np.ndarray) -> np.ndarray:
    """Probabilities for many parameter points at once: P[m, n, beta, alpha].

    ``points`` stacks rows made by :func:`pack`. All rows must have the same number of flavours.
    """
    q = np.ascontiguousarray(np.atleast_2d(points), dtype=float)
    e = np.ascontiguousarray(energy_gev, dtype=float)
    if q.shape[1] != NPAR:
        raise ValueError(f"each point needs {NPAR} numbers, got {q.shape[1]}")
    if np.any(q[:, 20] != q[0, 20]):
        raise ValueError("all points in a batch must use the same number of flavours")
    if not np.all(np.isfinite(q)) or not np.all(np.isfinite(e)) or np.any(e <= 0.0):
        raise ValueError("parameters must be finite and energies strictly positive")
    nf = int(q[0, 20])
    out = np.empty((len(q), e.size, nf, nf))
    _lib().nuosc_batch(q.ctypes.data, len(q), e.ctypes.data, e.size, out.ctypes.data)
    return out


def textbook(point: np.ndarray, energy_gev: np.ndarray) -> np.ndarray:
    """PDG approximations, columns: atmospheric, solar, interference, P_mumu, P_ee(vacuum)."""
    q = np.ascontiguousarray(point, dtype=float)
    e = np.ascontiguousarray(energy_gev, dtype=float)
    out = np.empty((e.size, 5))
    _lib().nuosc_textbook(q.ctypes.data, e.ctypes.data, e.size, out.ctypes.data)
    return out


def _metadata():
    from .engines import EngineCapabilities, EngineMetadata

    ok = library_path() is not None
    return EngineMetadata(
        name="rust",
        display_name="Rust core",
        capabilities=EngineCapabilities(nsi=True),
        precision_note="Closed-form eigenvalues with a Jacobi fallback; shared with the web app.",
        availability="available" if ok else "unavailable",
        unavailable_reason=None if ok else _HINT,
    )


@dataclass(frozen=True)
class RustEngine:
    """Engine adapter for the compiled core."""

    metadata: object = field(default_factory=_metadata)

    def probabilities(
        self,
        energy_gev: np.ndarray,
        baseline_km: float,
        rho_gcc: float,
        pmns: PMNSParams,
        nsi: NSIParams,
        antineutrino: bool = False,
    ) -> np.ndarray:
        return batch(pack(baseline_km, rho_gcc, pmns, nsi, antineutrino), energy_gev)[0]
