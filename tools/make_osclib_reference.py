"""Regenerate tests/data/osclib_nsi_reference.csv from OscLib. See osclib_nsi_driver.cc."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent.parent / "tests/data/osclib_nsi_reference.csv"
INPUTS = (
    "E L rho anti th12 th13 th23 dm21 dm32 dcp "
    "ee emu etau mumu mutau tautau d_emu d_etau d_mutau"
).split()
SITES = ((295.0, 2.6, 0.2, 2.0), (810.0, 2.79, 0.5, 5.0), (1300.0, 2.848, 0.5, 8.0))


def points(n: int = 600, seed: int = 20261225) -> np.ndarray:
    """Random physics points: a quarter standard, a quarter diagonal NSI, half full NSI."""
    r = np.random.default_rng(seed)
    rows = []
    for i in range(n):
        length, rho, lo, hi = SITES[i % 3]
        th = np.arcsin(np.sqrt(r.uniform([0.25, 0.018, 0.35], [0.36, 0.026, 0.65])))
        dm32 = r.choice([-1, 1]) * r.uniform(2.3e-3, 2.6e-3)
        diag = r.uniform(-3, 3, 3) * (i % 4 > 0)
        off = r.uniform(0, [1, 2, 1]) * (i % 4 > 1)
        ph = r.uniform(-np.pi, np.pi, 3)
        rows.append([
            r.uniform(lo, hi), length, rho, r.choice([-1, 1]), *th,
            r.uniform(6.8e-5, 8.2e-5), dm32, r.uniform(-np.pi, np.pi),
            diag[0], off[0], off[1], diag[1], off[2], diag[2], *ph,
        ])
    return np.array(rows)


def main() -> None:
    rows = points()
    text = "\n".join(
        " ".join(f"{int(v)}" if k == 3 else repr(float(v)) for k, v in enumerate(row))
        for row in rows
    )
    proc = subprocess.run([sys.argv[1]], input=text, capture_output=True, text=True, check=True)
    probs = np.array([[float(x) for x in line.split()] for line in proc.stdout.splitlines()])
    assert probs.shape == (len(rows), 9)
    OUT.parent.mkdir(exist_ok=True)
    head = ",".join(INPUTS + [f"P_{a}{b}" for a in "emt" for b in "emt"])
    np.savetxt(OUT, np.hstack([rows, probs]), delimiter=",", header=head, comments="", fmt="%.17g")
    print(f"Wrote {len(rows)} points to {OUT}")


if __name__ == "__main__":
    main()
