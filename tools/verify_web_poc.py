"""Cross-validate the pure-JS web PoC engines against Python nuosclab.

Requires ``node`` on ``PATH``.
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import numpy as np

from nuosclab import (
    EtauDegeneracyConfig,
    NSIParams,
    PMNSParams,
    compute_etau_degeneracy,
    compute_etau_profile,
    get_engine,
    oscillation_probabilities,
)
from nuosclab.presets import PRESETS

ROOT = Path(__file__).resolve().parent.parent
PHYSICS_JS = ROOT / "web" / "classic" / "physics.js"

_NODE_DRIVER = """
import { oscillationProbabilities, nufastProbabilities } from %JS%;
const cases = JSON.parse(process.argv[1]);
const results = cases.map((c) => {
  const fn = c.engine === "nufast"
    ? (e, L, rho, p, _nsi, anti) => nufastProbabilities(e, L, rho, p, anti)
    : oscillationProbabilities;
  return fn(c.energies, c.L_km, c.rho_gcc, c.pmns, c.nsi, c.anti)
    .map((row) => Array.from(row));
});
process.stdout.write(JSON.stringify(results));
"""


def _build_cases() -> list[dict]:
    cases: list[dict] = []
    base = PMNSParams()
    nsi_full = NSIParams(
        eps_emu=0.08,
        delta_emu=0.4,
        eps_etau=0.12,
        delta_etau=-1.1,
        eps_mutau=0.05,
        delta_mutau=2.0,
    )
    for name, preset in PRESETS.items():
        energies = np.linspace(*preset.E_range, 25).tolist()
        for anti in (False, True):
            for ordering, sign in (("NO", 1.0), ("IO", -1.0)):
                pmns = PMNSParams(dm31=sign * abs(base.dm31))
                for engine, nsi in (("js_exact", NSIParams()), ("js_exact", nsi_full), ("nufast", NSIParams())):
                    cases.append(
                        {
                            "label": f"{name} {ordering} anti={anti} {engine} nsi={nsi.eps_emu > 0}",
                            "engine": engine,
                            "energies": energies,
                            "L_km": preset.L_km,
                            "rho_gcc": preset.rho_gcc,
                            "anti": anti,
                            "pmns": pmns.__dict__,
                            "nsi": nsi.__dict__,
                        }
                    )
    # Vacuum edge case
    cases.append(
        {
            "label": "NOvA vacuum js_exact",
            "engine": "js_exact",
            "energies": np.linspace(0.3, 5.0, 20).tolist(),
            "L_km": 810.0,
            "rho_gcc": 0.0,
            "anti": False,
            "pmns": base.__dict__,
            "nsi": NSIParams().__dict__,
        }
    )
    return cases


def main() -> int:
    cases = _build_cases()
    script = _NODE_DRIVER.replace("%JS%", json.dumps(PHYSICS_JS.as_uri()))
    proc = subprocess.run(
        ["node", "--input-type=module", "-e", script, json.dumps(cases)],
        capture_output=True,
        text=True,
        check=True,
    )
    js_results = json.loads(proc.stdout)

    max_exact = 0.0
    max_nufast = 0.0
    nufast_py = get_engine("nufast")

    for case, js_arr in zip(cases, js_results, strict=True):
        got = np.asarray(js_arr, dtype=float).reshape(-1, 3, 3)
        energies = np.asarray(case["energies"], dtype=float)
        pmns = PMNSParams(**case["pmns"])
        nsi = NSIParams(**case["nsi"])
        if case["engine"] == "nufast":
            ref = nufast_py.probabilities(
                energies, case["L_km"], case["rho_gcc"], pmns, nsi, case["anti"]
            )
            diff = float(np.max(np.abs(got - ref)))
            max_nufast = max(max_nufast, diff)
            assert diff < 1e-12, f"{case['label']}: {diff:.3e}"
        else:
            ref = oscillation_probabilities(
                energies, case["L_km"], case["rho_gcc"], pmns, nsi, case["anti"]
            )
            diff = float(np.max(np.abs(got - ref)))
            max_exact = max(max_exact, diff)
            assert diff < 1e-11, f"{case['label']}: {diff:.3e}"

    print(f"Verified {len(cases)} cases across NOvA/DUNE/T2K, NO/IO, nu/nubar, NSI, and vacuum.")
    print(f"  js_exact vs numpy_ref max |dP| = {max_exact:.3e}")
    print(f"  js_nufast vs py_nufast max |dP| = {max_nufast:.3e}")

    # Cross-validate e-tau degeneracy & profiled maps (single E, rate, spectrum)
    degen_driver = """
import { computeEtauDegeneracy, computeEtauProfile } from %JS%;
const cfg = JSON.parse(process.argv[1]);
const d = computeEtauDegeneracy(cfg.degen);
const pRate = computeEtauProfile(cfg.profileRate);
const pSpec = computeEtauProfile(cfg.profileSpec);
process.stdout.write(JSON.stringify({
  deltaNu: Array.from(d.deltaNu),
  deltaNubar: Array.from(d.deltaNubar),
  pRate: Array.from(pRate.mismatch),
  pSpec: Array.from(pSpec.mismatch),
}));
""".replace("%JS%", json.dumps(PHYSICS_JS.as_uri()))
    nova_pmns = PMNSParams(
        th23=float(np.arcsin(np.sqrt(0.57))),
        dm31=2.41e-3 + PMNSParams().dm21,
        delta_cp=0.82 * np.pi,
    )
    degen_cfg = {
        "degen": {
            "experiment": "NOvA",
            "energyGev": 1.9,
            "pmns": nova_pmns.__dict__,
            "deltaCpNsi": 0.96 * np.pi,
            "nEps": 16,
            "nPhase": 15,
            "energySigma": 0.35,
            "nEnergy": 5,
        },
        "profileRate": {
            "experiment": "NOvA",
            "energyGev": 1.9,
            "pmns": nova_pmns.__dict__,
            "nEps": 12,
            "nPhase": 11,
            "nDeltaCp": 12,
            "energySigma": 0.35,
            "nEnergy": 5,
            "average": "rate",
        },
        "profileSpec": {
            "experiment": "NOvA",
            "energyGev": 1.9,
            "pmns": nova_pmns.__dict__,
            "nEps": 12,
            "nPhase": 11,
            "nDeltaCp": 12,
            "energySigma": 0.35,
            "nEnergy": 5,
            "average": "spectrum",
        },
    }
    degen_proc = subprocess.run(
        ["node", "--input-type=module", "-e", degen_driver, json.dumps(degen_cfg)],
        capture_output=True,
        text=True,
        check=True,
    )
    dj = json.loads(degen_proc.stdout)

    py_d = compute_etau_degeneracy(
        EtauDegeneracyConfig(
            experiment="NOvA",
            energy_gev=1.9,
            pmns=nova_pmns,
            delta_cp_nsi=0.96 * np.pi,
            n_eps=16,
            n_phase=15,
            energy_sigma=0.35,
            n_energy=5,
        )
    )
    py_pr = compute_etau_profile(
        EtauDegeneracyConfig(
            experiment="NOvA",
            energy_gev=1.9,
            pmns=nova_pmns,
            energy_sigma=0.35,
            n_energy=5,
            average="rate",
        ),
        n_eps=12,
        n_phase=11,
        n_delta_cp=12,
    )
    py_ps = compute_etau_profile(
        EtauDegeneracyConfig(
            experiment="NOvA",
            energy_gev=1.9,
            pmns=nova_pmns,
            energy_sigma=0.35,
            n_energy=5,
            average="spectrum",
        ),
        n_eps=12,
        n_phase=11,
        n_delta_cp=12,
    )
    d_nu_err = float(np.max(np.abs(np.asarray(dj["deltaNu"]) - py_d.delta_nu.ravel())))
    d_nb_err = float(np.max(np.abs(np.asarray(dj["deltaNubar"]) - py_d.delta_nubar.ravel())))
    pr_err = float(np.max(np.abs(np.asarray(dj["pRate"]) - py_pr.mismatch.ravel())))
    ps_err = float(np.max(np.abs(np.asarray(dj["pSpec"]) - py_ps.mismatch.ravel())))
    assert max(d_nu_err, d_nb_err, pr_err, ps_err) < 1e-12
    print("Verified e-tau degeneracy & profile maps (rate + spectrum averaging):")
    print(f"  fixed dmap max |dP| = {max(d_nu_err, d_nb_err):.3e}")
    print(f"  profile rate max |dm| = {pr_err:.3e}, spectrum max |dm| = {ps_err:.3e}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
