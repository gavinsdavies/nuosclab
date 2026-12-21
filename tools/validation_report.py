"""Generate a Markdown cross-engine validation summary table.

Usage:

    python tools/validation_report.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from nuosclab import NSIParams, PMNSParams, get_engine, oscillation_probabilities
from nuosclab.presets import NOVA, PRESETS


def _nufast_rows() -> list[str]:
    engine = get_engine("nufast")
    rows: list[str] = []
    for name, preset in PRESETS.items():
        energy = np.linspace(*preset.E_range, 200)
        for antineutrino in (False, True):
            for sign, ordering in ((1.0, "NO"), (-1.0, "IO")):
                pmns = PMNSParams(dm31=sign * abs(PMNSParams().dm31))
                got = engine.probabilities(
                    energy, preset.L_km, preset.rho_gcc, pmns, NSIParams(), antineutrino
                )
                ref = oscillation_probabilities(
                    energy, preset.L_km, preset.rho_gcc, pmns, NSIParams(), antineutrino
                )
                max_diff = float(np.max(np.abs(got - ref)))
                mode = "nubar" if antineutrino else "nu"
                rows.append(f"| {name} | {mode} | {ordering} | std PMNS | {max_diff:.2e} |")

    energy = np.linspace(*NOVA.E_range, 200)
    got = engine.probabilities(energy, NOVA.L_km, 0.0, PMNSParams(), NSIParams(), False)
    ref = oscillation_probabilities(
        energy, NOVA.L_km, 0.0, PMNSParams(), NSIParams(), False
    )
    rows.append(
        f"| NOvA (vacuum) | nu | NO | std PMNS | {float(np.max(np.abs(got - ref))):.2e} |"
    )
    return rows


def _nuprobe_section() -> list[str]:
    engine = get_engine("nuprobe")
    if engine.metadata.availability != "available":
        return [
            "## Optional: `nuprobe` vs `numpy_ref`",
            "",
            "Skipped (`nuprobe` is not installed in this environment).",
        ]

    energy = np.linspace(0.7, 4.0, 10)
    pmns = PMNSParams(delta_cp=-np.pi / 2)
    nsi = NSIParams(
        eps_emu=0.03,
        delta_emu=0.4,
        eps_etau=0.02,
        delta_etau=-0.7,
        eps_mutau=0.01,
        delta_mutau=1.1,
    )
    lines = [
        "## Optional: `nuprobe` vs `numpy_ref`",
        "",
        "| Case | Mode | Max |dP| |",
        "|---|---|---|",
    ]
    for label, case_nsi in (("std PMNS", NSIParams()), ("NSI", nsi)):
        for antineutrino in (False, True):
            got = engine.probabilities(
                energy, NOVA.L_km, NOVA.rho_gcc, pmns, case_nsi, antineutrino
            )
            ref = oscillation_probabilities(
                energy, NOVA.L_km, NOVA.rho_gcc, pmns, case_nsi, antineutrino
            )
            mode = "nubar" if antineutrino else "nu"
            lines.append(
                f"| {label} | {mode} | {float(np.max(np.abs(got - ref))):.2e} |"
            )
    return lines


def _osclib_section() -> list[str]:
    csv_path = Path(__file__).resolve().parent.parent / "tests" / "test_vs_osclib.csv"
    if not csv_path.exists():
        return [
            "## Optional: OscLib CSV vs `numpy_ref`",
            "",
            "Skipped (`tests/test_vs_osclib.csv` not present).",
        ]

    pmns = PMNSParams(
        th12=np.arcsin(np.sqrt(0.307)),
        th13=np.arcsin(np.sqrt(0.0220)),
        th23=np.arcsin(np.sqrt(0.545)),
        dm21=7.42e-5,
        dm31=2.515e-3,
        delta_cp=-1.601,
    )
    nsi_map = {
        "standard": NSIParams(),
        "eps_emu_0.1_phase_0": NSIParams(eps_emu=0.1),
        "eps_emu_0.1_phase_-pi2": NSIParams(eps_emu=0.1, delta_emu=-np.pi / 2),
        "eps_etau_0.1_phase_0": NSIParams(eps_etau=0.1),
        "eps_mutau_0.1_phase_0": NSIParams(eps_mutau=0.1),
    }
    rows = np.genfromtxt(
        csv_path,
        delimiter=",",
        names=True,
        dtype=None,
        encoding="utf-8",
    )
    max_by_scenario: dict[str, float] = {}
    for row in rows:
        scenario = str(row["scenario"])
        e_val = float(row["E_GeV"])
        probs = oscillation_probabilities(
            np.array([e_val]), NOVA.L_km, NOVA.rho_gcc, pmns, nsi_map[scenario]
        )
        diff = max(
            abs(float(probs[0, 0, 1]) - float(row["Pme"])),
            abs(float(probs[0, 1, 1]) - float(row["Pmm"])),
        )
        max_by_scenario[scenario] = max(max_by_scenario.get(scenario, 0.0), diff)

    lines = [
        "## Optional: OscLib CSV vs `numpy_ref`",
        "",
        "| Scenario | Max |dP| (Pme, Pmm) |",
        "|---|---|",
    ]
    for scenario, max_diff in max_by_scenario.items():
        lines.append(f"| `{scenario}` | {max_diff:.2e} |")
    return lines


def generate_report() -> str:
    """Return the complete Markdown validation summary report."""
    lines = [
        "# nuosclab Validation Summary",
        "",
        "## Built-in: `nufast` vs `numpy_ref`",
        "",
        "| Experiment | Mode | Ordering | Case | Max |dP| |",
        "|---|---|---|---|---|",
        *_nufast_rows(),
        "",
        *_nuprobe_section(),
        "",
        *_osclib_section(),
        "",
    ]
    return "\n".join(lines)


if __name__ == "__main__":
    print(generate_report(), end="")
