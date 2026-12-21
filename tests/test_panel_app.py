"""Tests for the live Panel app wiring."""

import numpy as np
from bokeh.models import ColumnDataSource

from nuosclab.app import EXPERIMENT_COLORS, build_panel_app


def test_panel_app_builds_with_controls_and_sources():
    state = build_panel_app()

    assert "experiment" in state.controls
    assert "experiment_logo" in state.controls
    assert "engine" in state.controls
    assert "nuprobe" not in state.controls["engine"].options
    assert {"appearance", "disappearance", "residual", "comparison"} < set(
        state.sources
    )
    assert "grid_2_2" in state.sources
    assert isinstance(state.sources["appearance"], ColumnDataSource)
    assert len(state.sources["appearance"].data["energy_gev"]) == 300
    assert "NOvA" in state.controls["experiment_logo"].object


def test_panel_app_updates_sources_when_controls_change():
    state = build_panel_app()
    before = len(state.sources["appearance"].data["energy_gev"])

    state.controls["n_points"].value = 100
    state.update()

    assert before == 300
    assert len(state.sources["appearance"].data["energy_gev"]) == 100


def test_panel_app_updates_selected_experiment_logo():
    state = build_panel_app()

    state.controls["experiment"].value = "DUNE"
    state.update()

    logo = state.controls["experiment_logo"].object
    assert "DUNE" in logo
    assert EXPERIMENT_COLORS["DUNE"] in logo


def test_panel_app_can_update_3x3_and_experiment_comparison_sources():
    state = build_panel_app()

    state.controls["compare_experiments"].value = True
    state.controls["experiment"].value = "DUNE"
    state.update()

    comparison = state.sources["comparison"].data
    assert {"NOvA", "DUNE", "T2K"} < set(comparison)
    assert {"energy_gev_NOvA", "energy_gev_DUNE", "energy_gev_T2K"} < set(
        comparison
    )
    assert len(state.sources["grid_0_1"].data["live"]) == 300


def test_panel_app_gates_nsi_controls_for_non_nsi_engine():
    state = build_panel_app()
    state.controls["eps_mutau"].value = 0.1
    state.controls["phase_etau"].value = 0.5
    state.controls["phase_mutau"].value = -0.5

    state.controls["engine"].value = "nufast"
    curves = state.update()

    assert state.controls["eps_mutau"].disabled
    assert state.controls["phase_emu"].disabled
    assert state.controls["phase_etau"].disabled
    assert state.controls["phase_mutau"].disabled
    assert state.controls["reset_nsi"].disabled
    assert np.allclose(curves.live, curves.standard)

    state.controls["engine"].value = "numpy_ref"
    curves = state.update()

    assert not state.controls["eps_mutau"].disabled
    assert not state.controls["phase_etau"].disabled
    assert not state.controls["reset_nsi"].disabled
    assert not np.allclose(curves.live, curves.standard)


def test_panel_app_updates_peak_span_and_compare_range():
    from bokeh.models import Span

    state = build_panel_app()
    tabs = state.layout[1][2]
    appearance_plot = tabs[0][0][0].object
    comparison_plot = tabs[2][0].object

    # Switching experiment must move the E_peak Span from NOvA (1.9) to DUNE (2.5)
    state.controls["experiment"].value = "DUNE"
    state.update()
    spans = list(appearance_plot.select({"type": Span}))
    assert any(np.isclose(span.location, 2.5) for span in spans)

    # Compare mode must widen x_range to cover all experiments (0.1 - 10.0 GeV)
    state.controls["experiment"].value = "T2K"
    state.controls["compare_experiments"].value = True
    state.update()
    assert np.isclose(comparison_plot.x_range.start, 0.1)
    assert np.isclose(comparison_plot.x_range.end, 10.0)


def test_panel_app_scales_residual_y_range_for_large_nsi():
    state = build_panel_app()
    tabs = state.layout[1][2]
    residual_plot = tabs[0][1].object

    state.controls["eps_mutau"].value = 0.30
    state.controls["phase_mutau"].value = 0.0
    state.update()

    res = state.sources["residual"].data
    max_abs = max(np.max(np.abs(res["appearance"])), np.max(np.abs(res["disappearance"])))
    assert residual_plot.y_range.end >= max_abs
    assert residual_plot.y_range.start <= -max_abs


def test_panel_app_supports_theme_mass_ordering_resets_and_csv_export():
    state = build_panel_app()

    # Theme switch updates plot background and logo accent color
    state.controls["theme"].value = "dracula"
    state.update()
    tabs = state.layout[1][2]
    appearance_plot = tabs[0][0][0].object
    assert appearance_plot.background_fill_color == "#282a36"
    assert "#8be9fd" in state.controls["experiment_logo"].object

    # Mass ordering and NSI phase sliders flow into compute_curves
    state.controls["mass_ordering"].value = "IO"
    state.controls["phase_etau"].value = 1.2
    state.controls["eps_etau"].value = 0.1
    curves = state.update()
    assert curves.config.pmns.dm31 < 0
    assert np.isclose(curves.config.nsi.delta_etau, 1.2)
    assert "IO" in state.controls["export_csv"].filename

    # CSV export returns header + requested number of data rows
    payload = state.controls["export_csv"].callback().getvalue().strip().splitlines()
    assert payload[0].startswith("E_GeV,P_app_live,")
    assert len(payload) == state.controls["n_points"].value + 1

    # Reset buttons restore defaults
    state.controls["reset_pmns"].clicks += 1
    state.controls["reset_nsi"].clicks += 1
    assert state.controls["mass_ordering"].value == "NO"
    assert state.controls["eps_etau"].value == 0.0
    assert state.controls["phase_etau"].value == 0.0


def test_panel_app_etau_degeneracy_tab_is_lazy_and_computes_on_demand():
    state = build_panel_app()
    tabs = state.layout[1][2]
    degen_tab = tabs[3]
    plots_container = degen_tab[3]

    # Lazy: placeholder shown before tab is opened
    assert len(plots_container.objects) == 1

    # Switching to the tab populates profile + slider + fixed-dCP plots
    tabs.active = 3
    assert len(plots_container.objects) == 3

    # Theme switching updates the degeneracy plots cleanly
    state.controls["theme"].value = "dracula"
    assert plots_container.objects[0].object.background_fill_color == "#282a36"
    assert plots_container.objects[2].object.background_fill_color == "#282a36"
