"""Panel app for interactive scientific exploration."""

from __future__ import annotations

import io
from dataclasses import dataclass, field

import numpy as np

from . import __version__
from .core import ExplorerConfig, ExplorerCurves, compute_curves
from .degeneracy import (
    EtauDegeneracyConfig,
    compute_etau_degeneracy,
    compute_etau_profile,
)
from .engines import ENGINE_REGISTRY, get_engine
from .physics import NSIParams, PMNSParams
from .plotting import (
    make_bokeh_etau_degeneracy,
    make_bokeh_etau_profile,
    update_bokeh_etau_degeneracy,
    update_bokeh_etau_profile,
)
from .presets import PRESETS
from .themes import LIGHT_THEME, AppTheme, apply_bokeh_theme, get_theme, list_themes

# Keep Panel widget `name=` (not `label=`) while pages.yml pins panel==1.8.10,
# where Widget.label does not exist yet.
EXPERIMENT_COLORS = dict(LIGHT_THEME.experiment_colors)
EXPERIMENT_LOGO_SUBTITLES = {
    "NOvA": "Off-axis long-baseline",
    "DUNE": "Deep underground neutrinos",
    "T2K": "Tokai to Kamioka",
}
FLAVOR_LABELS = ("e", "mu", "tau")
_NSI_CONTROL_NAMES = (
    "eps_emu",
    "eps_etau",
    "eps_mutau",
    "phase_emu",
    "phase_etau",
    "phase_mutau",
    "reset_nsi",
)
_DEFAULT_PMNS = PMNSParams()
_DEFAULT_SIN2_TH23 = float(np.sin(_DEFAULT_PMNS.th23) ** 2)
_DEFAULT_ABS_DM32 = float(abs(_DEFAULT_PMNS.dm31 - _DEFAULT_PMNS.dm21))
_ETAU_TAB_INDEX = 3
_NOVA_NSI_PAPER_POINT = {
    "experiment": "NOvA",
    "mass_ordering": "NO",
    "sin2_th23": 0.57,
    "abs_dm32": 2.41,
    "delta_cp": round(0.82 * np.pi, 2),
    "etau_energy": 1.9,
    "etau_delta_cp_nsi": round(0.96 * np.pi, 2),
}


@dataclass
class _PlotHandles:
    """Explicit Bokeh object references for safe live updates."""

    plots: dict[str, object]
    grid_plots: dict[str, object]
    residual: object
    comparison: object
    live_renderers: list[object] = field(default_factory=list)
    reference_renderers: list[object] = field(default_factory=list)
    nominal_renderers: list[object] = field(default_factory=list)
    peak_spans: list[object] = field(default_factory=list)
    compare_peak_spans: dict[str, object] = field(default_factory=dict)
    residual_app_renderer: object | None = None
    residual_disapp_renderer: object | None = None
    comparison_renderers: dict[str, object] = field(default_factory=dict)

    @property
    def all_plots(self) -> list[object]:
        return (
            list(self.plots.values())
            + [self.residual, self.comparison]
            + list(self.grid_plots.values())
        )


@dataclass(frozen=True)
class AppState:
    """Mutable Panel app components useful for tests and embedding."""

    layout: object
    sources: dict[str, object]
    controls: dict[str, object]
    update: object


def build_panel_app() -> AppState:
    """Build the live Panel/Bokeh scientific app."""
    import panel as pn

    pn.extension("bokeh")

    experiments = list(PRESETS)
    engine_options = _available_engine_options()
    theme_options = {theme.display_name: theme.name for theme in list_themes()}

    experiment = pn.widgets.Select(name="Experiment", value="NOvA", options=experiments)
    engine = pn.widgets.Select(name="Engine", value="numpy_ref", options=engine_options)
    antineutrino = pn.widgets.Checkbox(name="Antineutrino mode", value=False)
    compare_experiments = pn.widgets.Checkbox(name="Compare experiments", value=False)
    mass_ordering = pn.widgets.Select(
        name="Mass ordering",
        value="NO",
        options=["NO", "IO"],
    )
    sin2_th23 = pn.widgets.FloatSlider(
        name="sin^2(theta_23)",
        start=0.35,
        end=0.65,
        step=0.005,
        value=round(_DEFAULT_SIN2_TH23, 3),
    )
    abs_dm32 = pn.widgets.FloatSlider(
        name="|dm^2_32| (1e-3 eV^2)",
        start=2.0,
        end=2.8,
        step=0.01,
        value=round(_DEFAULT_ABS_DM32 * 1e3, 2),
    )
    delta_cp = pn.widgets.FloatSlider(
        name="delta CP (rad)",
        start=-np.pi,
        end=np.pi,
        step=0.05,
        value=_DEFAULT_PMNS.delta_cp,
    )
    reset_pmns = pn.widgets.Button(name="Reset PMNS", button_type="default")

    eps_emu = pn.widgets.FloatSlider(name="|eps e-mu|", start=0.0, end=0.30, step=0.005)
    eps_etau = pn.widgets.FloatSlider(name="|eps e-tau|", start=0.0, end=0.30, step=0.005)
    eps_mutau = pn.widgets.FloatSlider(
        name="|eps mu-tau|",
        start=0.0,
        end=0.30,
        step=0.005,
    )
    phase_emu = pn.widgets.FloatSlider(
        name="delta e-mu (rad)",
        start=-np.pi,
        end=np.pi,
        step=0.05,
        value=0.0,
    )
    phase_etau = pn.widgets.FloatSlider(
        name="delta e-tau (rad)",
        start=-np.pi,
        end=np.pi,
        step=0.05,
        value=0.0,
    )
    phase_mutau = pn.widgets.FloatSlider(
        name="delta mu-tau (rad)",
        start=-np.pi,
        end=np.pi,
        step=0.05,
        value=0.0,
    )
    reset_nsi = pn.widgets.Button(name="Reset NSI", button_type="default")

    theme_select = pn.widgets.Select(
        name="Theme",
        value="light",
        options=theme_options,
    )
    n_points = pn.widgets.IntSlider(name="Points", start=50, end=800, step=50, value=300)

    nova_preset = PRESETS["NOvA"]
    etau_energy = pn.widgets.FloatSlider(
        name="E (GeV)",
        start=nova_preset.E_range[0],
        end=nova_preset.E_range[1],
        step=0.05,
        value=nova_preset.E_peak,
    )
    etau_tolerance = pn.widgets.IntSlider(
        name="Tolerance (%)",
        start=1,
        end=30,
        step=1,
        value=10,
    )
    etau_delta_cp_nsi = pn.widgets.FloatSlider(
        name="NSI delta CP (rad)",
        start=-np.pi,
        end=np.pi,
        step=0.05,
        value=0.0,
    )
    etau_average = pn.widgets.RadioButtonGroup(
        name="Energy average",
        options=["Off", "Rate", "Spectrum"],
        value="Off",
    )
    etau_sigma = pn.widgets.FloatSlider(
        name="Flux width sigma (GeV)",
        start=0.05,
        end=1.5,
        step=0.05,
        value=round(0.2 * nova_preset.E_peak, 2),
    )
    nova_point = pn.widgets.Button(
        name="NOvA NSI-paper SO point",
        button_type="default",
    )
    compute_etau_btn = pn.widgets.Button(
        name="Compute / Refresh map",
        button_type="primary",
    )

    controls: dict[str, object] = {
        "experiment": experiment,
        "engine": engine,
        "antineutrino": antineutrino,
        "compare_experiments": compare_experiments,
        "mass_ordering": mass_ordering,
        "sin2_th23": sin2_th23,
        "abs_dm32": abs_dm32,
        "delta_cp": delta_cp,
        "reset_pmns": reset_pmns,
        "eps_emu": eps_emu,
        "eps_etau": eps_etau,
        "eps_mutau": eps_mutau,
        "phase_emu": phase_emu,
        "phase_etau": phase_etau,
        "phase_mutau": phase_mutau,
        "reset_nsi": reset_nsi,
        "theme": theme_select,
        "n_points": n_points,
        "etau_energy": etau_energy,
        "etau_tolerance": etau_tolerance,
        "etau_delta_cp_nsi": etau_delta_cp_nsi,
        "etau_average": etau_average,
        "etau_sigma": etau_sigma,
        "nova_point": nova_point,
        "compute_etau": compute_etau_btn,
    }

    _sync_nsi_controls(controls)
    initial_theme = get_theme(theme_select.value)
    initial = _compute_from_controls(controls)
    latest_curves = [initial]
    sources = _make_sources(initial)
    handles = _build_plot_handles(initial, sources, initial_theme)

    export_csv = pn.widgets.FileDownload(
        callback=lambda: io.StringIO(_curves_to_csv(latest_curves[0])),
        filename=_export_filename(initial),
        label="Export CSV",
        button_type="primary",
    )
    controls["export_csv"] = export_csv

    logo = pn.pane.HTML(
        _experiment_logo_html(initial.config.experiment, initial_theme),
        min_height=118,
        sizing_mode="stretch_width",
    )
    controls["experiment_logo"] = logo

    status = pn.pane.HTML(
        _status_html(initial, initial_theme, compare=False),
        sizing_mode="stretch_width",
    )
    metrics = pn.pane.HTML(
        _metrics_html(initial, initial_theme),
        sizing_mode="stretch_width",
    )
    controls["metrics"] = metrics

    suppress_updates = [False]
    etau_plots_container = pn.Column(
        pn.pane.Markdown(
            "_Open this tab or click **Compute / Refresh map** to compute the "
            "NSI ε_eτ degeneracy maps on demand (lazy-loaded to keep web startup "
            "fast)._",
            sizing_mode="stretch_width",
        ),
        sizing_mode="stretch_width",
    )
    degen_state: dict[str, object] = {
        "built": False,
        "dirty_curves": True,
        "profile_key": None,
        "profile_map": None,
        "etau_plot": None,
        "profile_plot": None,
    }

    def _sync_etau_energy() -> None:
        preset = PRESETS[experiment.value]
        if (etau_energy.start, etau_energy.end) != preset.E_range:
            start, end = preset.E_range
            etau_energy.param.update(start=start, end=end, value=preset.E_peak)
            etau_sigma.value = round(0.2 * preset.E_peak, 2)

    def _ensure_etau(force_profile: bool = False) -> None:
        theme = get_theme(theme_select.value)
        _sync_etau_energy()
        dmap = compute_etau_degeneracy(
            _etau_config(controls, delta_cp_nsi=float(etau_delta_cp_nsi.value))
        )
        pkey = _etau_profile_key(controls)
        need_profile = force_profile or (pkey != degen_state["profile_key"])
        if need_profile:
            pmap = compute_etau_profile(_etau_config(controls))
            degen_state["profile_key"] = pkey
            degen_state["profile_map"] = pmap
        else:
            pmap = degen_state["profile_map"]
        tol = float(etau_tolerance.value) / 100.0
        if not degen_state["built"]:
            etau_plot = make_bokeh_etau_degeneracy(dmap, theme=theme)
            profile_plot = make_bokeh_etau_profile(pmap, tol, theme=theme)
            profile_plot.x_range = etau_plot.x_range
            profile_plot.y_range = etau_plot.y_range
            degen_state["etau_plot"] = etau_plot
            degen_state["profile_plot"] = profile_plot
            degen_state["built"] = True
            etau_plots_container.objects = [
                profile_plot,
                etau_delta_cp_nsi,
                etau_plot,
            ]
        else:
            update_bokeh_etau_degeneracy(degen_state["etau_plot"], dmap, theme=theme)
            update_bokeh_etau_profile(degen_state["profile_plot"], pmap, tol, theme=theme)
        degen_state["dirty_curves"] = False

    def _refresh_etau_fast() -> None:
        if not degen_state["built"]:
            degen_state["dirty_curves"] = True
            return
        theme = get_theme(theme_select.value)
        _sync_etau_energy()
        dmap = compute_etau_degeneracy(
            _etau_config(controls, delta_cp_nsi=float(etau_delta_cp_nsi.value))
        )
        update_bokeh_etau_degeneracy(degen_state["etau_plot"], dmap, theme=theme)
        degen_state["dirty_curves"] = False

    def _refresh_etau_profile() -> None:
        if not degen_state["built"]:
            degen_state["dirty_curves"] = True
            return
        theme = get_theme(theme_select.value)
        pkey = _etau_profile_key(controls)
        if pkey != degen_state["profile_key"]:
            degen_state["profile_key"] = pkey
            degen_state["profile_map"] = compute_etau_profile(_etau_config(controls))
        update_bokeh_etau_profile(
            degen_state["profile_plot"],
            degen_state["profile_map"],
            float(etau_tolerance.value) / 100.0,
            theme=theme,
        )

    def update(*_events: object) -> ExplorerCurves:
        if suppress_updates[0]:
            return latest_curves[0]
        _sync_nsi_controls(controls)
        _sync_etau_energy()
        theme = get_theme(controls["theme"].value)
        compare = bool(controls["compare_experiments"].value)
        curves = _compute_from_controls(controls)
        latest_curves[0] = curves
        _update_sources(curves, sources, compare)
        _update_plots(curves, handles, theme, compare)
        export_csv.filename = _export_filename(curves)
        logo.object = _experiment_logo_html(curves.config.experiment, theme)
        status.object = _status_html(curves, theme, compare)
        metrics.object = _metrics_html(curves, theme)
        sidebar.styles = _sidebar_styles(theme)
        main.styles = _main_styles(theme)
        layout.styles = {"background": theme.page_bg}
        if degen_state["built"]:
            if tabs.active == _ETAU_TAB_INDEX:
                _refresh_etau_fast()
            else:
                degen_state["dirty_curves"] = True
        return curves

    def _on_reset_pmns(_event: object) -> None:
        suppress_updates[0] = True
        try:
            mass_ordering.value = "NO"
            sin2_th23.value = round(_DEFAULT_SIN2_TH23, 3)
            abs_dm32.value = round(_DEFAULT_ABS_DM32 * 1e3, 2)
            delta_cp.value = _DEFAULT_PMNS.delta_cp
        finally:
            suppress_updates[0] = False
        update()

    def _on_reset_nsi(_event: object) -> None:
        suppress_updates[0] = True
        try:
            eps_emu.value = 0.0
            eps_etau.value = 0.0
            eps_mutau.value = 0.0
            phase_emu.value = 0.0
            phase_etau.value = 0.0
            phase_mutau.value = 0.0
        finally:
            suppress_updates[0] = False
        update()

    def _on_tab_change(event: object) -> None:
        if getattr(event, "new", None) == _ETAU_TAB_INDEX and (
            not degen_state["built"] or degen_state["dirty_curves"]
        ):
            _ensure_etau()

    def _on_compute_etau(_event: object) -> None:
        _ensure_etau(force_profile=True)

    def _on_nova_point(_event: object) -> None:
        suppress_updates[0] = True
        try:
            for key, value in _NOVA_NSI_PAPER_POINT.items():
                controls[key].value = value
        finally:
            suppress_updates[0] = False
        update()
        _ensure_etau()

    def _on_etau_fast(_event: object) -> None:
        if tabs.active == _ETAU_TAB_INDEX:
            _refresh_etau_fast()
        else:
            degen_state["dirty_curves"] = True

    def _on_etau_profile(_event: object) -> None:
        if tabs.active == _ETAU_TAB_INDEX:
            _refresh_etau_profile()
        else:
            degen_state["dirty_curves"] = True

    def _on_theme_change(_event: object) -> None:
        if degen_state["built"]:
            theme = get_theme(theme_select.value)
            from bokeh.models import ColorBar

            for plot in (degen_state["etau_plot"], degen_state["profile_plot"]):
                apply_bokeh_theme(plot, theme)
                for cbar in plot.select({"type": ColorBar}):
                    cbar.background_fill_color = theme.panel_bg
                    cbar.title_text_color = theme.text_color
                    cbar.major_label_text_color = theme.muted_text
            tol = degen_state["profile_plot"].select_one({"name": "profile_tolerance"})
            if tol is not None:
                tol.glyph.line_color = (
                    "#f8f8f2" if theme.is_dark else "#111827"
                )
            nu = degen_state["etau_plot"].select_one({"name": "etau_nu"})
            nubar = degen_state["etau_plot"].select_one({"name": "etau_nubar"})
            joint = degen_state["etau_plot"].select_one({"name": "etau_joint"})
            if nu is not None:
                nu.glyph.line_color = theme.live_nu_color
            if nubar is not None:
                nubar.glyph.line_color = theme.live_nubar_color
            if joint is not None:
                joint.glyph.fill_color = theme.text_color
                joint.glyph.line_color = theme.plot_bg

    reset_pmns.on_click(_on_reset_pmns)
    reset_nsi.on_click(_on_reset_nsi)
    compute_etau_btn.on_click(_on_compute_etau)
    nova_point.on_click(_on_nova_point)

    for widget in (
        experiment,
        engine,
        antineutrino,
        compare_experiments,
        mass_ordering,
        sin2_th23,
        abs_dm32,
        delta_cp,
        eps_emu,
        eps_etau,
        eps_mutau,
        phase_emu,
        phase_etau,
        phase_mutau,
        theme_select,
        n_points,
    ):
        widget.param.watch(update, "value")
    theme_select.param.watch(_on_theme_change, "value")
    for widget in (etau_energy, etau_delta_cp_nsi, etau_average, etau_sigma):
        widget.param.watch(_on_etau_fast, "value")
    for widget in (delta_cp, sin2_th23, abs_dm32, etau_energy, etau_sigma):
        widget.param.watch(_on_etau_profile, "value_throttled")
    for widget in (experiment, mass_ordering, etau_tolerance, etau_average):
        widget.param.watch(_on_etau_profile, "value")

    accordion = pn.Accordion(
        ("Beam & Engine", pn.Column(experiment, engine, antineutrino, compare_experiments)),
        (
            "PMNS Parameters",
            pn.Column(mass_ordering, sin2_th23, abs_dm32, delta_cp, reset_pmns),
        ),
        (
            "NSI Parameters",
            pn.Column(
                eps_emu,
                phase_emu,
                eps_etau,
                phase_etau,
                eps_mutau,
                phase_mutau,
                reset_nsi,
            ),
        ),
        ("Display & Export", pn.Column(theme_select, n_points, export_csv)),
        active=[0, 1, 2],
        sizing_mode="stretch_width",
    )

    sidebar = pn.Column(
        pn.pane.HTML(
            f"<div style='display:flex;align-items:baseline;gap:6px;'>"
            f"<span style='font-size:20px;font-weight:800;letter-spacing:0.01em;'>"
            f"nuosclab</span>"
            f"<span style='font-size:12px;font-weight:500;opacity:0.7;'>"
            f"v{__version__}</span>"
            f"<a href='https://gavinsdavies.github.io/nuosclab/' target='_blank' "
            f"rel='noopener' style='margin-left:auto;font-size:11px;font-weight:600;"
            f"color:inherit;opacity:0.78;text-decoration:none;"
            f"border-bottom:1px dotted currentColor;'>Fast JS →</a></div>",
            sizing_mode="stretch_width",
        ),
        logo,
        accordion,
        width=300,
        sizing_mode="fixed",
        styles=_sidebar_styles(initial_theme),
    )

    summary = pn.Column(
        pn.Row(*handles.plots.values(), sizing_mode="stretch_width"),
        handles.residual,
        sizing_mode="stretch_width",
    )
    grid = pn.GridBox(*handles.grid_plots.values(), ncols=3, sizing_mode="stretch_width")
    compare_tab = pn.Column(handles.comparison, sizing_mode="stretch_width")
    degeneracy_tab = pn.Column(
        pn.pane.Markdown(
            "Find where an NSI hypothesis (|ε_eτ|, φ_eτ, its own δ_CP) reproduces "
            "the standard P(νμ → νe) probability set in the sidebar. "
            "**Top:** δ_CP^NSI profiled at each grid point (NOvA-style island "
            "near 3π/2, arXiv:2403.07266). **Bottom:** fixed δ_CP^NSI zero "
            "contours for ν (solid) and ν̄ (dashed). Both use `numpy_ref` and "
            "load lazily when this tab opens.",
            sizing_mode="stretch_width",
        ),
        pn.Row(
            etau_energy,
            etau_tolerance,
            nova_point,
            compute_etau_btn,
            sizing_mode="stretch_width",
        ),
        pn.Row(
            pn.Column("Energy average", etau_average),
            etau_sigma,
            sizing_mode="stretch_width",
        ),
        etau_plots_container,
        sizing_mode="stretch_width",
    )
    tabs = pn.Tabs(
        ("Summary", summary),
        ("3x3", grid),
        ("Compare", compare_tab),
        ("NSI e-tau degeneracy", degeneracy_tab),
        sizing_mode="stretch_width",
    )
    tabs.param.watch(_on_tab_change, "active")
    main = pn.Column(
        status,
        metrics,
        tabs,
        sizing_mode="stretch_width",
        styles=_main_styles(initial_theme),
    )
    layout = pn.Row(
        sidebar,
        main,
        sizing_mode="stretch_width",
        styles={"background": initial_theme.page_bg},
    )
    layout.servable(title="nuosclab")

    return AppState(layout=layout, sources=sources, controls=controls, update=update)


def _sidebar_styles(theme: AppTheme) -> dict[str, str]:
    return {
        "background": theme.panel_bg,
        "color": theme.text_color,
        "border-right": f"1px solid {theme.border_color}",
        "padding": "12px",
    }


def _main_styles(theme: AppTheme) -> dict[str, str]:
    return {
        "background": theme.page_bg,
        "color": theme.text_color,
        "padding": "12px 16px",
    }


def _engine_supports_nsi(engine_name: str) -> bool:
    return get_engine(engine_name).metadata.capabilities.nsi


def _sync_nsi_controls(controls: dict[str, object]) -> None:
    """Disable NSI controls when the selected engine has no NSI support."""
    disabled = not _engine_supports_nsi(controls["engine"].value)
    for name in _NSI_CONTROL_NAMES:
        controls[name].disabled = disabled


def _available_engine_options() -> list[str]:
    return [
        metadata.name
        for metadata in ENGINE_REGISTRY.metadata()
        if metadata.availability == "available"
    ]


def _experiment_logo_html(experiment: str, theme: AppTheme = LIGHT_THEME) -> str:
    color = theme.experiment_colors.get(
        experiment,
        EXPERIMENT_COLORS.get(experiment, theme.muted_text),
    )
    subtitle = EXPERIMENT_LOGO_SUBTITLES.get(experiment, "Long-baseline neutrinos")
    return f"""
    <div style="
        box-sizing: border-box;
        width: 100%;
        min-height: 106px;
        border: 1px solid {theme.border_color};
        border-left: 8px solid {color};
        border-radius: 8px;
        background: {theme.page_bg};
        padding: 12px 14px;
        font-family: system-ui, -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif;
    ">
      <div style="
          color: {color};
          font-size: 30px;
          line-height: 1;
          font-weight: 800;
          letter-spacing: 0;
      ">{experiment}</div>
      <div style="
          margin-top: 6px;
          color: {theme.muted_text};
          font-size: 13px;
          font-weight: 600;
      ">{subtitle}</div>
      <div style="
          margin-top: 10px;
          height: 5px;
          border-radius: 999px;
          background: linear-gradient(90deg, {color}, {theme.border_color});
      "></div>
    </div>
    """


def _build_pmns_from_controls(controls: dict[str, object]) -> PMNSParams:
    s2_23 = float(np.clip(controls["sin2_th23"].value, 0.0, 1.0))
    th23 = float(np.arcsin(np.sqrt(s2_23)))
    abs_dm32_ev2 = float(controls["abs_dm32"].value) * 1e-3
    sign = -1.0 if controls["mass_ordering"].value == "IO" else 1.0
    dm31 = sign * abs_dm32_ev2 + _DEFAULT_PMNS.dm21
    return PMNSParams(
        th23=th23,
        dm31=dm31,
        delta_cp=float(controls["delta_cp"].value),
    )


def _compute_from_controls(controls: dict[str, object]) -> ExplorerCurves:
    pmns = _build_pmns_from_controls(controls)
    if _engine_supports_nsi(controls["engine"].value):
        nsi = NSIParams(
            eps_emu=float(controls["eps_emu"].value),
            eps_etau=float(controls["eps_etau"].value),
            eps_mutau=float(controls["eps_mutau"].value),
            delta_emu=float(controls["phase_emu"].value),
            delta_etau=float(controls["phase_etau"].value),
            delta_mutau=float(controls["phase_mutau"].value),
        )
    else:
        nsi = NSIParams()
    return compute_curves(
        ExplorerConfig(
            experiment=controls["experiment"].value,
            engine=controls["engine"].value,
            pmns=pmns,
            nsi=nsi,
            antineutrino=bool(controls["antineutrino"].value),
            n_points=int(controls["n_points"].value),
        )
    )


def _make_sources(curves: ExplorerCurves) -> dict[str, object]:
    from bokeh.models import ColumnDataSource

    sources = {
        "appearance": ColumnDataSource(_channel_data(curves, 0)),
        "disappearance": ColumnDataSource(_channel_data(curves, 1)),
        "residual": ColumnDataSource(_residual_data(curves)),
        "comparison": ColumnDataSource(_comparison_data(curves, compare=False)),
    }
    for beta in range(3):
        for alpha in range(3):
            sources[f"grid_{beta}_{alpha}"] = ColumnDataSource(
                _grid_channel_data(curves, beta, alpha)
            )
    return sources


def _update_sources(
    curves: ExplorerCurves,
    sources: dict[str, object],
    compare: bool,
) -> None:
    sources["appearance"].data = _channel_data(curves, 0)
    sources["disappearance"].data = _channel_data(curves, 1)
    sources["residual"].data = _residual_data(curves)
    sources["comparison"].data = _comparison_data(curves, compare)
    for beta in range(3):
        for alpha in range(3):
            sources[f"grid_{beta}_{alpha}"].data = _grid_channel_data(
                curves,
                beta,
                alpha,
            )


def _channel_data(curves: ExplorerCurves, beta: int) -> dict[str, np.ndarray]:
    src = 1
    return {
        "energy_gev": curves.energy_gev,
        "live": curves.live[:, beta, src],
        "standard": curves.standard[:, beta, src],
        "nominal": curves.nominal[:, beta, src],
    }


def _grid_channel_data(
    curves: ExplorerCurves,
    beta: int,
    alpha: int,
) -> dict[str, np.ndarray]:
    return {
        "energy_gev": curves.energy_gev,
        "live": curves.live[:, beta, alpha],
        "standard": curves.standard[:, beta, alpha],
    }


def _residual_data(curves: ExplorerCurves) -> dict[str, np.ndarray]:
    src = 1
    return {
        "energy_gev": curves.energy_gev,
        "appearance": curves.live[:, 0, src] - curves.standard[:, 0, src],
        "disappearance": curves.live[:, 1, src] - curves.standard[:, 1, src],
    }


def _comparison_data(curves: ExplorerCurves, compare: bool) -> dict[str, np.ndarray]:
    src = 1
    data: dict[str, np.ndarray] = {}
    names = list(PRESETS) if compare else [curves.preset.name]
    for name in names:
        config = ExplorerConfig(
            experiment=name,
            engine=curves.config.engine,
            pmns=curves.config.pmns,
            nsi=curves.config.nsi,
            antineutrino=curves.config.antineutrino,
            n_points=curves.config.n_points,
            include_standard=False,
            include_nominal=False,
        )
        experiment_curves = compute_curves(config)
        data[f"energy_gev_{name}"] = experiment_curves.energy_gev
        data[name] = experiment_curves.live[:, 0, src]
    for name in PRESETS:
        if name not in data:
            data[f"energy_gev_{name}"] = curves.energy_gev
            data[name] = np.full_like(curves.energy_gev, np.nan)
    return data


def _channel_axis_label(src: int, dst: int, antineutrino: bool) -> str:
    particle = "nubar" if antineutrino else "nu"
    return f"P({particle}_{FLAVOR_LABELS[src]} -> {particle}_{FLAVOR_LABELS[dst]})"


def _comparison_x_range(curves: ExplorerCurves, compare: bool) -> tuple[float, float]:
    if not compare:
        return curves.preset.E_range
    low = min(preset.E_range[0] for preset in PRESETS.values())
    high = max(preset.E_range[1] for preset in PRESETS.values())
    return (low, high)


def _residual_y_range(curves: ExplorerCurves) -> tuple[float, float]:
    src = 1
    app_res = curves.live[:, 0, src] - curves.standard[:, 0, src]
    dis_res = curves.live[:, 1, src] - curves.standard[:, 1, src]
    max_abs = float(max(np.max(np.abs(app_res)), np.max(np.abs(dis_res))))
    half = max(0.10, min(1.05, 1.15 * max_abs))
    return (-half, half)


def _build_plot_handles(
    curves: ExplorerCurves,
    sources: dict[str, object],
    theme: AppTheme,
) -> _PlotHandles:
    from bokeh.models import HoverTool, Span
    from bokeh.plotting import figure

    exp_color = theme.experiment_colors.get(curves.preset.name, theme.live_nu_color)
    handles = _PlotHandles(
        plots={},
        grid_plots={},
        residual=None,
        comparison=None,
    )

    for key, dst, title in (
        ("appearance", 0, "Appearance"),
        ("disappearance", 1, "Disappearance"),
    ):
        plot = figure(
            title=title,
            x_axis_label="E (GeV)",
            y_axis_label=_channel_axis_label(1, dst, curves.config.antineutrino),
            height=420,
            sizing_mode="stretch_width",
            x_range=curves.preset.E_range,
            y_range=(-0.02, 1.05),
            tools="pan,wheel_zoom,box_zoom,reset,save",
        )
        nom = plot.line(
            "energy_gev",
            "nominal",
            source=sources[key],
            line_color=theme.nominal_color,
            line_dash="dotted",
            line_width=1.5,
            legend_label="Nominal PMNS",
        )
        ref = plot.line(
            "energy_gev",
            "standard",
            source=sources[key],
            line_color=theme.reference_color,
            line_dash="dashed",
            line_width=1.8,
            legend_label="NSI = 0",
        )
        live = plot.line(
            "energy_gev",
            "live",
            source=sources[key],
            line_color=exp_color,
            line_width=2.4,
            legend_label="Live",
        )
        span = Span(
            location=curves.preset.E_peak,
            dimension="height",
            line_color=theme.peak_line_color,
            line_dash="dotted",
            line_width=1.2,
        )
        plot.add_layout(span)
        plot.add_tools(
            HoverTool(
                tooltips=[
                    ("E (GeV)", "@energy_gev{0.000}"),
                    ("Live", "@live{0.0000}"),
                    ("NSI = 0", "@standard{0.0000}"),
                    ("Nominal", "@nominal{0.0000}"),
                ],
                mode="vline",
                renderers=[live],
            )
        )
        plot.legend.location = "top_right"
        plot.legend.click_policy = "hide"
        apply_bokeh_theme(plot, theme)

        handles.plots[key] = plot
        handles.nominal_renderers.append(nom)
        handles.reference_renderers.append(ref)
        handles.live_renderers.append(live)
        handles.peak_spans.append(span)

    for beta in range(3):
        for alpha in range(3):
            key = f"grid_{beta}_{alpha}"
            plot = figure(
                title=_channel_axis_label(alpha, beta, curves.config.antineutrino),
                x_axis_label="E (GeV)" if beta == 2 else "",
                y_axis_label="Probability" if alpha == 0 else "",
                height=250,
                sizing_mode="stretch_width",
                x_range=curves.preset.E_range,
                y_range=(-0.02, 1.05),
                tools="pan,wheel_zoom,box_zoom,reset,save",
            )
            ref = plot.line(
                "energy_gev",
                "standard",
                source=sources[key],
                line_color=theme.reference_color,
                line_dash="dashed",
                line_width=1.4,
                legend_label="NSI = 0",
            )
            live = plot.line(
                "energy_gev",
                "live",
                source=sources[key],
                line_color=exp_color,
                line_width=1.9,
                legend_label="Live",
            )
            span = Span(
                location=curves.preset.E_peak,
                dimension="height",
                line_color=theme.peak_line_color,
                line_dash="dotted",
                line_width=1.0,
            )
            plot.add_layout(span)
            plot.add_tools(
                HoverTool(
                    tooltips=[
                        ("E (GeV)", "@energy_gev{0.000}"),
                        ("Live", "@live{0.0000}"),
                        ("NSI = 0", "@standard{0.0000}"),
                    ],
                    mode="vline",
                    renderers=[live],
                )
            )
            plot.legend.location = "top_right"
            plot.legend.click_policy = "hide"
            apply_bokeh_theme(plot, theme)

            handles.grid_plots[key] = plot
            handles.reference_renderers.append(ref)
            handles.live_renderers.append(live)
            handles.peak_spans.append(span)

    res_lo, res_hi = _residual_y_range(curves)
    residual = figure(
        title="Live - NSI = 0 residuals",
        x_axis_label="E (GeV)",
        y_axis_label="Probability difference",
        height=300,
        sizing_mode="stretch_width",
        x_range=curves.preset.E_range,
        y_range=(res_lo, res_hi),
        tools="pan,wheel_zoom,box_zoom,reset,save",
    )
    res_app = residual.line(
        "energy_gev",
        "appearance",
        source=sources["residual"],
        line_color=theme.residual_app_color,
        line_width=2.0,
        legend_label="Appearance",
    )
    res_dis = residual.line(
        "energy_gev",
        "disappearance",
        source=sources["residual"],
        line_color=theme.residual_disapp_color,
        line_width=2.0,
        legend_label="Disappearance",
    )
    residual.add_layout(
        Span(
            location=0.0,
            dimension="width",
            line_color=theme.axis_color,
            line_width=1.0,
        )
    )
    residual.add_tools(
        HoverTool(
            tooltips=[
                ("E (GeV)", "@energy_gev{0.000}"),
                ("dP(app)", "@appearance{+0.0000}"),
                ("dP(disapp)", "@disappearance{+0.0000}"),
            ],
            mode="vline",
            renderers=[res_app],
        )
    )
    residual.legend.location = "top_right"
    residual.legend.click_policy = "hide"
    apply_bokeh_theme(residual, theme)
    handles.residual = residual
    handles.residual_app_renderer = res_app
    handles.residual_disapp_renderer = res_dis

    comparison = figure(
        title="Appearance comparison",
        x_axis_label="E (GeV)",
        y_axis_label=_channel_axis_label(1, 0, curves.config.antineutrino),
        height=520,
        sizing_mode="stretch_width",
        x_range=_comparison_x_range(curves, compare=False),
        y_range=(-0.02, 0.25),
        tools="pan,wheel_zoom,box_zoom,reset,save",
    )
    for name, preset in PRESETS.items():
        line_color = theme.experiment_colors.get(
            name,
            EXPERIMENT_COLORS.get(name, theme.live_nu_color),
        )
        renderer = comparison.line(
            f"energy_gev_{name}",
            name,
            source=sources["comparison"],
            line_color=line_color,
            line_width=2.2,
            legend_label=name,
        )
        handles.comparison_renderers[name] = renderer
        peak_span = Span(
            location=preset.E_peak,
            dimension="height",
            line_color=line_color,
            line_dash="dotted",
            line_width=1.0,
            visible=(name == curves.preset.name),
        )
        comparison.add_layout(peak_span)
        handles.compare_peak_spans[name] = peak_span
        comparison.add_tools(
            HoverTool(
                tooltips=[
                    ("Experiment", name),
                    ("E (GeV)", f"@energy_gev_{name}{{0.000}}"),
                    ("P(app)", f"@{name}{{0.0000}}"),
                ],
                renderers=[renderer],
            )
        )
    comparison.legend.location = "top_right"
    comparison.legend.click_policy = "hide"
    apply_bokeh_theme(comparison, theme)
    handles.comparison = comparison

    return handles


def _update_plots(
    curves: ExplorerCurves,
    handles: _PlotHandles,
    theme: AppTheme,
    compare: bool,
) -> None:
    # Keep energy ranges in sync
    for plot in list(handles.plots.values()) + [handles.residual] + list(
        handles.grid_plots.values()
    ):
        plot.x_range.start = curves.preset.E_range[0]
        plot.x_range.end = curves.preset.E_range[1]

    cmp_lo, cmp_hi = _comparison_x_range(curves, compare)
    handles.comparison.x_range.start = cmp_lo
    handles.comparison.x_range.end = cmp_hi

    res_lo, res_hi = _residual_y_range(curves)
    handles.residual.y_range.start = res_lo
    handles.residual.y_range.end = res_hi

    # Update E_peak reference lines
    for span in handles.peak_spans:
        span.location = curves.preset.E_peak
        span.line_color = theme.peak_line_color
    for name, span in handles.compare_peak_spans.items():
        span.visible = compare or (name == curves.preset.name)
        span.line_color = theme.experiment_colors.get(name, theme.peak_line_color)

    # Update antineutrino-aware axis labels and grid titles
    anti = curves.config.antineutrino
    handles.plots["appearance"].yaxis.axis_label = _channel_axis_label(1, 0, anti)
    handles.plots["disappearance"].yaxis.axis_label = _channel_axis_label(1, 1, anti)
    handles.comparison.yaxis.axis_label = _channel_axis_label(1, 0, anti)
    for beta in range(3):
        for alpha in range(3):
            handles.grid_plots[f"grid_{beta}_{alpha}"].title.text = _channel_axis_label(
                alpha,
                beta,
                anti,
            )

    # Update series colors via explicit renderer references
    exp_color = theme.experiment_colors.get(curves.preset.name, theme.live_nu_color)
    for renderer in handles.live_renderers:
        renderer.glyph.line_color = exp_color
    for renderer in handles.reference_renderers:
        renderer.glyph.line_color = theme.reference_color
    for renderer in handles.nominal_renderers:
        renderer.glyph.line_color = theme.nominal_color
    if handles.residual_app_renderer is not None:
        handles.residual_app_renderer.glyph.line_color = theme.residual_app_color
    if handles.residual_disapp_renderer is not None:
        handles.residual_disapp_renderer.glyph.line_color = theme.residual_disapp_color
    for name, renderer in handles.comparison_renderers.items():
        renderer.glyph.line_color = theme.experiment_colors.get(
            name,
            EXPERIMENT_COLORS.get(name, theme.live_nu_color),
        )

    for plot in handles.all_plots:
        apply_bokeh_theme(plot, theme)


def _status_html(
    curves: ExplorerCurves,
    theme: AppTheme,
    compare: bool = False,
) -> str:
    ordering = "IO" if curves.config.pmns.dm31 < 0 else "NO"
    mode = "nubar" if curves.config.antineutrino else "nu"
    parts = [
        f"<strong>{curves.preset.name}</strong>",
        f"L = {curves.preset.L_km:g} km",
        f"rho = {curves.preset.rho_gcc:g} g/cm^3",
        f"{mode} / {ordering}",
        f"engine = <code>{curves.config.engine}</code>",
    ]
    if not _engine_supports_nsi(curves.config.engine):
        parts.append("NSI off (engine)")
    if compare:
        parts.append("comparing experiments")
    return (
        f"<div style='color:{theme.text_color};font-size:13px;padding:4px 2px;'>"
        + " &nbsp;|&nbsp; ".join(parts)
        + "</div>"
    )


def _metrics_html(curves: ExplorerCurves, theme: AppTheme) -> str:
    energy = curves.energy_gev
    p_app = curves.live[:, 0, 1]
    p_dis = curves.live[:, 1, 1]
    peak_idx = int(np.argmin(np.abs(energy - curves.preset.E_peak)))
    dp_peak = float(p_app[peak_idx] - curves.standard[peak_idx, 0, 1])
    max_idx = int(np.argmax(p_app))
    min_idx = int(np.argmin(p_dis))

    cards = (
        ("At flux peak", f"{energy[peak_idx]:.2f} GeV"),
        ("P(app) @ peak", f"{p_app[peak_idx]:.4f} ({dp_peak:+.4f})"),
        ("P(disapp) @ peak", f"{p_dis[peak_idx]:.4f}"),
        ("Max P(app)", f"{p_app[max_idx]:.4f} @ {energy[max_idx]:.2f} GeV"),
        ("Min P(disapp)", f"{p_dis[min_idx]:.4f} @ {energy[min_idx]:.2f} GeV"),
    )
    items = "".join(
        f"<div style='flex:1 1 130px;background:{theme.panel_bg};"
        f"border:1px solid {theme.border_color};border-radius:6px;"
        f"padding:6px 10px;'>"
        f"<div style='color:{theme.muted_text};font-size:11px;'>{label}</div>"
        f"<div style='color:{theme.text_color};font-size:13px;font-weight:700;"
        f"font-variant-numeric:tabular-nums;'>{value}</div></div>"
        for label, value in cards
    )
    return (
        "<div style='display:flex;flex-wrap:wrap;gap:8px;margin-bottom:8px;'>"
        + items
        + "</div>"
    )


def _curves_to_csv(curves: ExplorerCurves) -> str:
    lines = [
        "E_GeV,P_app_live,P_app_standard,P_app_nominal,"
        "P_disapp_live,P_disapp_standard,P_disapp_nominal"
    ]
    for i, e_val in enumerate(curves.energy_gev):
        lines.append(
            f"{e_val:.8g},"
            f"{curves.live[i, 0, 1]:.8g},"
            f"{curves.standard[i, 0, 1]:.8g},"
            f"{curves.nominal[i, 0, 1]:.8g},"
            f"{curves.live[i, 1, 1]:.8g},"
            f"{curves.standard[i, 1, 1]:.8g},"
            f"{curves.nominal[i, 1, 1]:.8g}"
        )
    return "\n".join(lines) + "\n"


def _export_filename(curves: ExplorerCurves) -> str:
    mode = "nubar" if curves.config.antineutrino else "nu"
    ordering = "IO" if curves.config.pmns.dm31 < 0 else "NO"
    return f"nuosclab_{curves.preset.name.lower()}_{mode}_{ordering}.csv"


def _etau_config(controls: dict[str, object], **extra: object) -> EtauDegeneracyConfig:
    mode = controls["etau_average"].value
    return EtauDegeneracyConfig(
        experiment=controls["experiment"].value,
        energy_gev=float(controls["etau_energy"].value),
        pmns=_build_pmns_from_controls(controls),
        energy_sigma=0.0 if mode == "Off" else float(controls["etau_sigma"].value),
        average="spectrum" if mode == "Spectrum" else "rate",
        **extra,
    )


def _etau_profile_key(controls: dict[str, object]) -> tuple[object, ...]:
    return tuple(
        controls[name].value
        for name in (
            "experiment",
            "etau_energy",
            "delta_cp",
            "sin2_th23",
            "abs_dm32",
            "mass_ordering",
            "etau_average",
            "etau_sigma",
        )
    )
