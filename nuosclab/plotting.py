"""Figure builders for the oscillation explorer."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from .core import ExplorerCurves
from .degeneracy import EtauDegeneracyMap, EtauProfileMap
from .presets import FLAVOR_TEX, ExperimentPreset
from .themes import AppTheme, apply_bokeh_theme, get_theme

if TYPE_CHECKING:
    from matplotlib.figure import Figure


def _channel_label(src: int, dst: int, anti: bool) -> str:
    sf = FLAVOR_TEX[src]
    df = FLAVOR_TEX[dst]
    if anti:
        sf = sf.replace("\\nu", "\\bar{\\nu}", 1)
        df = df.replace("\\nu", "\\bar{\\nu}", 1)
    return f"$P({sf} \\to {df})$"


def _plain_channel_label(src: int, dst: int, anti: bool) -> str:
    flavors = ["e", "mu", "tau"]
    particle = "nubar" if anti else "nu"
    return f"P({particle}_{flavors[src]} -> {particle}_{flavors[dst]})"


def make_two_panel_figure(figsize=(11, 4)) -> tuple[Figure, list]:
    """Return (fig, [ax_appear, ax_disapp]) for the main 2-panel view."""
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=figsize, constrained_layout=True)
    return fig, list(axes)


def make_3x3_figure(figsize=(13, 10)) -> tuple[Figure, np.ndarray]:
    """Return (fig, axes[3,3]) for the full probability grid."""
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3, 3, figsize=figsize, constrained_layout=True,
                             sharex=True)
    return fig, axes


def update_two_panel(
    axes: list,
    E: np.ndarray,
    P_live: np.ndarray,
    P_ref: np.ndarray | None,
    preset: ExperimentPreset,
    antineutrino: bool,
) -> None:
    """Redraw the two main panels in-place (clears and redraws).

    P_live and P_ref are shape (N, 3, 3); indexing is [E, beta, alpha].
    Appearance: alpha=1 (νμ), beta=0 (νe).
    Disappearance: alpha=1 (νμ), beta=1 (νμ).
    """
    src = 1  # νμ beam
    pairs = [(0, "Appearance"), (1, "Disappearance")]

    for ax, (dst, title) in zip(axes, pairs, strict=True):
        ax.cla()
        label = _channel_label(src, dst, antineutrino)

        if P_ref is not None:
            ax.plot(E, P_ref[:, dst, src], color="0.65", lw=1.5,
                    ls="--", label="NSI = 0 (ref)", zorder=1)

        color = "#e25c2a" if not antineutrino else "#3a7abf"
        ax.plot(E, P_live[:, dst, src], color=color, lw=2,
                label=label, zorder=2)

        ax.axvline(preset.E_peak, color="0.5", lw=0.8, ls=":", alpha=0.7)
        ax.set_xlabel("E  (GeV)")
        ax.set_ylabel("Probability")
        ax.set_xlim(preset.E_range)
        ax.set_ylim(-0.02, 1.05)
        ax.set_title(title)
        ax.legend(fontsize=9)


def update_3x3(
    axes: np.ndarray,
    E: np.ndarray,
    P_live: np.ndarray,
    P_ref: np.ndarray | None,
    preset: ExperimentPreset,
    antineutrino: bool,
) -> None:
    """Redraw the 3×3 grid.  Row = destination flavor, col = source flavor."""
    flavors = ["e", "μ", "τ"]
    colors_live = ["#e25c2a", "#3a7abf", "#2a9e4f"]

    for beta in range(3):
        for alpha in range(3):
            ax = axes[beta, alpha]
            ax.cla()

            if P_ref is not None:
                ax.plot(E, P_ref[:, beta, alpha], color="0.72", lw=1.2,
                        ls="--", zorder=1)

            ax.plot(E, P_live[:, beta, alpha], color=colors_live[alpha],
                    lw=1.6, zorder=2)

            ax.axvline(preset.E_peak, color="0.5", lw=0.6, ls=":", alpha=0.6)
            ax.set_ylim(-0.02, 1.05)
            ax.set_xlim(preset.E_range)
            if beta == 2:
                ax.set_xlabel("E (GeV)")
            if alpha == 0:
                bar = "̄" if antineutrino else ""
                ax.set_ylabel(f"P(ν{bar}{flavors[alpha]} → ν{bar}{flavors[beta]})")
            else:
                ax.set_ylabel("")


def make_bokeh_two_panel(
    curves: ExplorerCurves,
    theme: str | AppTheme | None = None,
):
    """Return a Bokeh two-panel appearance/disappearance layout.

    The returned object is a standalone Bokeh layout suitable for scripts,
    notebooks, and future Panel embedding. The data source includes live,
    standard, and nominal curves when present.
    """
    from bokeh.layouts import gridplot
    from bokeh.models import ColumnDataSource, HoverTool, Span
    from bokeh.plotting import figure

    resolved = theme if isinstance(theme, AppTheme) else get_theme(theme or "light")
    config = curves.config
    src = 1
    panels = [(0, "Appearance"), (1, "Disappearance")]
    figures = []

    for dst, title in panels:
        data = {
            "energy_gev": curves.energy_gev,
            "live": curves.live[:, dst, src],
        }
        tooltips = [("E (GeV)", "@energy_gev{0.000}"), ("Live", "@live{0.0000}")]
        if curves.standard is not None:
            data["standard"] = curves.standard[:, dst, src]
            tooltips.append(("NSI = 0", "@standard{0.0000}"))
        if curves.nominal is not None:
            data["nominal"] = curves.nominal[:, dst, src]
            tooltips.append(("Nominal", "@nominal{0.0000}"))

        source = ColumnDataSource(data)
        plot = figure(
            title=title,
            x_axis_label="E (GeV)",
            y_axis_label=_plain_channel_label(src, dst, config.antineutrino),
            width=420,
            height=300,
            x_range=curves.preset.E_range,
            y_range=(-0.02, 1.05),
            tools="pan,wheel_zoom,box_zoom,reset,save",
        )

        if "nominal" in data:
            plot.line(
                "energy_gev",
                "nominal",
                source=source,
                line_color=resolved.nominal_color,
                line_dash="dotted",
                line_width=1.5,
                legend_label="Nominal PMNS",
            )
        if "standard" in data:
            plot.line(
                "energy_gev",
                "standard",
                source=source,
                line_color=resolved.reference_color,
                line_dash="dashed",
                line_width=1.8,
                legend_label="NSI = 0",
            )

        live_color = (
            resolved.live_nubar_color if config.antineutrino else resolved.live_nu_color
        )
        live_renderer = plot.line(
            "energy_gev",
            "live",
            source=source,
            line_color=live_color,
            line_width=2.4,
            legend_label="Live",
        )
        plot.add_tools(
            HoverTool(
                tooltips=tooltips,
                mode="vline",
                renderers=[live_renderer],
            )
        )
        plot.add_layout(
            Span(
                location=curves.preset.E_peak,
                dimension="height",
                line_color=resolved.peak_line_color,
                line_dash="dotted",
                line_width=1,
            )
        )
        plot.legend.location = "top_right"
        plot.legend.click_policy = "hide"
        apply_bokeh_theme(plot, resolved)
        figures.append(plot)

    return gridplot([figures], sizing_mode="scale_width")


def make_bokeh_probability_grid(
    curves: ExplorerCurves,
    theme: str | AppTheme | None = None,
):
    """Return a Bokeh 3x3 grid of all flavor-transition probabilities."""
    from bokeh.layouts import gridplot
    from bokeh.models import ColumnDataSource, HoverTool, Span
    from bokeh.plotting import figure

    resolved = theme if isinstance(theme, AppTheme) else get_theme(theme or "light")
    figures = []
    colors = [
        resolved.experiment_colors.get("DUNE", resolved.live_nu_color),
        resolved.experiment_colors.get("NOvA", resolved.live_nubar_color),
        resolved.experiment_colors.get("T2K", "#009e73"),
    ]

    for beta in range(3):
        row = []
        for alpha in range(3):
            data = {
                "energy_gev": curves.energy_gev,
                "live": curves.live[:, beta, alpha],
            }
            tooltips = [("E (GeV)", "@energy_gev{0.000}"), ("Live", "@live{0.0000}")]
            if curves.standard is not None:
                data["standard"] = curves.standard[:, beta, alpha]
                tooltips.append(("NSI = 0", "@standard{0.0000}"))

            source = ColumnDataSource(data)
            plot = figure(
                title=_plain_channel_label(alpha, beta, curves.config.antineutrino),
                x_axis_label="E (GeV)" if beta == 2 else "",
                y_axis_label="Probability" if alpha == 0 else "",
                width=260,
                height=230,
                x_range=curves.preset.E_range,
                y_range=(-0.02, 1.05),
                tools="pan,wheel_zoom,box_zoom,reset,save",
            )
            if "standard" in data:
                plot.line(
                    "energy_gev",
                    "standard",
                    source=source,
                    line_color=resolved.reference_color,
                    line_dash="dashed",
                    line_width=1.4,
                )
            live_renderer = plot.line(
                "energy_gev",
                "live",
                source=source,
                line_color=colors[alpha],
                line_width=1.9,
            )
            plot.add_tools(
                HoverTool(
                    tooltips=tooltips,
                    mode="vline",
                    renderers=[live_renderer],
                )
            )
            plot.add_layout(
                Span(
                    location=curves.preset.E_peak,
                    dimension="height",
                    line_color=resolved.peak_line_color,
                    line_dash="dotted",
                    line_width=1,
                )
            )
            apply_bokeh_theme(plot, resolved)
            row.append(plot)
        figures.append(row)

    return gridplot(figures, sizing_mode="scale_width")


def _marching_squares_segments(
    x: np.ndarray,
    y: np.ndarray,
    z: np.ndarray,
    level: float,
) -> dict[str, list[list[float]]]:
    """Extract iso-contour line segments at ``level`` with pure NumPy.

    ``z`` has shape ``(len(y), len(x))``. Avoids requiring the optional
    ``contourpy`` package (which is also absent from lean Pyodide bundles).
    """
    field = np.asarray(z, dtype=float) - float(level)
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    xs: list[list[float]] = []
    ys: list[list[float]] = []

    def _interp(p0: float, p1: float, v0: float, v1: float) -> float:
        denom = v1 - v0
        if denom == 0.0:
            return 0.5 * (p0 + p1)
        t = -v0 / denom
        return float(p0 + np.clip(t, 0.0, 1.0) * (p1 - p0))

    ny, nx = field.shape
    for j in range(ny - 1):
        y0, y1 = y[j], y[j + 1]
        for i in range(nx - 1):
            v00 = field[j, i]
            v10 = field[j, i + 1]
            v11 = field[j + 1, i + 1]
            v01 = field[j + 1, i]
            mask = (
                (1 if v00 >= 0 else 0)
                | (2 if v10 >= 0 else 0)
                | (4 if v11 >= 0 else 0)
                | (8 if v01 >= 0 else 0)
            )
            if mask == 0 or mask == 15:
                continue
            x0, x1 = x[i], x[i + 1]
            pts: list[tuple[float, float]] = []
            # Edges: bottom (0), right (1), top (2), left (3)
            if (mask & 1) != ((mask >> 1) & 1):
                pts.append((_interp(x0, x1, v00, v10), float(y0)))
            if ((mask >> 1) & 1) != ((mask >> 2) & 1):
                pts.append((float(x1), _interp(y0, y1, v10, v11)))
            if ((mask >> 2) & 1) != ((mask >> 3) & 1):
                pts.append((_interp(x0, x1, v01, v11), float(y1)))
            if ((mask >> 3) & 1) != (mask & 1):
                pts.append((float(x0), _interp(y0, y1, v00, v01)))

            if len(pts) == 2:
                xs.append([pts[0][0], pts[1][0]])
                ys.append([pts[0][1], pts[1][1]])
            elif len(pts) == 4:
                # Two crossings inside the cell (saddle case)
                xs.append([pts[0][0], pts[1][0]])
                ys.append([pts[0][1], pts[1][1]])
                xs.append([pts[2][0], pts[3][0]])
                ys.append([pts[2][1], pts[3][1]])

    return {"xs": xs, "ys": ys}


def make_bokeh_etau_degeneracy(
    dmap: EtauDegeneracyMap,
    theme: str | AppTheme | None = None,
):
    """Return a Bokeh figure of the ε_eτ degeneracy curves.

    Draws the zero contours of P_NSI − P_SI for νμ → νe (neutrinos) and
    ν̄μ → ν̄e (antineutrinos) with δ_CP + φ_eτ on x and |ε_eτ| on y, plus
    markers on the grid cells where both curves cross. Refresh an existing
    figure with ``update_bokeh_etau_degeneracy``.
    """
    from bokeh.models import ColumnDataSource, Legend, LegendItem
    from bokeh.plotting import figure

    resolved = theme if isinstance(theme, AppTheme) else get_theme(theme or "light")
    plot = figure(
        title=_etau_title(dmap),
        x_axis_label="delta CP + phi e-tau  (pi)",
        y_axis_label="|eps e-tau|",
        height=440,
        sizing_mode="stretch_width",
        x_range=(0.0, 2.0),
        y_range=(0.0, float(dmap.eps[-1])),
        tools="pan,wheel_zoom,box_zoom,reset,save",
    )
    x, y = dmap.phase_sum / np.pi, dmap.eps
    nu = plot.multi_line(
        "xs",
        "ys",
        source=ColumnDataSource(_marching_squares_segments(x, y, dmap.delta_nu.T, 0.0)),
        line_color=resolved.live_nu_color,
        line_width=2.4,
        name="etau_nu",
    )
    nubar = plot.multi_line(
        "xs",
        "ys",
        source=ColumnDataSource(
            _marching_squares_segments(x, y, dmap.delta_nubar.T, 0.0)
        ),
        line_color=resolved.live_nubar_color,
        line_width=2.4,
        line_dash="dashed",
        name="etau_nubar",
    )
    joint = plot.scatter(
        "phase_sum",
        "eps",
        source=ColumnDataSource(_joint_data(dmap)),
        size=8,
        marker="circle",
        fill_color=resolved.text_color,
        line_color=resolved.plot_bg,
        name="etau_joint",
    )
    plot.add_layout(
        Legend(
            items=[
                LegendItem(label="P_NSI = P_SI (nu)", renderers=[nu]),
                LegendItem(label="P_NSI = P_SI (nubar)", renderers=[nubar]),
                LegendItem(label="nu and nubar degenerate", renderers=[joint]),
            ],
            location="top_right",
            click_policy="hide",
        )
    )
    apply_bokeh_theme(plot, resolved)
    return plot


def update_bokeh_etau_degeneracy(
    plot,
    dmap: EtauDegeneracyMap,
    theme: str | AppTheme | None = None,
) -> None:
    """Redraw a figure from ``make_bokeh_etau_degeneracy`` in place."""
    x, y = dmap.phase_sum / np.pi, dmap.eps
    nu = plot.select_one({"name": "etau_nu"})
    nubar = plot.select_one({"name": "etau_nubar"})
    joint = plot.select_one({"name": "etau_joint"})
    nu.data_source.data = _marching_squares_segments(x, y, dmap.delta_nu.T, 0.0)
    nubar.data_source.data = _marching_squares_segments(x, y, dmap.delta_nubar.T, 0.0)
    joint.data_source.data = _joint_data(dmap)
    plot.y_range.end = float(dmap.eps[-1])
    plot.title.text = _etau_title(dmap)
    if theme is not None:
        resolved = theme if isinstance(theme, AppTheme) else get_theme(theme)
        nu.glyph.line_color = resolved.live_nu_color
        nubar.glyph.line_color = resolved.live_nubar_color
        joint.glyph.fill_color = resolved.text_color
        joint.glyph.line_color = resolved.plot_bg
        apply_bokeh_theme(plot, resolved)


def _joint_data(dmap: EtauDegeneracyMap) -> dict[str, np.ndarray]:
    cells = dmap.joint_cells()
    return {"eps": cells[:, 0], "phase_sum": cells[:, 1] / np.pi}


def _setup_text(pmap) -> str:
    """Experiment, ordering and energy (or energy band) for plot titles."""
    cfg = pmap.config
    ordering = "IO" if cfg.pmns.dm31 < 0 else "NO"
    energy = f"E = {pmap.energy_gev:.2f} GeV"
    if cfg.energy_sigma > 0:
        energy += f" +- {cfg.energy_sigma:.2f} ({cfg.average})"
    return f"{pmap.preset.name} {ordering}  {energy}"


def _etau_title(dmap: EtauDegeneracyMap) -> str:
    return (
        f"{_setup_text(dmap)}  |  "
        f"P_SI(nu) = {dmap.p_si_nu:.4f}, P_SI(nubar) = {dmap.p_si_nubar:.4f}  |  "
        f"delta CP: SM = {dmap.config.pmns.delta_cp / np.pi:+.2f} pi, "
        f"NSI = {dmap.config.delta_cp_nsi / np.pi:+.2f} pi"
    )


def make_bokeh_etau_profile(
    pmap: EtauProfileMap,
    tolerance: float = 0.1,
    theme: str | AppTheme | None = None,
):
    """Return a Bokeh heat map of the δ_CP-profiled ν + ν̄ mismatch.

    Colour is log10 of ``pmap.mismatch``; the contour encloses points
    where both beam modes match the standard probability to within
    ``tolerance`` (relative). This is where NOvA-style "islands" show up.
    """
    from bokeh.models import ColorBar, ColumnDataSource, LinearColorMapper
    from bokeh.palettes import Viridis256
    from bokeh.plotting import figure

    resolved = theme if isinstance(theme, AppTheme) else get_theme(theme or "light")
    contour_color = "#f8f8f2" if resolved.is_dark else "#111827"
    mapper = LinearColorMapper(palette=Viridis256, low=-3.0, high=0.0)
    plot = figure(
        title=_profile_title(pmap, tolerance),
        x_axis_label="delta CP + phi e-tau  (pi)",
        y_axis_label="|eps e-tau|",
        height=440,
        sizing_mode="stretch_width",
        x_range=(0.0, 2.0),
        y_range=(0.0, float(pmap.eps[-1])),
        tools="pan,wheel_zoom,box_zoom,reset,save",
    )
    plot.image(
        image=[_log_mismatch(pmap)],
        x=0.0,
        y=0.0,
        dw=2.0,
        dh=float(pmap.eps[-1]),
        color_mapper=mapper,
        name="profile_image",
    )
    plot.multi_line(
        "xs",
        "ys",
        source=ColumnDataSource(
            _marching_squares_segments(
                pmap.phase_sum / np.pi, pmap.eps, pmap.mismatch.T, tolerance
            )
        ),
        line_color=contour_color,
        line_width=2.0,
        name="profile_tolerance",
    )
    color_bar = ColorBar(color_mapper=mapper, title="log10 mismatch")
    color_bar.background_fill_color = resolved.panel_bg
    color_bar.title_text_color = resolved.text_color
    color_bar.major_label_text_color = resolved.muted_text
    plot.add_layout(color_bar, "right")
    apply_bokeh_theme(plot, resolved)
    return plot


def update_bokeh_etau_profile(
    plot,
    pmap: EtauProfileMap,
    tolerance: float = 0.1,
    theme: str | AppTheme | None = None,
) -> None:
    """Redraw a figure from ``make_bokeh_etau_profile`` in place."""
    from bokeh.models import ColorBar

    image = plot.select_one({"name": "profile_image"})
    tol = plot.select_one({"name": "profile_tolerance"})
    image.data_source.data = {"image": [_log_mismatch(pmap)]}
    image.glyph.dh = float(pmap.eps[-1])
    tol.data_source.data = _marching_squares_segments(
        pmap.phase_sum / np.pi, pmap.eps, pmap.mismatch.T, tolerance
    )
    plot.y_range.end = float(pmap.eps[-1])
    plot.title.text = _profile_title(pmap, tolerance)
    if theme is not None:
        resolved = theme if isinstance(theme, AppTheme) else get_theme(theme)
        tol.glyph.line_color = "#f8f8f2" if resolved.is_dark else "#111827"
        for cbar in plot.select({"type": ColorBar}):
            cbar.background_fill_color = resolved.panel_bg
            cbar.title_text_color = resolved.text_color
            cbar.major_label_text_color = resolved.muted_text
        apply_bokeh_theme(plot, resolved)


def _log_mismatch(pmap: EtauProfileMap) -> np.ndarray:
    return np.log10(np.clip(pmap.mismatch.T, 1e-3, None))


def _profile_title(pmap: EtauProfileMap, tolerance: float) -> str:
    sm = pmap.config.pmns
    return (
        f"Profiled over NSI delta CP  |  {_setup_text(pmap)}  |  "
        f"SM delta CP = {sm.delta_cp / np.pi:+.2f} pi"
        f"  |  contour: nu and nubar within {tolerance:.0%}"
    )
