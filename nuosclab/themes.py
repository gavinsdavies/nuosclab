"""Built-in visual themes for Bokeh renderers and the Panel app."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class AppTheme:
    """Color and typography settings shared across Bokeh and Panel UIs."""

    name: str
    display_name: str
    page_bg: str
    panel_bg: str
    plot_bg: str
    border_color: str
    text_color: str
    muted_text: str
    grid_color: str
    axis_color: str
    reference_color: str
    nominal_color: str
    peak_line_color: str
    live_nu_color: str
    live_nubar_color: str
    residual_app_color: str
    residual_disapp_color: str
    experiment_colors: dict[str, str]
    legend_bg: str
    legend_bg_alpha: float
    grid_alpha: float = 0.35
    is_dark: bool = False


LIGHT_THEME = AppTheme(
    name="light",
    display_name="Light",
    page_bg="#f7f9fc",
    panel_bg="#ffffff",
    plot_bg="#ffffff",
    border_color="#d9dee8",
    text_color="#1f2937",
    muted_text="#52606d",
    grid_color="#d9e2ec",
    axis_color="#486581",
    reference_color="#6b7280",
    nominal_color="#9ca3af",
    peak_line_color="#64748b",
    live_nu_color="#d55e00",      # Okabe-Ito vermillion
    live_nubar_color="#0072b2",   # Okabe-Ito blue
    residual_app_color="#d55e00",
    residual_disapp_color="#0072b2",
    experiment_colors={
        "NOvA": "#183a67",
        "DUNE": "#d55e00",
        "T2K": "#009e73",
    },
    legend_bg="#ffffff",
    legend_bg_alpha=0.88,
    is_dark=False,
)

DRACULA_THEME = AppTheme(
    name="dracula",
    display_name="Dracula",
    page_bg="#21222c",
    panel_bg="#282a36",
    plot_bg="#282a36",
    border_color="#44475a",
    text_color="#f8f8f2",
    muted_text="#b6bdd6",
    grid_color="#44475a",
    axis_color="#9aa5ce",
    reference_color="#a9b1d6",
    nominal_color="#6272a4",
    peak_line_color="#bd93f9",
    live_nu_color="#ffb86c",
    live_nubar_color="#8be9fd",
    residual_app_color="#ffb86c",
    residual_disapp_color="#8be9fd",
    experiment_colors={
        "NOvA": "#8be9fd",
        "DUNE": "#ffb86c",
        "T2K": "#50fa7b",
    },
    legend_bg="#21222c",
    legend_bg_alpha=0.88,
    grid_alpha=0.45,
    is_dark=True,
)

PAPER_THEME = AppTheme(
    name="paper",
    display_name="Paper",
    page_bg="#ffffff",
    panel_bg="#ffffff",
    plot_bg="#ffffff",
    border_color="#cbd5e1",
    text_color="#111827",
    muted_text="#374151",
    grid_color="#e5e7eb",
    axis_color="#111827",
    reference_color="#4b5563",
    nominal_color="#6b7280",
    peak_line_color="#374151",
    live_nu_color="#000000",
    live_nubar_color="#0072b2",
    residual_app_color="#000000",
    residual_disapp_color="#0072b2",
    experiment_colors={
        "NOvA": "#1e3a8a",
        "DUNE": "#b45309",
        "T2K": "#047857",
    },
    legend_bg="#ffffff",
    legend_bg_alpha=0.95,
    grid_alpha=0.30,
    is_dark=False,
)

HIGH_CONTRAST_THEME = AppTheme(
    name="high_contrast",
    display_name="High contrast",
    page_bg="#000000",
    panel_bg="#0a0a0a",
    plot_bg="#000000",
    border_color="#ffffff",
    text_color="#ffffff",
    muted_text="#e5e7eb",
    grid_color="#4b5563",
    axis_color="#ffffff",
    reference_color="#e5e7eb",
    nominal_color="#9ca3af",
    peak_line_color="#facc15",
    live_nu_color="#ffdd00",
    live_nubar_color="#00e5ff",
    residual_app_color="#ffdd00",
    residual_disapp_color="#00e5ff",
    experiment_colors={
        "NOvA": "#00e5ff",
        "DUNE": "#ffdd00",
        "T2K": "#00ff7f",
    },
    legend_bg="#000000",
    legend_bg_alpha=0.94,
    grid_alpha=0.55,
    is_dark=True,
)


THEME_REGISTRY: dict[str, AppTheme] = {
    theme.name: theme
    for theme in (LIGHT_THEME, DRACULA_THEME, PAPER_THEME, HIGH_CONTRAST_THEME)
}


def get_theme(name: str = "light") -> AppTheme:
    """Return a built-in theme by registry name."""
    try:
        return THEME_REGISTRY[name]
    except KeyError as exc:
        known = ", ".join(THEME_REGISTRY)
        raise ValueError(f"Unknown theme {name!r}; expected one of: {known}") from exc


def list_themes() -> tuple[AppTheme, ...]:
    """Return all built-in themes in display order."""
    return tuple(THEME_REGISTRY.values())


def apply_bokeh_theme(plot: object, theme: AppTheme) -> None:
    """Apply ``theme`` colors in-place to a Bokeh ``figure``."""
    plot.background_fill_color = theme.plot_bg
    plot.border_fill_color = theme.panel_bg
    plot.outline_line_color = theme.border_color

    plot.title.text_color = theme.text_color
    for axis in (plot.xaxis, plot.yaxis):
        axis.axis_line_color = theme.axis_color
        axis.major_tick_line_color = theme.axis_color
        axis.minor_tick_line_color = theme.axis_color
        axis.major_label_text_color = theme.muted_text
        axis.axis_label_text_color = theme.text_color

    for grid in (plot.xgrid, plot.ygrid):
        grid.grid_line_color = theme.grid_color
        grid.grid_line_alpha = theme.grid_alpha

    for legend in getattr(plot, "legend", ()):
        legend.background_fill_color = theme.legend_bg
        legend.background_fill_alpha = theme.legend_bg_alpha
        legend.border_line_color = theme.border_color
        legend.label_text_color = theme.text_color
