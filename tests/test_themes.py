"""Tests for built-in themes and Bokeh theming."""

import pytest

from nuosclab import (
    THEME_REGISTRY,
    ExplorerConfig,
    compute_curves,
    get_theme,
    list_themes,
)
from nuosclab.plotting import make_bokeh_probability_grid, make_bokeh_two_panel


def test_builtin_themes_registered():
    expected = {"light", "dracula", "paper", "high_contrast"}
    assert expected <= set(THEME_REGISTRY)
    assert len(list_themes()) == len(THEME_REGISTRY)


def test_get_theme_rejects_unknown_name():
    with pytest.raises(ValueError, match="Unknown theme"):
        get_theme("nonexistent")


@pytest.mark.parametrize("theme_name", list(THEME_REGISTRY))
def test_bokeh_renderers_accept_all_themes(theme_name):
    theme = get_theme(theme_name)
    curves = compute_curves(ExplorerConfig(n_points=6))

    two_panel = make_bokeh_two_panel(curves, theme=theme_name)
    grid = make_bokeh_probability_grid(curves, theme=theme)

    two_panel_plots = [item[0] for item in two_panel.children]
    grid_plots = [item[0] for item in grid.children]
    assert all(p.background_fill_color == theme.plot_bg for p in two_panel_plots)
    assert all(p.background_fill_color == theme.plot_bg for p in grid_plots)
