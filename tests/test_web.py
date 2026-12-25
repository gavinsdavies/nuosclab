"""The browser core and generated web files stay in step with the Python package."""

import json
import re
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent


def test_web_parameters_match_python():
    js = (ROOT / "web/parameters.js").read_text(encoding="utf-8")
    body = js.split("export const SETS = ", 1)[1].rsplit(";", 1)[0]
    assert json.loads(body) == json.loads(
        (ROOT / "nuosclab/parameters.json").read_text(encoding="utf-8")
    )


def test_every_module_the_page_imports_exists():
    web = ROOT / "web"
    for js in web.glob("*.js"):
        for name in re.findall(r'from "\./([^"]+)"', js.read_text(encoding="utf-8")):
            assert (web / name).is_file(), f"{js.name} imports missing {name}"


def _luminance(color):
    rgb = [int(color[i : i + 2], 16) / 255 for i in (1, 3, 5)]
    rgb = [v / 12.92 if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4 for v in rgb]
    return 0.2126 * rgb[0] + 0.7152 * rgb[1] + 0.0722 * rgb[2]


def _contrast(a, b):
    hi, lo = sorted((_luminance(a), _luminance(b)), reverse=True)
    return (hi + 0.05) / (lo + 0.05)


def test_explorer_uses_okabe_ito_with_enough_contrast():
    css = (ROOT / "web/style.css").read_text(encoding="utf-8")

    def token(name):
        value = re.search(rf"--{name}:([^;}}]+)", css)[1]
        colors = re.findall(r"#[0-9A-Fa-f]{6}", value)
        return colors * 2 if len(colors) == 1 else colors

    flavors = {"e": "#0072B2", "mu": "#D55E00", "tau": "#009E73", "s": "#CC79A7"}
    for name, color in flavors.items():
        assert token(name) == [color, color]
    for theme in (0, 1):
        bg = token("bg")[theme]
        for name in ("e", "mu", "tau", "ref"):
            assert _contrast(token(name)[theme], bg) >= 3, (name, theme)
        for name in ("ink", "soft", "good", "bad"):
            assert _contrast(token(name)[theme], bg) >= 4.5, (name, theme)


def test_every_figure_has_alt_text():
    for path in [ROOT / "web/index.html", *(ROOT / "web").glob("tab-*.js")]:
        for tag in re.findall(r"<canvas[^>]*>", path.read_text(encoding="utf-8")):
            assert "aria-label=" in tag, (path.name, tag)


@pytest.mark.skipif(shutil.which("node") is None, reason="node not installed")
def test_browser_self_checks_pass_under_node():
    proc = subprocess.run(
        ["node", str(ROOT / "tools/check_web.mjs")], capture_output=True, text=True, timeout=120
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "FAIL" not in proc.stdout
