"""Tests for package version and CI/Pages configuration consistency."""

import re
from pathlib import Path

import nuosclab

ROOT = Path(__file__).resolve().parent.parent


def _extract(pattern: str, text: str, label: str) -> str:
    match = re.search(pattern, text, flags=re.MULTILINE)
    assert match is not None, f"Could not find {label}"
    return match.group(1)


def test_version_matches_pyproject_and_citation():
    pyproject = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    citation = (ROOT / "CITATION.cff").read_text(encoding="utf-8")

    pyproject_ver = _extract(r'^version\s*=\s*"([^"]+)"', pyproject, "pyproject version")
    citation_ver = _extract(r"^version:\s*([^\s]+)", citation, "CITATION.cff version")

    assert nuosclab.__version__ == pyproject_ver == citation_ver


def test_pages_workflow_and_readme_pins_match():
    workflow = (ROOT / ".github" / "workflows" / "pages.yml").read_text(encoding="utf-8")
    readme = (ROOT / "README.md").read_text(encoding="utf-8")

    wf_panel = _extract(r'"panel==([^"]+)"', workflow, "workflow panel pin")
    wf_bokeh = _extract(r'"bokeh==([^"]+)"', workflow, "workflow bokeh pin")
    rm_panel = _extract(r'"panel==([^"]+)"', readme, "README panel pin")
    rm_bokeh = _extract(r'"bokeh==([^"]+)"', readme, "README bokeh pin")

    assert wf_panel == rm_panel
    assert wf_bokeh == rm_bokeh
