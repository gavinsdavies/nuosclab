# Changelog

## v1.1.0 (unreleased)

### Added

- Explorer web app with nine tabs (start, two flavors, three flavors, formulas, new
  interactions, sterile, measurements, checks, cite) and four levels, high school to postdoc.
  Okabe-Ito colors with marker shapes, fill textures and live alt text, so color is never the
  only cue. Light and dark modes, with a switch that remembers the choice, and a citation and
  credits page.
- Dependency-free Rust core (`rust/`), compiled to WebAssembly for the explorer and available to
  Python as the optional `rust` engine with a batched API: 2, 3 and 3+1 flavours, full NSI.
- Diagonal NSI couplings, `PMNSParams.with_ordering`, `PMNSParams.dm32`, custom experiments in
  `compute_curves`, and sourced parameter sets (`published`, `parameter_sets`).
- 600 committed OscLib reference points, a ROOT-free driver to regenerate them, and new
  identity, limit and published-value tests in Rust, Python and the browser.

- Built-in theme registry (`nuosclab.themes`) with four accessible themes:
  `light`, `dracula`, `paper`, and `high_contrast`. Both standalone Bokeh
  renderers and the Panel app support theme switching.
- NSI `ε_eτ` degeneracy maps (`nuosclab.degeneracy`) folded in from
  `feature/nsi-etau-degeneracy`: fast closed-form 3×3 eigenvalues + Sylvester
  propagator, fixed-`δ_CP^NSI` zero contours, `δ_CP^NSI`-profiled mismatch
  heat map (reproducing the NOvA-style island from arXiv:2403.07266),
  Gaussian energy averaging (`rate` and `spectrum`), theme-aware Bokeh
  renderers, and a **lazy-loaded** **NSI e-tau degeneracy** tab in the Panel
  app (zero cold-load cost on GitHub Pages).
- Full parameter controls in the Panel app: mass ordering toggle (NO/IO),
  `sin^2(theta_23)`, `|dm^2_32|`, `delta e-tau`, `delta mu-tau`, plus
  **Reset PMNS** and **Reset NSI** buttons inside collapsible accordion groups.
- Interactive Bokeh hover tooltips across Summary, Residuals, 3x3 grid, and
  Compare views.
- Live physics readout strip in the Panel app (max appearance, min
  disappearance, and values/residuals at the experiment flux peak).
- Client-side **Export CSV** download button in the Panel app (works both
  locally and in the Pyodide web app).
- `nuosclab.__version__` exposed from package metadata, checked for
  consistency against `pyproject.toml` and `CITATION.cff` in tests.
- `tools/validation_report.py` script to generate Markdown cross-engine
  validation summary tables (`numpy_ref` vs `nufast`, plus optional `nuprobe`
  and local OscLib CSV).
- Publish the Panel app as a static, in-browser (Pyodide) web app on GitHub
  Pages, built and deployed by a new `Pages` workflow
  (`tools/build_pages.sh`).

### Fixed

- The `nuprobe` engine returned NaN for every inverted-ordering probability.
- `PMNSParams` defaults were labelled PDG-2024; they are NuFIT 5.1 values.
- Reject negative or non-finite densities with a clear error.
- Classic app: the bi-probability ellipse ignored a non-default Δm²₂₁.
- Invalid escape sequences in the accelerator notebook.

- Update the dotted `E_peak` reference line when switching experiments in the
  Panel app (previously stuck at NOvA's 1.9 GeV).
- Replace fragile magic `line_width` matching when updating live curve colors
  with explicit renderer references.
- Use the union of all experiment energy ranges on the **Compare** tab when
  comparison mode is enabled so NOvA and DUNE are not clipped under T2K's
  range, and show per-experiment `E_peak` markers.
- Auto-scale the residual plot `y_range` when residuals exceed ±0.25 instead
  of clipping them.
- Guard `oscillation_probabilities` against non-positive energies or negative
  baselines with explicit `ValueError` messages.
- Fix the stale header comment in `tools/osclib_oracle.cc` to match the
  local-only oracle CSV convention.

### Changed

- The previous JS app moved from `web/` to `web/classic/`.
- Cap `panel<2` until deprecated widget arguments are replaced.

- Drop the unused `scipy` runtime dependency (nothing imports it), which
  also shortens the web app's first load.
- Reorganize the Panel sidebar into collapsible sections instead of a fixed
  720 px height container.
- Tighten Ruff lint rules (`I`, `UP`, `B`), configure pytest defaults, and
  harden CI with least-privilege permissions, concurrency cancellation, wheel
  build smoke tests, and Pages script/pin consistency checks.

## v1.0.0 - 2026-08-13

- Declare the public API stable: `compute_curves`, `ExplorerConfig`, and the
  engine registry (`get_engine`, `ENGINE_REGISTRY`, `OscillationEngine`).
  Numerical validation coverage against OscLib continues to expand beyond
  this release; see the README Validation section and Roadmap.
- Add `CITATION.cff` and PyPI-style project metadata (description, authors,
  project URLs) for Zenodo archival and citation.
- Clear stale embedded outputs from `notebooks/accelerator.ipynb`.
- Remove the unreferenced `results/` scratch-output directory.
- Add a README Roadmap section.

## v0.8.0 - 2026-06-10

- Add a vendored pure-Python port of the NuFast long-baseline algorithm
  (Denton & Parke, arXiv:2405.02400, MIT) as the always-available `nufast`
  engine for standard-PMNS cross-validation.
- Gate the Panel app NSI sliders when the selected engine lacks NSI support
  and note the gating in the status line.
- Document the measured `nufast` vs `numpy_ref` agreement floor (~3e-5,
  set by rounded upstream constants) in the README and tests.
- Update CI to `actions/checkout@v6` and `actions/setup-python@v6` to clear
  the Node.js 20 deprecation warnings.

## v0.7.2 - 2026-05-08

- Add selected-experiment logo-inspired badges to the Panel sidebar.
- Use experiment-matched base colors for NOvA, DUNE, and T2K in badges and
  plots.
- Update the badge when the selected experiment changes.

## v0.7.1 - 2026-05-08

- Hide unavailable optional engines from the live app selector so missing
  adapters cannot break callbacks.
- Add a live 3x3 probability tab and an experiment-comparison tab.
- Add experiment-aware colors and document per-plot PNG saving through the
  Bokeh toolbar.

## v0.7.0 - 2026-05-08

- Add a live Panel/Bokeh scientific app with experiment, engine,
  antineutrino, PMNS, NSI, and grid-resolution controls.
- Add residual plotting and tests that verify Panel control updates refresh
  Bokeh data sources.
- Document the normal `panel serve tools/panel_app.py --show` app command.

## v0.6.0 - 2026-05-08

- Add a Bokeh plotting extra and include Bokeh in the development test
  environment.
- Add frontend-neutral Bokeh renderers for the two-panel and 3x3 probability
  views.
- Add Bokeh renderer tests and a standalone HTML preview script for validation
  before Panel integration.

## v0.5.1 - 2026-05-07

- Add Python 3.13 and 3.14 to the GitHub Actions CI matrix while retaining
  Python 3.10, 3.11, and 3.12 coverage.

## v0.5.0 - 2026-05-07

- Add `nuprobe` as an optional second-engine validation adapter without making
  it a required dependency.
- Add optional `nuprobe` agreement tests that skip when the package is not
  importable.
- Document how `nuosclab` uses `nuprobe` and OscLib for validation.

## v0.4.0 - 2026-05-07

- Add an oscillation engine protocol, metadata, capability flags, and registry.
- Wrap the existing NumPy implementation as the default `numpy_ref` engine.
- Route explorer curve computation through the configured engine while preserving
  existing numerical behavior.

## v0.3.0 - 2026-05-06

- Rename the project and Python package from `osclib-explorer` / `osclib_explorer`
  to `nuosclab`.
- Update documentation, tests, and notebook imports for the new package name.
- Make a clean breaking import rename; no `osclib_explorer` compatibility shim is
  provided.

## v0.2.0 - 2026-05-06

- Add a frontend-neutral curve API for future web and app frontends.
- Document generic `venv`/`pip` and `uv` development workflows.
- Keep generated OscLib oracle CSV files local-only while preserving optional oracle validation.
- Add GitHub Actions CI for Python 3.10, 3.11, and 3.12.
- Add a conservative Ruff lint baseline.
