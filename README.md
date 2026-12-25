# nuosclab — Neutrino Oscillation Laboratory

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.21919616-blue.svg)](https://doi.org/10.5281/zenodo.21919616)

Interactive PMNS + NSI neutrino oscillation probability viewer.

**Try it in your browser:**
- **Explorer:** <https://gavinsdavies.github.io/nuosclab/> (the front page: Rust/WebAssembly core, light and dark
  modes, for high school to postdoc)
- **Classic JS app:** <https://gavinsdavies.github.io/nuosclab/classic/>
- **Python/Panel app (Pyodide):** <https://gavinsdavies.github.io/nuosclab/panel/> (first load takes ~25–30 s while Python starts up)

Drag sliders to see how NSI (Non-Standard Interaction) parameters deform
P(νμ→νe) and P(νμ→νμ) vs energy, relative to the standard PMNS curve.
Python presets: NOvA (L=810 km, ρ=2.79 g/cm³), DUNE (1300 km), T2K (295 km). The explorer uses
sourced values instead: NOvA 2.74 g/cm³ (arXiv:2403.07266) and DUNE 1284.9 km (arXiv:2002.03005).

**Validation status:** the default `numpy_ref` engine is cross-checked
against the vendored `nufast` engine (standard PMNS) and, optionally,
against `nuprobe` and an external OscLib oracle (see
[Validation](#validation)). As of v1.0.0 the public API
(`compute_curves`, `ExplorerConfig`, the engine registry) is considered
stable; systematic numerical validation across the full parameter space
against OscLib is ongoing.

## Setup (one-time)

`uv` is the primary, recommended workflow. Point the project environment at an
external path if you do not want an in-repository `.venv`:

```bash
UV_PROJECT_ENVIRONMENT=/path/to/external/nuosclab-venv \
    uv sync --extra notebook --extra dev
UV_PROJECT_ENVIRONMENT=/path/to/external/nuosclab-venv \
    uv run python -m ipykernel install --user \
    --name=nuosclab --display-name "nuosclab"
```

<details>
<summary>Alternative: standard <code>venv</code>/<code>pip</code></summary>

```bash
python3 -m venv /path/to/external/nuosclab-venv
source /path/to/external/nuosclab-venv/bin/activate
pip install -e ".[notebook,dev]"
python -m ipykernel install --user \
    --name=nuosclab --display-name "nuosclab"
```

</details>

## Open the notebook

```bash
UV_PROJECT_ENVIRONMENT=/path/to/external/nuosclab-venv \
    uv run jupyter lab notebooks/explorer.ipynb
```

Select the **nuosclab** kernel, then run all cells.

<details>
<summary>Alternative: <code>venv</code>/<code>pip</code></summary>

```bash
source /path/to/external/nuosclab-venv/bin/activate
jupyter lab notebooks/explorer.ipynb
```

</details>

## Run the Panel app

Install the app extra, then serve the live scientific app:

```bash
UV_PROJECT_ENVIRONMENT=/path/to/external/nuosclab-venv \
    uv sync --extra app --extra plot
UV_PROJECT_ENVIRONMENT=/path/to/external/nuosclab-venv \
    uv run panel serve tools/panel_app.py --show
```

<details>
<summary>Alternative: <code>venv</code>/<code>pip</code></summary>

```bash
source /path/to/external/nuosclab-venv/bin/activate
pip install -e ".[app,plot]"
panel serve tools/panel_app.py --show
```

</details>

The app provides live controls for experiment, engine, antineutrino mode,
mass ordering (NO/IO), `sin²θ₂₃`, `|Δm²₃₂|`, `δ_CP`, all three off-diagonal
NSI magnitudes and phases, Reset PMNS/NSI buttons, energy-grid resolution,
built-in themes (`light`, `dracula`, `paper`, `high_contrast`), live readout
metrics at the flux peak, hover tooltips, experiment comparison, 3x3 channel
inspection, a lazy-loaded **NSI e-tau degeneracy** tab (profiled and
fixed-`δ_CP^NSI` maps with NOvA SO preset and Gaussian energy averaging), and
selected-experiment logo-inspired badges. Use **Export CSV** to download the
current curves, or the save icon in each Bokeh plot toolbar to export a plot
as a PNG.

## Web app (GitHub Pages)

GitHub Pages serves both browser frontends side by side, rebuilt and deployed
by the `Pages` workflow on every push to `main`:

- **Root (`/`):** <https://gavinsdavies.github.io/nuosclab/>, the explorer (`web/`),
  running the Rust core in `rust/`. Rebuild the generated files with
  `tools/build_web.sh`; check them with `node tools/check_web.mjs`.
- **`/classic/`:** the earlier pure-JS app (`web/classic/`), cross-validated
  against Python in CI via `tools/verify_web_poc.py`.
- **`/panel/`:** <https://gavinsdavies.github.io/nuosclab/panel/> — the full
  Panel/Bokeh app running in [Pyodide](https://pyodide.org) via
  `panel convert --to pyodide-worker`.

The explorer follows DUNE's "Accessibility in talks" guidance (DocDB-31519): Okabe-Ito colors, a
marker shape and fill texture for each flavor, dashes for antineutrinos, off-black on off-white, and
alt text on every figure that updates with the sliders. Color is never the only cue.

Each UI links directly to the other in its header.

To build and check both locally:

```bash
pip install build "panel==1.8.10" "bokeh==3.9.0" ".[plot]"
tools/build_pages.sh _site
python -m http.server -d _site
```

Then open <http://localhost:8000> (JS) or <http://localhost:8000/panel/>
(Panel/Pyodide). Keep the `panel` and `bokeh` pins in step with
`.github/workflows/pages.yml`: the `/panel/` page loads matching wheels from
the HoloViz CDN.

## Bokeh preview (no server)

The Panel app's Bokeh renderers (`nuosclab.plotting.make_bokeh_two_panel`,
`make_bokeh_probability_grid`) can be used standalone, without running
Panel, via `tools/bokeh_preview.py`. It computes one fixed DUNE + NSI
example and writes a static `bokeh-preview.html` you can open directly:

```bash
UV_PROJECT_ENVIRONMENT=/path/to/external/nuosclab-venv \
    uv sync --extra plot
UV_PROJECT_ENVIRONMENT=/path/to/external/nuosclab-venv \
    uv run python tools/bokeh_preview.py
```

<details>
<summary>Alternative: <code>venv</code>/<code>pip</code></summary>

```bash
source /path/to/external/nuosclab-venv/bin/activate
pip install -e ".[plot]"
python tools/bokeh_preview.py
```

</details>

Useful for checking a Bokeh rendering change without the overhead of a
Panel session, or for embedding the renderers in your own script.

## Run tests

```bash
UV_PROJECT_ENVIRONMENT=/path/to/external/nuosclab-venv \
    uv run pytest tests/ -v
```

<details>
<summary>Alternative: <code>venv</code>/<code>pip</code></summary>

```bash
source /path/to/external/nuosclab-venv/bin/activate
pytest tests/ -v
```

</details>

The `test_vs_osclib` test is skipped until `tests/test_vs_osclib.csv` is
populated — see `tools/osclib_oracle.cc` for instructions.

## Run lint

```bash
UV_PROJECT_ENVIRONMENT=/path/to/external/nuosclab-venv \
    uv run ruff check .
```

<details>
<summary>Alternative: <code>venv</code>/<code>pip</code></summary>

```bash
source /path/to/external/nuosclab-venv/bin/activate
ruff check .
```

</details>

## Frontend API

The notebook uses the same computation API intended for future web frontends:

```python
from nuosclab import ExplorerConfig, compute_curves

curves = compute_curves(ExplorerConfig(experiment="DUNE"))
```

`compute_curves` returns the energy grid plus live, standard NSI=0, and
nominal PMNS probability arrays. Use `curves.as_dict()` for JSON-friendly
payloads.

## Engine Adapters

`nuosclab` separates the explorer API from the underlying oscillation engine.
The default engine is `numpy_ref`, a vectorized NumPy implementation maintained
in this repository. A second built-in engine provides an always-available
cross-check, and optional adapters add independent validation when the
external software is available locally.

- [`NuFast`](https://github.com/PeterDenton/NuFast-LBL) (Denton & Parke,
  [arXiv:2405.02400](https://arxiv.org/abs/2405.02400), MIT) ships as a
  vendored pure-Python port in `nuosclab/nufast.py`, registered as the
  `nufast` engine. It covers standard PMNS in constant-density matter only —
  no NSI — so the app disables the NSI sliders while it is selected. Agreement
  with `numpy_ref` is bounded at ~3×10⁻⁵ in probability by the rounded
  physical constants hardcoded upstream, not by the algorithm. Its original
  license notice is reproduced in
  [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md).
- [`nuprobe`](https://github.com/shengfong/nuprobe) is used as an optional
  GPL-3.0-licensed second-engine cross-check. Install it separately from its
  GitHub repository, then run the optional adapter tests with `nuprobe`
  importable, for example:

  ```bash
  PYTHONPATH=/path/to/nuprobe pytest tests/test_nuprobe_adapter.py -q
  ```

  The adapter maps `nuosclab` PMNS/NSI parameters into `nuprobe`'s `NuSystem`,
  uses `nuprobe.probability.nuprobe` channel-by-channel, and keeps it out of
  the required dependency set.
- [OscLib](https://github.com/cafana/OscLib) is used as an external C++
  oracle for selected validation points. `nuosclab` does not vendor or require
  OscLib; `tools/osclib_oracle.cc` can be built on a machine that already has
  OscLib and ROOT available, then used to generate a local-only CSV for tests.

## Rust core

`rust/` holds a dependency-free core used by the explorer and, optionally, by Python:

```bash
cargo build --release --manifest-path rust/Cargo.toml   # enables the "rust" engine
cargo test  --release --manifest-path rust/Cargo.toml   # physics validation
```

```python
import numpy as np
from nuosclab import SterileParams, published
from nuosclab.rust_engine import batch, pack

energy = np.linspace(0.5, 5, 100)
points = [pack(810, 2.74, published("nufit60", o)) for o in ("NO", "IO")]
p = batch(np.array(points), energy)                 # [point, energy, final, initial]
s = batch(pack(810, 2.74, published(), sterile=SterileParams(th24=0.2, dm41=1.0)), energy)
```

## Parameter sets

`nuosclab.published(key, ordering)` returns best-fit values from NuFIT 5.1, 6.0 and 6.1 or
the Valencia 2026 fit. `nuosclab.parameter_sets()` also lists JUNO, NOvA and NOvA–T2K results,
each with its source. `PMNSParams()` keeps its original NuFIT 5.1 angles and splittings.

## Physics

The engine (`nuosclab/physics.py`) mirrors OscLib's `PMNS_NSI.cxx`:

1. **PMNS matrix** `U(θ₁₂, θ₁₃, θ₂₃, δ_CP)` — standard PDG convention.
2. **Vacuum Hamiltonian** `H_vac = U · diag(0, Δm²₂₁, Δm²₃₁) · U† / (2E)`.
3. **NSI matter potential** `V = √2 G_F N_e (diag(1,0,0) + ε)` where ε is
   the 3×3 Hermitian NSI matrix parameterized by |ε_eμ|, |ε_eτ|, |ε_μτ|
   and their phases, plus real ε_ee, ε_μμ, ε_ττ.
4. **Propagator** via `numpy.linalg.eigh` — exact diagonalization, vectorized
   over the energy array.
5. **Antineutrinos** — H_vac → conj(H_vac), V → −conj(V), matching OscLib.

All constants (G_F, N_A, ℏc) are taken from OscLib/Constants.h (PDG 2024).

## Validation

`tests/data/osclib_nsi_reference.csv` holds 600 reference points from OscLib's `PMNS_NSI`
class, checked in CI to 10⁻¹². `tools/osclib_nsi_driver.cc` regenerates them and needs no ROOT.

`tools/osclib_oracle.cc` is a standalone C++ program that links against the
real OscLib `OscCalcPMNS_NSI` and prints reference probabilities to CSV.
Build it on a machine with OscLib+ROOT (FNAL CVMFS):

```bash
g++ -std=c++17 tools/osclib_oracle.cc \
    $(root-config --cflags --libs) \
    -I ${EIGEN_INC} -I ${OSCLIB_INC} \
    -L ${OSCLIB_LIB} -lOscLib \
    -o tools/osclib_oracle
```

Then generate and test the oracle CSV:

```bash
./tools/osclib_oracle > tests/test_vs_osclib.csv
pytest tests/test_vs_osclib.py -q
```

`tests/test_vs_osclib.csv` is local-only. The test skips when the CSV is
absent and asserts agreement to <10⁻⁴ when a locally generated oracle file
exists.

To emit a Markdown summary matrix across `numpy_ref` vs `nufast` (NO/IO,
ν/ν̄, and vacuum), plus optional `nuprobe` and OscLib CSV checks when
available locally:

```bash
python tools/validation_report.py
```

## License

MIT — see [`LICENSE`](LICENSE). The vendored `nufast` engine carries its own
upstream MIT copyright notice, reproduced in
[`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md). The optional `nuprobe`
adapter depends on GPL-3.0-licensed software installed separately by the
user (see [Engine Adapters](#engine-adapters)); `nuprobe` is never required
to install or run `nuosclab`.

## Citation

See [`CITATION.cff`](CITATION.cff) for citation metadata. The v1.0.0 release
is archived on Zenodo: [10.5281/zenodo.21919616](https://doi.org/10.5281/zenodo.21919616).

## Roadmap

- **Web frontend** — shipped as a static Pyodide/Panel app on GitHub Pages
  (<https://gavinsdavies.github.io/nuosclab/>); future lighter frontends can
  build on the same `compute_curves()` API without duplicating physics code.
  ([#31](https://github.com/gavinsdavies/nuosclab/issues/31))
- **Built-in themes** — shipped in v1.1.0 (`light`, `dracula`, `paper`,
  `high_contrast`) via `nuosclab.themes`.
- **Broader OscLib validation coverage** — move from selected validation
  points (`tools/osclib_oracle.cc`) to systematic agreement checks across
  the full PMNS + NSI parameter space, including antineutrino and
  varying-density scenarios.
  ([#32](https://github.com/gavinsdavies/nuosclab/issues/32))
- **Additional engine adapters** — evaluate further independent oscillation
  codes as optional cross-check engines, following the same
  `OscillationEngine` protocol used by `numpy_ref`, `nufast`, and `nuprobe`.
  ([#33](https://github.com/gavinsdavies/nuosclab/issues/33))

## Acknowledgements

Portions of this codebase were developed with Claude Code assistance. All
code and content are human-owned, human-reviewed, and human-validated
before release; see [Validation](#validation) for the physics cross-checks
applied.
