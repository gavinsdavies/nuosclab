# nuosclab Lightweight Web PoC

Zero-build, zero-dependency pure-JavaScript proof-of-concept for running
`nuosclab` in the browser without Pyodide (~20–30 s cold load drops to instant
load and sub-millisecond slider updates).

The Python package (`nuosclab`) and Panel app remain the canonical reference
implementation. This PoC mirrors its physics and themes:

- `physics.js` — closed-form 3×3 Hermitian eigenvalues + Sylvester propagator
  matching `nuosclab/physics.py` (PDG-2024 constants), plus a pure-JS port of
  `nuosclab/nufast.py` (MIT License; see `../THIRD_PARTY_LICENSES.md`).
- `app.js` — HTML5 Canvas plots (Summary, Residuals, Compare, Bi-probability
  ellipse, **ε_eτ degeneracy map** with Viridis heatmap + pure-JS marching
  squares + click-to-jump best δ_CP^NSI, and 3×3 grid), hover crosshair
  readout, quick pedagogical stories, all four themes, CSV export, and
  URL-shareable state.

## Run locally

```bash
python -m http.server -d web/classic
```

Then open <http://localhost:8000>.

## Cross-validate against Python `nuosclab`

Requires `node` on `PATH`:

```bash
python tools/verify_web_poc.py
```
