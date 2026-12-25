// Two flavours: formula, clocks, and a small measurement with a live likelihood.
import * as core from "./core.js";
import { chart, col, contour, describe, fit, heat, ramp } from "./plot.js";
import { S, grid, pct } from "./model.js";
import { $, slider, seg, button, byLevel, syncAll } from "./ui.js";
import { tex } from "./math.js";

const T = { s: 0.95, dm: 2.5, L: 810, E: 2, rho: 0, axis: 1 };
const M = { s: 0.7, dm: 2.1, truth: null, data: null, show: false, n: 0 };
const N0 = 60, EDGES = grid(0.6, 5, 23), MID = EDGES.slice(0, -1).map((v, i) => (v + EDGES[i + 1]) / 2);
const ang = (s) => Math.asin(Math.sqrt(s)) / 2;

const beam = MID.map((e) => N0 * 2.2 * Math.exp(-(((e - 2) / 0.95) ** 2) / 2) + 6);
const predict = (s, dm) => { const p = core.twoFlavour(ang(s), dm * 1e-3, 810, 0, false, 0, MID); return beam.map((b, i) => b * (1 - p[i])); };
function poisson(mu) { let k = 0, p = 1; const l = Math.exp(-mu); if (mu > 400) return Math.round(mu); do { k++; p *= Math.random(); } while (p > l); return k - 1; }
const chi2 = (mu) => mu.reduce((a, m, i) => { const n = M.data[i]; return a + 2 * (m - n + (n > 0 ? n * Math.log(n / m) : 0)); }, 0);
function fresh() {
  M.truth = { s: 0.75 + 0.25 * Math.random(), dm: 1.7 + 1.6 * Math.random() };
  M.data = Array.from(predict(M.truth.s, M.truth.dm), poisson);
  M.show = false; M.map = null;
}
function bestScan() {
  // Coarse grid then refinement; cheap because the prediction is one core call
  let b = { c: Infinity };
  for (let i = 0; i <= 50; i++) for (let j = 0; j <= 80; j++) { const s = 0.5 + i / 100, dm = 1.4 + j / 36, c = chi2(predict(s, dm)); if (c < b.c) b = { c, s, dm }; }
  for (let h = 0.01, k = 0; k < 40; k++) { let moved = false; for (const [x, y] of [[h, 0], [-h, 0], [0, h], [0, -h]]) { const s = Math.min(1, b.s + x), dm = b.dm + y, c = chi2(predict(s, dm)); if (c < b.c) { b = { c, s, dm }; moved = true; } } if (!moved) h /= 2; }
  return b;
}

function draw() {
  const th = ang(T.s), dist = T.axis === 1, xs = dist ? grid(0, 3000, 600) : grid(0.25, 6, 800);
  const app = core.twoFlavour(th, T.dm * 1e-3, dist ? T.E : T.L, T.rho * 0.5, false, T.axis, xs), sur = app.map((v) => 1 - v);
  const x = dist ? T.L : T.E, now = core.twoFlavour(th, T.dm * 1e-3, T.L, T.rho * 0.5, false, 0, [T.E])[0];
  const series = [{ x: xs, y: sur, c: "mu", name: "still muon", at: 0.04, dy: 20 }, { x: xs, y: app, c: "e", name: "changed", at: 0.04, dy: -16 }];
  if (T.rho > 0) { const v = core.twoFlavour(th, T.dm * 1e-3, dist ? T.E : T.L, 0, false, T.axis, xs); series.unshift({ x: xs, y: v, c: "ref", w: 1.5, name: "" }); }
  chart($("two-plot"), {
    x: [xs[0], xs[xs.length - 1]], y: [0, 1.04], xl: dist ? "Distance (km)" : "Energy (GeV)", yl: "Probability", series, vl: [{ x, name: "you are here" }],
    read: (v) => { const p = core.twoFlavour(th, T.dm * 1e-3, dist ? T.E : T.L, T.rho * 0.5, false, T.axis, [v])[0]; return [dist ? `${v.toFixed(0)} km` : `${v.toFixed(2)} GeV`, `Still muon ${pct(1 - p)}`, `Changed ${pct(p)}`]; },
  });
  // The two mass waves, drawn as clock hands whose angle is the relative phase 2 x 1.267 dm2 L / E
  const { g, w, h } = fit($("two-clock")), ph = 2 * 1.26693 * T.dm * 1e-3 * T.L / T.E, R = Math.min(h * 0.34, w * 0.19), cy = h * 0.46;
  const hand = (cx, a, c) => { g.strokeStyle = col("line"); g.lineWidth = 2; g.beginPath(); g.arc(cx, cy, R, 0, 7); g.stroke(); g.strokeStyle = col(c); g.lineWidth = 6; g.lineCap = "round"; g.beginPath(); g.moveTo(cx, cy); g.lineTo(cx + R * 0.86 * Math.sin(a), cy - R * 0.86 * Math.cos(a)); g.stroke(); };
  describe($("two-clock"), `The lighter wave is the reference. The heavier wave is ahead by ${(ph / 2 / Math.PI).toFixed(2)} turns.`);
  hand(w * 0.24, 0, "ink"); hand(w * 0.72, ph, "ink");
  g.lineWidth = 3; g.strokeStyle = col("tau"); g.beginPath(); g.arc(w * 0.72, cy, R * 0.45, -Math.PI / 2, -Math.PI / 2 + (ph % (2 * Math.PI))); g.stroke();
  g.fillStyle = col("ink"); g.font = '600 14px "Archivo", system-ui, sans-serif'; g.textAlign = "center";
  g.fillText("lighter wave", w * 0.24, cy + R + 24); g.fillText("heavier wave", w * 0.72, cy + R + 24);
  const turns = ph / (2 * Math.PI);
  $("two-note").innerHTML = `<p><b>${pct(now, 0)} chance of a new flavor.</b></p>` + byLevel([
    `<p>The heavier wave has pulled ahead by ${turns.toFixed(2)} turns. At exactly half a turn the flavor change is as large as it can get.</p>`,
    `<p>The waves differ by ${turns.toFixed(2)} turns. The probability uses half that phase, so its first maximum is at half a turn: L/E = ${(1.2398 / (T.dm * 1e-3)).toFixed(0)} km/GeV.</p>`,
    T.rho > 0 ? resonance(th) : `<p>Relative phase ${(ph / Math.PI).toFixed(2)}π. First maximum at L/E = ${(1.2398 / (T.dm * 1e-3)).toFixed(0)} km/GeV. Add density to see the matter angle.</p>`,
  ]);
  $("two-eq").innerHTML = byLevel([
    tex("\\text{chance} = \\text{mixing} \\times \\sin^2(\\frac{\\text{mass gap} \\times \\text{distance}}{\\text{energy}})"),
    tex("P(\\nu_\\mu \\to \\nu_x) = \\sin^2 2\\theta \\; \\sin^2(1.267 \\frac{\\Delta m^2 L}{E})"),
    tex("P = \\sin^2 2\\tilde{\\theta} \\; \\sin^2(\\frac{\\Delta\\tilde{m}^2 L}{4E}), \\quad \\Delta\\tilde{m}^2 = \\sqrt{(\\Delta m^2 \\cos 2\\theta - A)^2 + (\\Delta m^2 \\sin 2\\theta)^2}"),
  ]);
  drawFit();
}
function resonance(th) {
  const A = 1.5267e-4 * 0.5 * T.rho * T.E, c = Math.cos(2 * th), d = T.dm * 1e-3, eres = (d * c) / (1.5267e-4 * 0.5 * T.rho), m = Math.hypot(d * c - A, d * Math.sin(2 * th));
  return `<p>A/Δm² = ${(A / d).toFixed(2)}, so sin²2θ̃ = ${((d * Math.sin(2 * th) / m) ** 2).toFixed(3)} and Δm̃² = ${(m * 1e3).toFixed(2)} × 10⁻³ eV². Resonance at ${eres.toFixed(1)} GeV for this density. The dotted gray curve is vacuum. This is the ν<sub>e</sub> potential, so it applies to channels with an electron neutrino.</p>`;
}

function drawFit() {
  if (!M.data) fresh();
  const mu = predict(M.s, M.dm), xs = grid(0.6, 5, 300), p = core.twoFlavour(ang(M.s), M.dm * 1e-3, 810, 0, false, 0, xs), bm = Array.from(xs, (e) => N0 * 2.2 * Math.exp(-(((e - 2) / 0.95) ** 2) / 2) + 6);
  const series = [{ x: xs, y: bm, c: "ref", w: 2, name: "no oscillation", at: 0.46 }, { x: xs, y: bm.map((b, i) => b * (1 - p[i])), c: "mu", name: "your prediction", at: 0.82, dy: -26 }];
  if (M.show) { const q = core.twoFlavour(ang(M.truth.s), M.truth.dm * 1e-3, 810, 0, false, 0, xs); series.push({ x: xs, y: bm.map((b, i) => b * (1 - q[i])), c: "tau", dash: [7, 5], name: "the truth", at: 0.16 }); }
  chart($("fit-plot"), {
    x: [0.6, 5], y: [0, 155], xl: "Energy (GeV)", yl: "Muon neutrinos counted", series,
    pts: Array.from(MID, (e, i) => ({ x: e, y: M.data[i], e: Math.sqrt(Math.max(1, M.data[i])), c: "ink" })),
    read: (v) => { let i = 0; while (i < MID.length - 1 && EDGES[i + 1] < v) i++; return [`${EDGES[i].toFixed(1)} to ${EDGES[i + 1].toFixed(1)} GeV`, `Counted ${M.data[i]}`, `You predict ${mu[i].toFixed(1)}`]; },
  });
  M.best ||= bestScan();
  const c = chi2(mu), d = c - M.best.c, ndof = MID.length - 2;
  const verdict = d < 2.3 ? "Your curve fits as well as the data can tell." : d < 12 ? "Close. Keep going." : "Not there yet.";
  M.out.innerHTML = byLevel([`<b>${verdict}</b>`, `<b>${verdict}</b><br>χ² = ${c.toFixed(1)} for ${ndof} degrees of freedom`, `−2 ln λ = ${c.toFixed(1)}, best fit ${M.best.c.toFixed(1)}, Δχ² = ${d.toFixed(1)} (${ndof} dof)`])
    + (M.show ? `<br>Truth: sin²2θ = ${M.truth.s.toFixed(3)}, Δm² = ${M.truth.dm.toFixed(2)}` : "");
  if (S.lv >= 3) drawMap();
}
function drawMap() {
  const nx = 90, ny = 70, sx = grid(0.5, 1, nx), dy = grid(1.2, 3.8, ny);
  if (!M.map) { M.map = new Float32Array(nx * ny); for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) M.map[j * nx + i] = chi2(predict(sx[i], dy[j])) - M.best.c; }
  const z = M.map.map((v) => 0.25 + 0.75 * Math.min(1, Math.sqrt(Math.max(0, v)) / 14));
  chart($("fit-map"), {
    x: [0.5, 1], y: [1.2, 3.8], xl: "sin²2θ", yl: "Δm² (10⁻³ eV²)", img: heat(z, nx, ny, ramp("mu", "bg"), 0, 1),
    segs: [{ lines: contour(M.map, sx, dy, 2.3), c: "ink" }, { lines: contour(M.map, sx, dy, 4.61), c: "ink", dash: [6, 4] }],
    pts: [{ x: M.best.s, y: M.best.dm, c: "ink", name: "best fit" }, { x: M.s, y: M.dm, c: "e", name: "you" }, ...(M.show ? [{ x: M.truth.s, y: M.truth.dm, c: "tau", name: "truth" }] : [])],
    read: (x, y) => [`sin²2θ ${x.toFixed(3)}`, `Δm² ${y.toFixed(2)}`, `Δχ² ${(chi2(predict(Math.min(1, x), y)) - M.best.c).toFixed(1)}`],
  });
}

export default {
  draw,
  init() {
    const h = $("two-ctl"), go = draw;
    slider(h, { id: "t-s", label: (l) => (l < 2 ? "How strongly they mix" : "sin²2θ"), min: 0, max: 1, step: 0.01, get: () => T.s, set: (v) => { T.s = v; }, fmt: (v) => (S.lv < 2 ? pct(v, 0) : v.toFixed(2)) }, go);
    slider(h, { id: "t-dm", label: (l) => (l < 2 ? "Difference in mass" : "Δm² (10⁻³ eV²)"), min: 0.05, max: 10, log: true, get: () => T.dm, set: (v) => { T.dm = v; }, fmt: (v) => v.toPrecision(3) }, go);
    slider(h, { id: "t-L", label: "Distance", min: 1, max: 3000, step: 1, get: () => T.L, set: (v) => { T.L = v; }, fmt: (v) => `${v} km` }, go);
    slider(h, { id: "t-E", label: "Energy", min: 0.25, max: 20, log: true, get: () => T.E, set: (v) => { T.E = v; }, fmt: (v) => `${v.toFixed(2)} GeV` }, go);
    slider(h, { id: "t-r", lv: "3+", label: "Density (Yₑ = 0.5)", min: 0, max: 13, step: 0.1, get: () => T.rho, set: (v) => { T.rho = v; }, fmt: (v) => (v ? `${v.toFixed(1)} g/cm³` : "vacuum") }, go);
    const f = $("fit-ctl"), g2 = () => drawFit();
    slider(f, { id: "m-s", label: (l) => (l < 2 ? "How strongly they mix" : "sin²2θ"), min: 0.5, max: 1, step: 0.005, get: () => M.s, set: (v) => { M.s = v; }, fmt: (v) => (S.lv < 2 ? pct(v, 0) : v.toFixed(3)) }, g2);
    slider(f, { id: "m-dm", label: (l) => (l < 2 ? "Difference in mass" : "Δm² (10⁻³ eV²)"), min: 1.2, max: 3.8, step: 0.01, get: () => M.dm, set: (v) => { M.dm = v; }, fmt: (v) => v.toFixed(2) }, g2);
    M.out = document.createElement("p"); M.out.className = "wide-ctl"; M.out.style.margin = 0; M.out.setAttribute("aria-live", "polite"); f.append(M.out);
    button(f, "Show the answer", () => { M.show = true; drawFit(); });
    button(f, "New experiment", () => { fresh(); M.best = null; drawFit(); });
    seg($("two-axis"), () => T.axis, (v) => { T.axis = +v; draw(); });
    $("fit-map").addEventListener("click", () => { const m = $("fit-map"), k = m._map; M.s = +Math.max(0.5, Math.min(1, k.inv(m._hx))).toFixed(3); M.dm = +Math.max(1.2, Math.min(3.8, k.invY(m._hy))).toFixed(2); syncAll(); drawFit(); });
  },
};
