// Three flavours: spectra, distance-energy map, bi-probability and the full 3x3 matrix.
import * as core from "./core.js";
import { chart, heat, ramp } from "./plot.js";
import { D, EXPS, FC, FITS, FL, S, bestFit, ene, grid, loadFit, pc, pct, point, setBy, site } from "./model.js";
import { $, slider, select, check, group, seg, syncAll, byLevel, deg, f3 } from "./ui.js";

const V = { view: "spec", band: false, book: false, other: false, ch: "10", raw: null };
export const setView = (v) => { V.view = v; };
let built = "";

export function sharedControls(h, changed, idp, o = {}) {
  select(h, { id: idp + "exp", label: "Experiment", options: Object.entries(EXPS).filter(([k]) => !o.beam || !EXPS[k].reactor).map(([k, x]) => [k, x.name]), get: () => S.exp, set: (v) => { S.exp = v; } }, changed);
  select(h, { id: idp + "ord", label: "Mass ordering", options: [["NO", "Normal"], ["IO", "Inverted"]], get: () => S.ord, set: (v) => loadFit(S.set, v) }, changed);
  slider(h, { id: idp + "d", label: (l) => (l < 2 ? "Matter–antimatter dial, δ" : "δ<sub>CP</sub>"), min: 0, max: 360, step: 1, get: () => S.p.dcp, set: (v) => { S.p.dcp = v; }, fmt: deg }, changed);
}

function controls() {
  const h = $("ex-ctl");
  sharedControls(h, draw, "x-");
  slider(h, { id: "x-L", label: "Distance", min: 1, max: 6000, log: true, get: () => S.L, set: (v) => { S.L = v; }, fmt: (v) => `${Math.round(v)} km` }, draw).dataset.custom = 1;
  slider(h, { id: "x-rho", label: "Density", min: 0, max: 6, step: 0.05, get: () => S.rho, set: (v) => { S.rho = v; }, fmt: (v) => `${v.toFixed(2)} g/cm³` }, draw).dataset.custom = 1;
  const g = group(h, "Oscillation parameters", "2+");
  select(g, { id: "x-set", label: "Published fit", wide: true, options: FITS.map((s) => [s.key, s.name]), get: () => S.set, set: (v) => loadFit(v, S.ord) }, draw);
  const p = (id, k, label, min, max, step, fmt, lv) => slider(g, { id, lv, label, min, max, step, get: () => S.p[k], set: (v) => { S.p[k] = v; }, fmt }, draw);
  p("x-s23", "s23", "sin²θ₂₃", 0.35, 0.65, 0.001, f3);
  p("x-dm32", "dm32", "|Δm²₃₂| (10⁻³ eV²)", 2.2, 2.8, 0.001, f3);
  p("x-s13", "s13", "sin²θ₁₃", 0, 0.05, 0.0001, (v) => v.toFixed(4));
  p("x-s12", "s12", "sin²θ₁₂", 0.2, 0.4, 0.001, f3, "3+");
  p("x-dm21", "dm21", "Δm²₂₁ (10⁻⁵ eV²)", 6, 9, 0.01, (v) => v.toFixed(2), "3+");
  const a = $("ex-add");
  check(a, { id: "x-io", label: "Show the other ordering", get: () => V.other, set: (v) => { V.other = v; } }, draw);
  check(a, { id: "x-book", lv: "3+", label: "Show the PDG approximation", get: () => V.book, set: (v) => { V.book = v; } }, draw);
  check(a, { id: "x-band", lv: "3+", label: "Show 1σ parameter uncertainty", get: () => V.band, set: (v) => { V.band = v; } }, draw);
  slider(a, { id: "x-res", lv: "3+", label: "Energy resolution", min: 0, max: 0.15, step: 0.005, get: () => S.res, set: (v) => { S.res = v; }, fmt: (v) => (v ? pct(v) : "perfect") }, draw);
}

/** Pointwise 16-84% band from independent split-Gaussian draws of the published 1 sigma errors. */
function band(pt, e, chans) {
  const row = setBy(S.set).orderings[S.ord] || setBy(S.set).orderings.NO, n = 160, all = chans.map(() => []);
  let seed = 7;
  const u = () => { seed = (Math.imul(seed, 1103515245) + 12345) & 0x7fffffff; return (seed + 0.5) / 0x7fffffff; };
  const gs = () => Math.sqrt(-2 * Math.log(u())) * Math.cos(6.283185307 * u());
  const mv = (k, v) => { const r = row[k], z = gs(); return r ? v + z * (z > 0 ? r[1] : r[2]) : v; };
  for (let i = 0; i < n; i++) {
    const p = { ...S.p, s12: mv("s12", S.p.s12), s13: mv("s13", S.p.s13), s23: Math.min(0.99, mv("s23", S.p.s23)), dcp: mv("dcp", S.p.dcp), dm21: mv("dm21", S.p.dm21), dm32: mv("dm3l", S.p.dm32) };
    const sp = core.spectrum(point({ ...pt, p }), e);
    chans.forEach(([a, b], c) => all[c].push(Float32Array.from(e, (_, k) => sp[k * 9 + b * 3 + a])));
  }
  return all.map((d) => { const lo = [], hi = [], t = new Float32Array(n); e.forEach((_, k) => { for (let i = 0; i < n; i++) t[i] = d[i][k]; t.sort(); lo.push(t[Math.floor(0.16 * n)]); hi.push(t[Math.floor(0.84 * n)]); }); return { x: e, lo, hi }; });
}

const stage = (html) => { if (built !== html) { $("ex-stage").innerHTML = html; built = html; } };
const xAxis = (x) => (x.reactor ? { xf: (v) => String(+(v * 1e3).toFixed(1)), xl: "Energy (MeV)" } : { xl: "Energy (GeV)" });
const auto = (arrs, floor, cap = 1.04) => Math.min(cap, Math.max(floor, 1.12 * Math.max(...arrs.map((a) => a.reduce((m, v) => Math.max(m, v), 0)))));

function spectrumView(x) {
  if (x.reactor) return reactorView(x);
  stage('<canvas id="ex-a" class="tall" role="img" aria-label="Electron neutrino appearance"></canvas><canvas id="ex-b" class="tall" role="img" aria-label="Muon neutrino survival"></canvas>');
  const e = grid(x.e[0], x.e[1], 900), nu = core.spectrum(point(), e), nb = core.spectrum(point({ anti: true }), e);
  const get = (s, b) => Float64Array.from(e, (_, i) => s[i * 9 + b * 3 + 1]);
  V.raw = { e, nu, nb };
  const [a, ab, d, db] = [get(nu, 0), get(nb, 0), get(nu, 1), get(nb, 1)];
  const s1 = [], s2 = [], b1 = [], b2 = [];
  if (V.band && S.lv > 2) { const [p, q] = band({}, e, [[1, 0], [1, 1]]); b1.push({ ...p, c: "e" }); b2.push({ ...q, c: "mu" }); }
  const other = S.ord === "NO" ? "IO" : "NO", on = other === "NO" ? "normal" : "inverted";
  if (V.other && S.lv > 1) {
    const op = bestFit(S.set, other), o = core.spectrum(point({ ord: other, p: { ...S.p, dm32: op.dm32 } }), e);
    s1.push({ x: e, y: get(o, 0), c: "ref", w: 2, name: on, at: 0.55 }); s2.push({ x: e, y: get(o, 1), c: "ref", w: 2 });
  }
  s1.push({ x: e, y: a, c: "e", name: "neutrinos", at: peakAt(a, e, x), dy: -14 }, { x: e, y: ab, c: "e", w: 2, dash: [7, 5], name: "antineutrinos", at: Math.min(0.96, peakAt(ab, e, x) + 0.17), dy: 16 });
  s2.push({ x: e, y: d, c: "mu", name: "neutrinos", at: 0.8, dy: 20 }, { x: e, y: db, c: "mu", w: 2, dash: [7, 5] });
  if (V.book && S.lv > 2) {
    const t = core.textbook(point(), e);
    s1.push({ x: e, y: Float64Array.from(e, (_, i) => t[5 * i] + t[5 * i + 1] + t[5 * i + 2]), c: "tau", w: 2, dash: [2, 5], name: "PDG 14.77", at: 0.3, dy: 18 });
    s2.push({ x: e, y: Float64Array.from(e, (_, i) => t[5 * i + 3]), c: "tau", w: 2, dash: [2, 5], name: "PDG 14.76", at: 0.45 });
  }
  const read = (c, n) => (v) => { const p = core.spectrum(point(), [v])[c], q = core.spectrum(point({ anti: true }), [v])[c]; return [ene(v, x), `${n[0]} ${pct(p, 2)}`, `${n[1]} ${pct(q, 2)}`]; };
  const vl = [{ x: x.peak, name: "beam peak" }], lo = Math.max(0, e.findIndex((v) => v > x.peak * 0.45)), top = auto([a.slice(lo), ab.slice(lo), ...s1.map((s) => s.y.slice(lo))], 0.06);
  chart($("ex-a"), { x: x.e, y: [0, top], ...xAxis(x), yl: "Muon neutrino becomes electron neutrino", yf: pc, series: s1, bands: b1, vl, read: read(1, ["ν", "ν̄"]) });
  chart($("ex-b"), { x: x.e, y: [0, 1.04], ...xAxis(x), yl: "Muon neutrino stays a muon neutrino", yf: pc, series: s2, bands: b2, vl: [{ x: x.peak }], read: read(4, ["ν", "ν̄"]) });
  const q = core.spectrum(point(), [x.peak])[1], qb = core.spectrum(point({ anti: true }), [x.peak])[1], as = (q - qb) / (q + qb);
  $("ex-note").innerHTML = byLevel([
    `At the beam's usual energy, about ${Math.round(q * 100)} in 100 muon neutrinos turn into electron neutrinos, but ${Math.round(qb * 100)} in 100 antineutrinos do. Rock contains electrons and no anti-electrons, so some of that gap appears even without any new matter–antimatter difference.`,
    `At ${ene(x.peak, x)}: P(ν<sub>μ</sub>→ν<sub>e</sub>) = ${pct(q, 2)} and ${pct(qb, 2)} for antineutrinos. Matter raises one and lowers the other, and which way depends on the ordering. δ<sub>CP</sub> does the same, so the two effects have to be untangled.`,
    `At ${ene(x.peak, x)}: P = ${pct(q, 2)}, P̄ = ${pct(qb, 2)}, asymmetry ${as.toFixed(3)}. ${x.src}`,
  ]);
}
/** Position of the first oscillation maximum along the array, for placing a label. */
function peakAt(y, e, x) { let b = 0; e.forEach((v, i) => { if (v > x.peak * 0.6 && y[i] > (y[b] && e[b] > x.peak * 0.6 ? y[b] : 0)) b = i; }); return Math.min(0.9, b / (e.length - 1)); }

function reactorView(x) {
  stage('<canvas id="ex-a" class="big" role="img" aria-label="Reactor antineutrino survival"></canvas>');
  const e = grid(x.e[0], x.e[1], 2400), pt = { anti: true }, s = core.spectrum(point(pt), e), y = Float64Array.from(e, (_, i) => s[i * 9]);
  V.raw = { e, nu: core.spectrum(point(), e), nb: s };
  const series = [], bands = [];
  if (V.band && S.lv > 2) bands.push({ ...band(pt, e, [[0, 0]])[0], c: "e" });
  const other = S.ord === "NO" ? "IO" : "NO";
  if (V.other && S.lv > 1) {
    // Same Delta m^2_ee, opposite ordering: the comparison JUNO actually has to make
    const p = S.p, d = p.dm21 / 100, c2 = 1 - p.s12, dee = S.ord === "NO" ? p.dm32 + c2 * d : p.dm32 - c2 * d, dm32 = other === "NO" ? dee - c2 * d : dee + c2 * d;
    series.push({ x: e, y: core.channel(point({ ...pt, ord: other, p: { ...p, dm32 } }), e, 0, 0), c: "ref", w: 2, name: other === "NO" ? "normal, same Δm²ee" : "inverted, same Δm²ee", at: 0.12 });
  }
  series.push({ x: e, y, c: "e", name: "survival", at: 0.93, dy: 18 });
  if (V.book && S.lv > 2) { const t = core.textbook(point(pt), e); series.push({ x: e, y: Float64Array.from(e, (_, i) => t[5 * i + 4]), c: "tau", w: 2, dash: [2, 5], name: "vacuum formula", at: 0.7 }); }
  const min = y.reduce((m, v) => Math.min(m, v), 1), lo = min > 0.8 ? 0.88 : 0;
  chart($("ex-a"), { x: x.e, y: [lo, 1.01], ...xAxis(x), yl: "Electron antineutrino survives", yf: pc, series, bands, read: (v) => [ene(v, x), `Survives ${pct(core.spectrum(point(pt), [v])[0], 2)}`] });
  $("ex-note").innerHTML = ({ JUNO: byLevel([
    "Two ripples at once. The big slow dip comes from the small mass difference, and the tiny fast wiggles from the large one. JUNO reads both from a single detector.",
    "The slow dip measures θ₁₂ and Δm²₂₁. The fast ripples measure θ₁₃ and Δm²₃₁, and their phase drifts slightly differently in the two orderings. Turn on the other ordering to see it.",
    "With Δm²<sub>ee</sub> held fixed, the orderings differ only by a slow phase drift of the fast ripple, which is why resolution near 3% at 1 MeV matters. Leaving matter out of the fit shifts sin²θ₁₂ by about −1.1% and Δm²₂₁ by +0.19% (arXiv:1910.12900).",
  ]), DayaBay: "Close to the reactors only the fast oscillation has had time to develop. Its depth is sin²2θ₁₃.", KamLAND: "Far from the reactors the slow oscillation has gone through a full cycle, which is how KamLAND pinned down Δm²₂₁. The fast ripple is far too quick for it to resolve." })[S.exp];
}

function mapView(x) {
  stage('<label class="tog" style="margin:0 0 8px"><span>Channel</span><select id="ex-ch"></select></label><canvas id="ex-a" class="big" role="img" aria-label="Probability against energy and distance"></canvas>');
  const sel = $("ex-ch"), opts = S.lv < 2 ? ["11", "10", "12"] : ["11", "10", "12", "00", "01", "02", "22"];
  if (x.reactor && !V.wasR) V.ch = "00"; else if (!x.reactor && V.wasR) V.ch = "11";
  V.wasR = !!x.reactor;
  if (!opts.includes(V.ch)) opts.push(V.ch);
  sel.innerHTML = opts.map((o) => `<option value="${o}">${x.reactor ? "ν̄" : "ν"}${FL[o[0]]} → ${x.reactor ? "ν̄" : "ν"}${FL[o[1]]}</option>`).join("");
  sel.value = V.ch; sel.onchange = () => { V.ch = sel.value; draw(); };
  const [a, b] = [+V.ch[0], +V.ch[1]], n = 360, m = 260, Lm = S.exp === "custom" ? S.L * 1.4 : { JUNO: 120, DayaBay: 5, KamLAND: 300 }[S.exp] || (S.exp === "T2K" ? 1300 : 2000);
  const e = grid(x.e[0], x.e[1], n), L = grid(0, Lm, m), q = point({ anti: x.reactor }), z = core.oscillogram(q, e, L, a, b);
  const hi = Math.max(0.05, Math.min(1, a === b ? 1 : z.reduce((k, v) => Math.max(k, v), 0)));
  chart($("ex-a"), { x: x.e, y: [0, Lm], ...xAxis(x), yl: "Distance (km)", img: heat(z, n, m, ramp("bg", FC[b]), 0, hi), pts: [{ x: x.peak, y: x.L, c: "ink", name: x.name }], read: (v, l) => (l < 0 ? null : [`${ene(v, x)}, ${l < 20 ? l.toFixed(1) : Math.round(l)} km`, pct(core.channel({ ...q, L: l }, [v], a, b)[0], 1)]) });
  $("ex-note").innerHTML = byLevel([
    "Every point is one combination of energy and distance. Strong color means a high chance. The dot is where the experiment sits. For survival, look for the pale stripe, where almost everything has changed.",
    "The stripes are lines of constant L/E. In vacuum they would be perfectly straight. Matter bends the electron channel at high energy and long distance.",
    `Color runs from 0 to ${pct(hi, 0)}. The departure from straight L/E stripes in ν<sub>e</sub> channels is the matter effect: compare the two orderings.`,
  ]);
}

function biView(x) {
  stage('<canvas id="ex-a" class="big" role="img" aria-label="Neutrino against antineutrino appearance"></canvas>');
  if (x.reactor) { S.exp = "NOvA"; syncAll(); return draw(); }
  const paths = [], pts = [], lim = [0];
  for (const o of ["NO", "IO"]) {
    const b = bestFit(S.set, o), z = core.biprob(point({ ord: o, p: { ...S.p, dm32: o === S.ord ? S.p.dm32 : b.dm32 } }), x.peak, 121), X = [], Y = [];
    for (let i = 0; i < 121; i++) { X.push(z[2 * i]); Y.push(z[2 * i + 1]); lim.push(z[2 * i], z[2 * i + 1]); }
    paths.push({ x: X, y: Y, c: o === "NO" ? "e" : "mu", name: o === "NO" ? "normal" : "inverted", at: (o === "NO" ? X.indexOf(Math.max(...X)) : X.indexOf(Math.min(...X))) / 120, dy: o === "NO" ? 22 : -20, w: 3 });
  }
  const q = core.spectrum(point(), [x.peak])[1], qb = core.spectrum(point({ anti: true }), [x.peak])[1], m = Math.max(...lim) * 1.12;
  pts.push({ x: q, y: qb, c: "ink", r: 6, name: `δ = ${Math.round(S.p.dcp)}°` });
  chart($("ex-a"), { x: [0, m], y: [0, m], xl: "Neutrinos: P(νμ → νe)", yl: "Antineutrinos: P(ν̄μ → ν̄e)", xf: pc, yf: pc, paths, pts, read: (a, b) => [`ν ${pct(a, 2)}`, `ν̄ ${pct(b, 2)}`] });
  $("ex-note").innerHTML = byLevel([
    `Each loop shows every possible setting of the matter–antimatter dial. If the loops overlap, one measurement cannot tell you which ordering is right.`,
    `Each ellipse runs through all values of δ<sub>CP</sub> at ${ene(x.peak, x)}. Matter pushes the two orderings apart. The longer the baseline, the wider the gap.`,
    `Monochromatic at ${ene(x.peak, x)}, ρ = ${x.rho} g/cm³. Overlap means an ordering–δ<sub>CP</sub> degeneracy at this energy. A real analysis also uses the shape of the spectrum.`,
  ]);
  V.raw = null;
}

function gridView(x) {
  stage(`<div class="nine">${[0, 1, 2].flatMap((a) => [0, 1, 2].map((b) => `<canvas id="ex-${a}${b}" role="img" aria-label="Probability of ${FL[a]} to ${FL[b]}"></canvas>`)).join("")}</div>`);
  const e = grid(x.e[0], x.e[1], 700), nu = core.spectrum(point(), e), nb = core.spectrum(point({ anti: true }), e);
  V.raw = { e, nu, nb };
  for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) {
    const y = (s) => Float64Array.from(e, (_, i) => s[i * 9 + b * 3 + a]);
    chart($(`ex-${a}${b}`), { x: x.e, y: [0, 1.04], m: { l: 34, b: 24, t: 20, r: 6 }, yl: `ν${FL[a]} → ν${FL[b]}`, xf: xAxis(x).xf, yt: [0, 0.5, 1], series: [{ x: e, y: y(nu), c: FC[b], w: 2 }, { x: e, y: y(nb), c: FC[b], w: 1.5, dash: [5, 4] }], read: (v) => [ene(v, x), pct(core.channel(point(), [v], a, b)[0])] });
  }
  $("ex-note").innerHTML = "Rows are the flavor at the source, columns the flavor detected, and the color is the flavor detected. Each row adds up to 100%. Dashed lines are antineutrinos.";
}

export function draw() {
  const x = site(), t = performance.now();
  $("ex-add").hidden = S.lv < 2 || V.view !== "spec";
  if (S.lv < 2 && V.view === "grid") V.view = "spec";
  for (const el of document.querySelectorAll("[data-custom]")) el.hidden = S.exp !== "custom";
  ({ spec: spectrumView, map: mapView, bi: biView, grid: gridView })[V.view](x);
  if (S.flipped) $("ex-note").innerHTML += ` ${setBy(S.set).name} has no inverted-ordering values here, so the splitting comes from NuFIT 6.0 and the angles from its normal-ordering fit.`;
  $("ex-speed").textContent = `Computed and drawn in ${Math.max(0.1, performance.now() - t).toFixed(1)} ms`;
}
function py() {
  const x = site(), p = S.p, sg = S.ord === "NO" ? "" : "-";
  return `import numpy as np
from nuosclab import ExperimentPreset, ExplorerConfig, PMNSParams, compute_curves

pmns = PMNSParams(
    th12=np.arcsin(np.sqrt(${p.s12})), th13=np.arcsin(np.sqrt(${p.s13})), th23=np.arcsin(np.sqrt(${p.s23})),
    dm21=${p.dm21}e-5, dm31=${sg}${(+p.dm32.toFixed(6))}e-3 + ${p.dm21}e-5, delta_cp=np.radians(${p.dcp}),
)
site = ExperimentPreset("${x.name}", L_km=${x.L}, rho_gcc=${x.rho}, E_range=(${x.e[0]}, ${x.e[1]}), E_peak=${x.peak})
curves = compute_curves(ExplorerConfig(experiment=site, pmns=pmns, antineutrino=False))
p_mue = curves.live[:, 0, 1]  # [energy, final flavor, initial flavor]
`;
}
function csv() {
  const r = V.raw; if (!r) return null;
  const names = [0, 1, 2].flatMap((b) => [0, 1, 2].map((a) => `${"emt"[a]}_to_${"emt"[b]}`));
  return ["energy_GeV," + names.map((n) => "nu_" + n).concat(names.map((n) => "nubar_" + n)).join(","), ...Array.from(r.e, (e, i) => [e, ...r.nu.slice(i * 9, i * 9 + 9), ...r.nb.slice(i * 9, i * 9 + 9)].map((v) => +v.toPrecision(8)).join(","))].join("\n");
}
export default {
  draw,
  init({ share }) {
    controls();
    seg($("ex-view"), () => V.view, (v) => { V.view = v; draw(); });
    const say = (t) => { $("ex-said").textContent = t; setTimeout(() => { $("ex-said").textContent = ""; }, 2500); };
    const copy = (f, ok) => async () => { const t = f(); if (!t) return say("Switch to the spectrum view first."); try { await navigator.clipboard.writeText(t); say(ok); } catch { say("Your browser blocked copying."); } };
    $("ex-reset").addEventListener("click", () => { loadFit(); S.res = 0; syncAll(); draw(); });
    $("ex-csv").addEventListener("click", copy(csv, "Copied as CSV"));
    $("ex-py").addEventListener("click", copy(py, "Copied as Python"));
    $("ex-link").addEventListener("click", copy(share, "Link copied"));
  },
};
