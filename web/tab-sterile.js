// 3+1 at a near and a far detector.
import * as core from "./core.js";
import { chart } from "./plot.js";
import { EXPS, S, ene, grid, pc, pct, point, site, sterilePoint } from "./model.js";
import { $, slider, group, button, syncAll, byLevel, deg, f3 } from "./ui.js";
import { sharedControls } from "./tab-three.js";

const R = { res: 0.08, nd: 1 };
function draw() {
  if (site().reactor) { S.exp = "NOvA"; syncAll(); }
  for (const el of document.querySelectorAll("[data-custom]")) el.hidden = S.exp !== "custom";
  const x = site(), e = grid(Math.max(0.3, x.e[0]), x.e[1] * 1.6, 700), rng = [e[0], e[699]], nd = { ...x, L: R.nd };
  const q = (s, a) => sterilePoint({ site: s, res: R.res, ...a }), q3 = (s) => point({ site: s, res: R.res });
  const near = core.channel(q(nd), e, 1, 1), far = core.channel(q(x), e, 1, 1), f3v = core.channel(q3(x), e, 1, 1), nc = [nd, x].map((s) => core.channel(q(s), e, 1, 3).map((v) => 1 - v));
  const lo = Math.min(0.85, Math.floor((near.reduce((m, v) => Math.min(m, v), 1) - 0.03) * 20) / 20), one = e.map(() => 1), yf = pc;
  chart($("st-nd"), { x: rng, y: [lo, 1.01], xl: "Energy (GeV)", yl: `Near detector, ${R.nd} km: P(νμ → νμ)`, yf, series: [{ x: e, y: one, c: "ref", w: 2 }, { x: e, y: near, c: "mu" }], read: (v) => [ene(v), pct(core.channel(q(nd), [v], 1, 1)[0], 2)] });
  chart($("st-fd"), { x: rng, y: [0, 1.02], xl: "Energy (GeV)", yl: `${x.name}, ${Math.round(x.L)} km: P(νμ → νμ)`, yf, series: [{ x: e, y: f3v, c: "ref", w: 2 }, { x: e, y: far, c: "mu" }], read: (v) => [ene(v), `3+1 ${pct(core.channel(q(x), [v], 1, 1)[0], 2)}`, `three flavors ${pct(core.channel(q3(x), [v], 1, 1)[0], 2)}`] });
  const nl = Math.min(0.8, Math.floor((Math.min(...nc.map((y) => y.reduce((m, v) => Math.min(m, v), 1))) - 0.03) * 20) / 20);
  chart($("st-nc"), { x: rng, y: [nl, 1.02], xl: "Energy (GeV)", yl: "Fraction still active, seen by neutral currents", yf, series: [{ x: e, y: nc[0], c: "s", w: 2, dash: [7, 5], name: "near", at: 0.32, dy: 16 }, { x: e, y: nc[1], c: "s", name: "far", at: 0.2, dy: -16 }], read: (v) => [ene(v), `near ${pct(1 - core.channel(q(nd), [v], 1, 3)[0], 1)}`, `far ${pct(1 - core.channel(q(x), [v], 1, 3)[0], 1)}`] });
  const L = grid(0.1, Math.max(1500, x.L * 1.2), 1100, true), y4 = core.oscillogram(q(x), [x.peak], L, 1, 1), y3 = core.oscillogram(q3(x), [x.peak], L, 1, 1);
  chart($("st-le"), { x: [0.1, L[1099]], y: [0, 1.04], logx: true, xl: "Distance (km)", yl: `P(νμ → νμ) at ${ene(x.peak)}`, yf, series: [{ x: L, y: y3, c: "ref", w: 2, name: "three flavors", at: 0.74, dy: -16 }, { x: L, y: y4, c: "mu", name: "3+1", at: 0.5, dy: 24 }], vl: [{ x: R.nd, name: "near" }, { x: x.L, name: x.name }], read: (v) => { const i = L.findIndex((l) => l >= v); return [`${v < 10 ? v.toFixed(2) : Math.round(v)} km`, `3+1 ${pct(y4[i])}`, `three flavors ${pct(y3[i])}`]; } });
  const t = S.st, u = (1 - t.s14) * t.s24, first = (1.2398 * x.peak) / t.dm41;
  $("st-note").innerHTML = byLevel([
    `With these settings the first big dip comes ${first < 1 ? `${Math.round(first * 1000)} meters` : `${first.toFixed(1)} km`} from the source. ${first < R.nd * 3 && u > 0 ? "The near detector would already notice." : "The near detector sees almost nothing, so only the far detector can help."}`,
    `The first Δm²₄₁ maximum at ${ene(x.peak)} is at ${first < 1 ? first.toFixed(2) : first.toFixed(1)} km. The amplitude is sin²2θ<sub>μμ</sub> = 4|U<sub>μ4</sub>|²(1 − |U<sub>μ4</sub>|²) = ${(4 * u * (1 - u)).toFixed(3)}. Neutral currents count all active flavors equally, so a neutral-current deficit points to a sterile state.`,
    `|U<sub>μ4</sub>|² = ${u.toFixed(4)}, sin²2θ<sub>μμ</sub> = ${(4 * u * (1 - u)).toFixed(3)}, sin²2θ<sub>μe</sub> = ${(4 * t.s14 * u).toFixed(4)}. Matter has equal numbers of protons and neutrons here. Resolution is applied as Gaussian damping of each interference term, not as a detector response.`,
  ]);
}
export default {
  draw,
  init() {
    const h = $("st-ctl"), t = (k) => ({ get: () => S.st[k], set: (v) => { S.st[k] = v; } });
    sharedControls(h, draw, "s-", { beam: true });
    const g = group(h, "The fourth neutrino");
    slider(g, { id: "s-dm", label: (l) => (l < 2 ? "Extra mass gap" : "Δm²₄₁"), min: 0.001, max: 100, log: true, ...t("dm41"), fmt: (v) => `${v < 0.1 ? v.toExponential(1) : v.toPrecision(2)} eV²` }, draw);
    slider(g, { id: "s-24", label: (l) => (l < 2 ? "Mixing with muon" : "sin²θ₂₄"), min: 0, max: 0.3, step: 0.001, ...t("s24"), fmt: f3 }, draw);
    slider(g, { id: "s-34", label: (l) => (l < 2 ? "Mixing with tau" : "sin²θ₃₄"), min: 0, max: 0.5, step: 0.005, ...t("s34"), fmt: f3 }, draw);
    slider(g, { id: "s-14", lv: "2+", label: "sin²θ₁₄", min: 0, max: 0.2, step: 0.001, ...t("s14"), fmt: f3 }, draw);
    slider(g, { id: "s-d24", lv: "3+", label: "δ₂₄", min: 0, max: 360, step: 1, ...t("d24"), fmt: deg }, draw);
    const d = group(h, "Detectors", "2+");
    slider(d, { id: "s-nd", label: "Near detector", min: 0.1, max: 5, step: 0.1, get: () => R.nd, set: (v) => { R.nd = v; }, fmt: (v) => `${v.toFixed(1)} km` }, draw);
    slider(d, { id: "s-res", label: "Energy resolution", min: 0, max: 0.2, step: 0.01, get: () => R.res, set: (v) => { R.res = v; }, fmt: (v) => (v ? pct(v, 0) : "perfect") }, draw);
    const set = (o) => () => { Object.assign(S.st, { s14: 0, s34: 0, d24: 0 }, o); syncAll(); draw(); };
    button(h, "IceCube best fit", set({ s24: 0.0417, dm41: 3.5 })).title = "sin²2θ₂₄ = 0.16, Δm²₄₁ = 3.5 eV² (arXiv:2405.08070)";
    button(h, "No sterile", set({ s24: 0, dm41: 1 }));
  },
};
