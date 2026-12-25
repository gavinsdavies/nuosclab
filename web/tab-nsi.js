// Non-standard interactions: spectra against the standard case, and the degeneracy map.
import * as core from "./core.js";
import { chart, contour, heat, ramp } from "./plot.js";
import { D, S, bestFit, clearNsi, ene, grid, loadFit, pc, pct, point, site } from "./model.js";
import { $, slider, group, seg, button, syncAll, byLevel, deg } from "./ui.js";
import { sharedControls } from "./tab-three.js";

const N = { which: 1, key: "", map: null, ref: null };
const NE = 130, NP = 121, EMAX = 2.5;
const nsi = () => { const n = S.nsi; return { ...n, pem: n.pem * D, pet: n.pet * D, pmt: n.pmt * D }; };
const go = () => draw();
// Gray curves and the map use a fixed standard point; the sliders move only the coloured curves.
// It is the published best fit unless a button has set it to something else.
const ref = () => { if (N.ref && N.ref.sig !== S.set + S.ord) N.ref = null; return N.ref || { p: bestFit(S.set, S.ord), ord: S.ord }; };
const setRef = (p, ord) => { N.ref = { p: { ...p }, ord, sig: S.set + S.ord }; };
const std = (o = {}) => { const r = ref(); return point({ ...o, p: r.p, ord: r.ord }); };

function curves() {
  const x = site(), e = grid(x.e[0], x.e[1], 700), out = {};
  for (const a of [false, true]) { const s = core.spectrum(std({ anti: a }), e), n = core.spectrum(point({ anti: a, nsi: nsi() }), e), c = (z, b) => Float64Array.from(e, (_, i) => z[i * 9 + b * 3 + 1]); out[+a] = { s: c(s, 0), n: c(n, 0), sd: c(s, 1), nd: c(n, 1) }; }
  const from = e.findIndex((v) => v > x.peak * 0.45), top = Math.min(1, 1.15 * Math.max(...[out[0].s, out[0].n, out[1].s, out[1].n].map((y) => y.slice(from).reduce((m, v) => Math.max(m, v), 0.05))));
  const pl = (id, a, t) => chart($(id), { x: x.e, y: [0, top], xl: "Energy (GeV)", yl: t, yf: pc, series: [{ x: e, y: out[a].s, c: "ref", w: 2 }, { x: e, y: out[a].n, c: "e" }], vl: [{ x: x.peak }], read: (v) => [ene(v, x), `with NSI ${pct(core.channel(point({ anti: !!a, nsi: nsi() }), [v], 1, 0)[0], 2)}`, `standard ${pct(core.channel(std({ anti: !!a }), [v], 1, 0)[0], 2)}`] });
  pl("nsi-nu", 0, "Neutrinos: P(νμ → νe)"); pl("nsi-nb", 1, "Antineutrinos: P(ν̄μ → ν̄e)");
  chart($("nsi-dis"), { x: x.e, y: [0, 1.04], xl: "Energy (GeV)", yl: "Neutrinos: P(νμ → νμ)", yf: pc, series: [{ x: e, y: out[0].sd, c: "ref", w: 2 }, { x: e, y: out[0].nd, c: "mu" }], vl: [{ x: x.peak, name: "beam peak" }], read: (v) => [ene(v, x), `with NSI ${pct(core.channel(point({ nsi: nsi() }), [v], 1, 1)[0], 2)}`, `standard ${pct(core.channel(std(), [v], 1, 1)[0], 2)}`] });
  const pk = [0, 1].map((a) => { const p = [core.channel(point({ anti: !!a, nsi: nsi() }), [x.peak], 1, 0)[0], core.channel(std({ anti: !!a }), [x.peak], 1, 0)[0]]; return p[0] / p[1] - 1; });
  const zero = Object.values(S.nsi).every((v) => !v), sg = (v) => (v >= 0 ? "+" : "−") + pct(Math.abs(v), 0);
  $("nsi-note").innerHTML = zero ? byLevel(["No new force yet. Move a slider on the left.", "All ε are zero, so the curves coincide. Try |ε<sub>eτ</sub>| = 0.2, then turn its phase."]) : byLevel([
    `At the beam's usual energy the new force changes the electron neutrino count by ${sg(pk[0])}, and by ${sg(pk[1])} for antineutrinos.`,
    `At ${ene(x.peak, x)}, appearance changes by ${sg(pk[0])} for ν and ${sg(pk[1])} for ν̄. ε<sub>eμ</sub> and ε<sub>eτ</sub> mainly move appearance; ε<sub>μτ</sub> mainly moves the disappearance dip.`,
    `At ${ene(x.peak, x)}, ΔP/P = ${sg(pk[0])} (ν) and ${sg(pk[1])} (ν̄). NOvA's 90% limits are roughly |ε<sub>eμ</sub>| &lt; 0.3 and |ε<sub>eτ</sub>| &lt; 0.4 away from the large-ε island. IceCube bounds ε<sub>μτ</sub> at the 10⁻³ level in its own normalization (arXiv:2201.03566).`,
  ]);
}
function map() {
  if (S.lv < 2) return;
  const x = site(), r = ref(), p = S.p, key = JSON.stringify([x.L, x.rho, x.peak, r.p, r.ord, N.which]);
  if (key !== N.key) {
    const t = performance.now();
    N.map = core.degeneracy(std({ res: 0 }), x.peak, N.which, EMAX, NE, NP, 48); N.key = key;
    $("nsi-speed").textContent = `${(NE * NP).toLocaleString("en-US")} cells, each profiled over 48 values of δ, in ${(performance.now() - t).toFixed(0)} ms`;
  }
  const z = N.map.map((v) => (Math.max(-2.3, Math.min(0, Math.log10(v + 1e-9))) + 2.3) / 2.3);
  const n = S.nsi, [m, ph] = N.which ? [n.et, n.pet] : [n.em, n.pem], pts = [];
  if (N.which && S.exp === "NOvA") pts.push({ x: 1.5, y: 1.8, c: "tau", r: 7, name: "NOvA paper" });
  if (m > 0) pts.push({ x: ((((p.dcp + ph) / 180) % 2) + 2) % 2, y: Math.min(m, EMAX), c: "mu", r: 6, name: pts.length && Math.abs(m - 1.8) < 0.2 ? "" : "you" });
  const lines = contour(N.map, grid(0, 2, NP), Array.from({ length: NE }, (_, j) => (EMAX * (j + 1)) / NE), 0.05);
  chart($("nsi-map"), { x: [0, 2], y: [0, EMAX], xl: `δCP + phase of ε(${N.which ? "eτ" : "eμ"}), in units of π`, yl: `|ε(${N.which ? "eτ" : "eμ"})|`, segs: [{ lines, c: "mu", w: 2.5, halo: true }], img: heat(z, NP, NE, ramp("ink", "bg"), 0, 1), pts, read: (a, b) => { const i = Math.round((a / 2) * (NP - 1)), j = Math.max(0, Math.round((b / EMAX) * NE) - 1); return b < 0 ? null : [`|ε| ${b.toFixed(2)} at ${a.toFixed(2)}π`, `mismatch ${pct(N.map[j * NP + i])}`]; } });
}
export function draw() {
  if (site().reactor) { S.exp = "NOvA"; syncAll(); }
  for (const el of document.querySelectorAll("[data-custom]")) el.hidden = S.exp !== "custom";
  curves(); map();
}
/** Set |eps| and delta_CP + phase, choosing the delta that best hides it in both beam modes. */
function place(eps, sum) {
  const x = site(), r = ref(), st = [0, 1].map((a) => core.channel(std({ anti: !!a, res: 0 }), [x.peak], 1, 0)[0]);
  let b = [Infinity, 0];
  for (let d = 0; d < 360; d += 1) {
    const q = { [N.which ? "et" : "em"]: eps, [N.which ? "pet" : "pem"]: (sum - d) * D }; let c = 0;
    for (const a of [0, 1]) c += (core.channel(point({ anti: !!a, res: 0, nsi: q, ord: r.ord, p: { ...r.p, dcp: d } }), [x.peak], 1, 0)[0] / st[a] - 1) ** 2;
    if (c < b[0]) b = [c, d];
  }
  clearNsi();
  S.p = { ...r.p, dcp: b[1] };
  S.nsi[N.which ? "et" : "em"] = +eps.toFixed(2);
  S.nsi[N.which ? "pet" : "pem"] = Math.round(((((sum - b[1]) % 360) + 540) % 360) - 180);
  syncAll(); draw();
  $("nsi-note").innerHTML = `With δ<sub>CP</sub> moved to ${b[1]}°, this NSI point differs from the standard one by ${pct(Math.sqrt(b[0] / 2))} at the beam peak, averaged over neutrinos and antineutrinos. Away from the peak the curves separate, which is what a fit to the full spectrum uses.`;
}
function pick() {
  const m = $("nsi-map"), k = m._map;
  place(Math.max(0.02, Math.min(EMAX, k.invY(m._hy))), 180 * Math.max(0, Math.min(2, k.inv(m._hx))));
}
export default {
  draw,
  // Other tabs get back the point they had, not a disguised or shifted one
  enter() { N.keep = { p: { ...S.p }, ord: S.ord, set: S.set }; },
  leave() { if (N.keep) { S.p = N.keep.p; S.ord = N.keep.ord; S.set = N.keep.set; } N.ref = null; },
  init() {
    const h = $("nsi-ctl");
    sharedControls(h, go, "n-", { beam: true });
    const g = group(h, "Flavor-changing"), n = (k) => ({ get: () => S.nsi[k], set: (v) => { S.nsi[k] = v; } });
    for (const [k, l, m] of [["em", "eμ", 1], ["et", "eτ", 2.5], ["mt", "μτ", 0.5]]) {
      slider(g, { id: "n-" + k, label: `|ε<sub>${l}</sub>|`, min: 0, max: m, step: 0.01, ...n(k), fmt: (v) => v.toFixed(2) }, go);
      slider(g, { id: "n-p" + k, lv: "2+", label: `phase δ<sub>${l}</sub>`, min: -180, max: 180, step: 1, ...n("p" + k), fmt: deg }, go);
    }
    const d = group(h, "Diagonal", "3+");
    for (const [k, l] of [["ee", "ee"], ["mm", "μμ"], ["tt", "ττ"]]) slider(d, { id: "n-" + k, label: `ε<sub>${l}</sub>`, min: -3, max: 3, step: 0.05, ...n(k), fmt: (v) => v.toFixed(2) }, go);
    button(h, "Clear all ε", () => { S.p = { ...ref().p }; clearNsi(); syncAll(); go(); });
    button(h, "Hide the ordering", () => {
      // Coloma & Schwetz: flip everything, so inverted ordering reproduces normal
      const { p, ord: was } = ref(); clearNsi(); S.ord = was === "NO" ? "IO" : "NO"; const d21 = p.dm21 / 100;
      // new dm31 = -(old dm32), so |new dm32| = |old dm31|
      S.p = { ...p, s12: 1 - p.s12, dm32: was === "NO" ? p.dm32 + d21 : p.dm32 - d21, dcp: (((180 - p.dcp) % 360) + 360) % 360 };
      S.nsi.ee = -2; setRef(p, was); syncAll(); go();
      $("nsi-note").innerHTML = `The colored curves now use ${S.ord === "IO" ? "inverted" : "normal"} ordering, sin²θ₁₂ = ${S.p.s12.toFixed(3)} and ε<sub>ee</sub> = −2. The dotted gray curves are still ${was === "NO" ? "normal" : "inverted"} ordering without NSI. They are identical in every channel, so the gray lines are hidden underneath.`;
    }, "3+");
    button(h, "NOvA paper settings", () => {
      // arXiv:2403.07266 Fig. 1: dm2_32 = 2.41e-3, sin^2 th23 = 0.57, dcp = 0.82 pi
      loadFit("nufit51", "NO"); S.exp = "NOvA"; N.which = 1;
      setRef({ ...S.p, s23: 0.57, dm32: 2.41, dcp: 147.6 }, "NO");
      place(1.8, 270);
    }, "3+");
    button(h, "Restore best fit", () => { N.ref = null; clearNsi(); loadFit("nufit60", "NO"); syncAll(); go(); }, "3+");
    seg($("nsi-which"), () => N.which, (v) => { N.which = +v; map(); });
    $("nsi-map").addEventListener("click", pick);
  },
};
