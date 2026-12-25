// Self-checks. They run in the browser on the Checks tab and in CI under Node.
import * as core from "./core.js";
import { REF } from "./reference.js";
import { D, grid } from "./model.js";

const KM = 1e3 / (299792458 * 6.582119569e-25 * 1e9);
const ph = (dm, L, e) => (dm * L * KM) / (4 * e * 1e9);
const s2 = (v) => Math.asin(Math.sqrt(v));
export const NUFIT60 = { L: 810, rho: 2.74, th12: s2(0.308), th13: s2(0.02215), th23: s2(0.47), dcp: 212 * D, dm21: 7.49e-5, dm31: 2.513e-3 };

function rng(seed) {
  let a = seed;
  return (lo = 0, hi = 1) => { a = (a + 0x6d2b79f5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return lo + (hi - lo) * (((t ^ (t >>> 14)) >>> 0) / 4294967296); };
}
function random(r, o = {}) {
  const q = { ...NUFIT60, L: r(100, 1300), anti: r() < 0.5, th12: s2(r(0.25, 0.36)), th23: s2(r(0.35, 0.65)), dcp: r(-3.14, 3.14), dm31: (r() < 0.5 ? 1 : -1) * r(2.3e-3, 2.6e-3) };
  if (o.nsi) q.nsi = { em: r(), pem: r(-3, 3), et: r(0, 2), pet: r(-3, 3), mt: r(), pmt: r(-3, 3), ee: r(-3, 3), mm: r(-2, 2), tt: r(-2, 2) };
  if (o.sterile) q.sterile = { th14: r(0, 0.4), th24: r(0, 0.4), th34: r(0, 0.6), dm41: 10 ** r(-3, 1.5), d14: r(-3, 3), d24: r(-3, 3) };
  return q;
}
const maxDiff = (a, b) => a.reduce((m, v, i) => Math.max(m, Math.abs(v - b[i])), 0);
const jmax = (q) => (Math.sin(2 * q.th12) * Math.sin(2 * q.th23) * Math.sin(2 * q.th13) * Math.cos(q.th13)) / 8;
const E = grid(0.5, 6, 20);
const below = (v, lim, unit = "") => ({ ok: v < lim, text: `${v === 0 ? "exact" : v < 1e-3 ? v.toExponential(1) : v.toFixed(4)}${unit}` });

export const CHECKS = [
  ["The chances always add up to 100%", "2,000 random universes, half with new interactions, half with a sterile neutrino.", () => {
    const r = rng(1); let m = 0;
    for (let i = 0; i < 2000; i++) {
      const q = random(r, { nsi: i % 2, sterile: i % 4 > 1 }), N = q.sterile ? 4 : 3, p = core.spectrum(q, [r(0.3, 8)]);
      for (let a = 0; a < N; a++) { let u = 0, v = 0; for (let b = 0; b < N; b++) { u += p[b * N + a]; v += p[a * N + b]; } m = Math.max(m, Math.abs(u - 1), Math.abs(v - 1)); }
    }
    return below(m, 1e-11);
  }],
  ["Agrees with OscLib, the code used by NOvA", `${REF.length} reference points with NSI, both orderings and both beam modes, from OscLib's PMNS_NSI class.`, () => {
    let m = 0;
    for (const v of REF) {
      const q = { L: v[1], rho: v[2], anti: v[3] < 0, th12: v[4], th13: v[5], th23: v[6], dm21: v[7], dm31: v[8] + v[7], dcp: v[9], nsi: { ee: v[10], em: v[11], et: v[12], mm: v[13], mt: v[14], tt: v[15], pem: v[16], pet: v[17], pmt: v[18] } };
      const p = core.spectrum(q, [v[0]]);
      for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) m = Math.max(m, Math.abs(p[b * 3 + a] - v[19 + a * 3 + b]));
    }
    return below(m, 1e-11);
  }],
  ["Matter and antimatter mirror each other in empty space", "CPT symmetry: P(α→β) for neutrinos equals P(β→α) for antineutrinos.", () => {
    const r = rng(2); let m = 0;
    for (let i = 0; i < 300; i++) {
      const q = { ...random(r), rho: 0, anti: false }, a = core.spectrum(q, E), b = core.spectrum({ ...q, anti: true }, E);
      for (let n = 0; n < E.length; n++) for (let x = 0; x < 3; x++) for (let y = 0; y < 3; y++) m = Math.max(m, Math.abs(a[n * 9 + y * 3 + x] - b[n * 9 + x * 3 + y]));
    }
    return below(m, 1e-11);
  }],
  ["CP violation follows the Jarlskog formula", "In vacuum, P(νμ→νe) − P(ν̄μ→ν̄e) = −16 J sinΔ₂₁ sinΔ₃₁ sinΔ₃₂.", () => {
    const r = rng(3); let m = 0;
    for (let i = 0; i < 300; i++) {
      const q = { ...random(r), rho: 0, anti: false }, a = core.channel(q, E, 1, 0), b = core.channel({ ...q, anti: true }, E, 1, 0);
      E.forEach((e, n) => { m = Math.max(m, Math.abs(a[n] - b[n] + 16 * jmax(q) * Math.sin(q.dcp) * Math.sin(ph(q.dm21, q.L, e)) * Math.sin(ph(q.dm31, q.L, e)) * Math.sin(ph(q.dm31 - q.dm21, q.L, e)))); });
    }
    return below(m, 1e-11);
  }],
  ["The Jarlskog invariant matches the PDG", "PDG 2026 quotes J<sub>max</sub> = 0.0333 ± 0.0007.", () => { const j = jmax(NUFIT60); return { ok: Math.abs(j - 0.0333) < 7e-4, text: j.toFixed(4) }; }],
  ["The phase constant is 1.267", "PDG 2026 Eq. 14.40, for eV², km and GeV.", () => { const k = ph(1, 1, 1); return { ok: Math.abs(k - 1.267) < 5e-4, text: k.toFixed(4) }; }],
  ["The PDG formulas track the exact result at NOvA", "Largest gap between Eq. 14.77 and the full calculation, 1.2 to 3.5 GeV, over 16 combinations of δ and ordering.", () => {
    const e = grid(1.2, 3.5, 60); let m = 0;
    for (let i = 0; i < 16; i++) { const q = { ...NUFIT60, dcp: ((i >> 1) * Math.PI) / 4, dm31: i % 2 ? -2.41e-3 : 2.513e-3 }, x = core.channel(q, e, 1, 0), t = core.textbook(q, e); x.forEach((v, n) => { m = Math.max(m, Math.abs(v - t[5 * n] - t[5 * n + 1] - t[5 * n + 2])); }); }
    return below(m, 4e-3);
  }],
  ["Reactor formula in vacuum", "JUNO baseline, 1.8 to 9 MeV, against the analytic three-flavor survival probability.", () => {
    const e = grid(0.0018, 0.009, 400), q = { ...NUFIT60, L: 52.5, rho: 0, anti: true }, x = core.channel(q, e, 0, 0), t = core.textbook(q, e);
    return below(maxDiff(x, Float64Array.from(e, (_, i) => t[5 * i + 4])), 1e-10);
  }],
  ["The mass ordering can be hidden", "Coloma and Schwetz (arXiv:1604.05772): inverted ordering with ε<sub>ee</sub> = −2 is identical to normal ordering.", () => {
    const r = rng(4); let m = 0;
    for (let i = 0; i < 200; i++) { const q = random(r); m = Math.max(m, maxDiff(core.spectrum(q, E), core.spectrum({ ...q, th12: Math.PI / 2 - q.th12, dm31: q.dm21 - q.dm31, dcp: Math.PI - q.dcp, nsi: { ee: -2 } }, E))); }
    return below(m, 1e-9);
  }],
  ["NOvA's degenerate NSI point is reproduced", "At |ε<sub>eτ</sub>| = 1.8 and δ<sub>CP</sub> + δ<sub>eτ</sub> = 3π/2 the paper finds spectra matching the standard case. Mismatch at 1.9 GeV:", () => {
    const q = { ...NUFIT60, th12: 33.44 * D, th13: 8.57 * D, th23: s2(0.57), dcp: 0.82 * Math.PI, dm21: 7.42e-5, dm31: 2.4842e-3 };
    const v = core.degeneracy(q, 1.9, 1, 2.5, 100, 61, 48)[71 * 61 + 45];
    return { ok: v < 0.05, text: (v * 100).toFixed(1) + "%" };
  }],
  ["A sterile neutrino with no mixing changes nothing", "3+1 with all new angles at zero against plain three flavors.", () => {
    const r = rng(5); let m = 0;
    for (let i = 0; i < 100; i++) { const q = random(r, { nsi: 1 }), a = core.channel(q, E, 1, 1); m = Math.max(m, maxDiff(a, core.channel({ ...q, sterile: { dm41: r(0.1, 9) } }, E, 1, 1))); }
    return below(m, 1e-9);
  }],
  ["The maps agree with the curves", "Distance–energy map against point-by-point calculation, sterile and NSI on.", () => {
    const q = random(rng(6), { nsi: 1, sterile: 1 }), L = grid(0, 1300, 12), o = core.oscillogram(q, E, L, 1, 0); let m = 0;
    L.forEach((l, j) => core.channel({ ...q, L: l }, E, 1, 0).forEach((v, i) => { m = Math.max(m, Math.abs(v - o[j * E.length + i])); }));
    return below(m, 1e-6);
  }],
];

/** Probabilities per second for a three-flavour spectrum (nine per energy). */
export function speed() {
  const e = grid(0.5, 5, 4000), q = { ...NUFIT60 };
  let n = 0; const t0 = performance.now();
  while (performance.now() - t0 < 120) { core.spectrum(q, e); n += 36000; }
  return n / ((performance.now() - t0) / 1e3);
}
