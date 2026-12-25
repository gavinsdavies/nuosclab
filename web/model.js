// Shared physics state: experiments, published parameter sets and the current settings.
import { SETS } from "./parameters.js";

export const D = Math.PI / 180;
export { SETS };
export const setBy = (k) => SETS.find((s) => s.key === k);
export const FITS = SETS.filter((s) => s.kind === "global fit");

// a, b: initial and final flavour of the headline channel. Energies in GeV.
export const EXPS = {
  T2K: { name: "T2K", L: 295, rho: 2.6, e: [0.1, 2], peak: 0.6, src: "295 km, 2.6 g/cm³. Hyper-Kamiokande shares this baseline." },
  NOvA: { name: "NOvA", L: 810, rho: 2.74, e: [0.5, 5], peak: 1.9, src: "810 km, 2.74 ± 0.10 g/cm³ (arXiv:2403.07266)." },
  DUNE: { name: "DUNE", L: 1284.9, rho: 2.848, e: [0.5, 8], peak: 2.5, src: "1284.9 km, 2.848 g/cm³ (DUNE TDR, arXiv:2002.03005)." },
  JUNO: { name: "JUNO", L: 52.5, rho: 2.45, e: [0.0018, 0.009], peak: 0.0035, reactor: true, src: "52.5 km, 2.45 ± 0.15 g/cm³ (arXiv:2204.13249). Energies are in MeV." },
  DayaBay: { name: "Daya Bay", L: 1.65, rho: 2.6, e: [0.0018, 0.009], peak: 0.0035, reactor: true, src: "Far hall, about 1.65 km from the reactors. Energies are in MeV." },
  KamLAND: { name: "KamLAND", L: 180, rho: 2.6, e: [0.0018, 0.009], peak: 0.0035, reactor: true, src: "About 180 km on average from many reactors. Energies are in MeV." },
  custom: { name: "Your own", L: 2500, rho: 3.0, e: [0.5, 12], peak: 4, src: "Choose any baseline and density. Constant density is a poor model beyond a few thousand kilometres." },
};

const NONSI = () => ({ em: 0, pem: 0, et: 0, pet: 0, mt: 0, pmt: 0, ee: 0, mm: 0, tt: 0 });
export const S = {
  lv: 2, exp: "NOvA", set: "nufit60", ord: "NO", p: {}, res: 0,
  L: 2500, rho: 3.0, nsi: { ...NONSI(), et: 0.2 },
  st: { s14: 0, s24: 0.04, s34: 0, dm41: 3.5, d24: 0 },
};
export const clearNsi = () => { S.nsi = NONSI(); };

/** Best-fit values, with gaps in single-experiment sets filled from NuFIT 6.0. */
export function bestFit(key = S.set, ord = S.ord) {
  const base = setBy("nufit60").orderings[ord], s = setBy(key).orderings;
  let row = s[ord], flipped = false;
  if (!row) { row = { ...s.NO, dm3l: undefined }; flipped = true; }
  const v = (k) => (row[k] || base[k])[0], dm21 = v("dm21"), d3 = v("dm3l");
  return { s12: v("s12"), s13: v("s13"), s23: v("s23"), dcp: v("dcp"), dm21, dm32: Math.abs(ord === "NO" ? d3 - dm21 / 100 : d3), flipped };
}
export function loadFit(key = S.set, ord = S.ord) {
  S.set = key; S.ord = ord;
  const b = bestFit();
  S.flipped = b.flipped; delete b.flipped;
  S.p = b;
}
loadFit();

export const site = () => { const x = EXPS[S.exp]; return S.exp === "custom" ? { ...x, L: S.L, rho: S.rho } : x; };

/** Physics point for the core from slider-style values. */
export function point(o = {}) {
  const p = { ...S.p, ...o.p }, x = o.site || site(), ord = o.ord || S.ord, a = (v) => Math.asin(Math.sqrt(v));
  return {
    L: x.L, rho: x.rho, anti: !!o.anti, res: o.res ?? S.res,
    th12: a(p.s12), th13: a(p.s13), th23: a(p.s23), dcp: p.dcp * D,
    dm21: p.dm21 * 1e-5, dm31: (ord === "NO" ? 1 : -1) * p.dm32 * 1e-3 + p.dm21 * 1e-5,
    nsi: o.nsi, sterile: o.sterile,
  };
}
export function sterilePoint(o = {}) {
  const t = S.st, a = (v) => Math.asin(Math.sqrt(v));
  return point({ ...o, sterile: { th14: a(t.s14), th24: a(t.s24), th34: a(t.s34), dm41: t.dm41, d24: t.d24 * D } });
}
export const grid = (lo, hi, n, log) => Float64Array.from({ length: n }, (_, i) => (log ? lo * (hi / lo) ** (i / (n - 1)) : lo + ((hi - lo) * i) / (n - 1)));
export const pct = (v, d = 1) => (100 * v).toFixed(d) + "%";
/** Axis label: percent with a decimal only when needed. */
export const pc = (v) => `${+(100 * v).toFixed(1)}%`;
export const ene = (e, x) => (x?.reactor ? (e * 1e3).toFixed(2) + " MeV" : (+e).toPrecision(3) + " GeV");
export const FL = ["e", "μ", "τ", "s"], FC = ["e", "mu", "tau", "s"];
