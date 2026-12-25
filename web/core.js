// Thin wrapper over the Rust core (rust/src/ffi.rs). All buffers are allocated once.
import WASM from "./nuosc-wasm.js";

const NPAR = 30, NE = 4096, NMAP = 512 * 384;
let x, P, E, L, OUT, MAP;

export async function init() {
  const bytes = Uint8Array.from(atob(WASM), (c) => c.charCodeAt(0));
  const { instance } = await WebAssembly.instantiate(bytes, {});
  x = instance.exports;
  const at = [NPAR, NE, NE, NE * 16, NMAP / 2].map((n) => [x.nuosc_alloc(n), n]);
  // Views are made after the last allocation, since growing memory detaches older ones
  [P, E, L, OUT] = at.map(([p, n]) => new Float64Array(x.memory.buffer, p, n));
  MAP = new Float32Array(x.memory.buffer, at[4][0], NMAP);
}

/** Encode a point. Angles in radians, dm2 in eV^2; missing NSI and sterile entries are zero. */
function load(q) {
  const n = q.nsi || {}, s = q.sterile;
  P.set([q.L, q.rho, 0.5, q.yn ?? 0.5, q.anti ? 1 : 0,
    q.th12, q.th13, q.th23, q.dcp, q.dm21, q.dm31,
    n.ee || 0, n.mm || 0, n.tt || 0,
    n.em || 0, n.pem || 0, n.et || 0, n.pet || 0, n.mt || 0, n.pmt || 0,
    s ? 4 : 3, s?.th14 || 0, s?.th24 || 0, s?.th34 || 0, s?.d14 || 0, s?.d24 || 0, s?.dm41 || 0,
    q.res || 0, 0, 0]);
}

/** P[i * N * N + beta * N + alpha] for nu_alpha -> nu_beta, N = 3 or 4. */
export function spectrum(q, energies) {
  load(q);
  const n = energies.length, N = q.sterile ? 4 : 3;
  E.set(energies);
  x.nuosc_spectrum(P.byteOffset, E.byteOffset, n, OUT.byteOffset);
  return OUT.slice(0, n * N * N);
}

/** One channel of a spectrum, as its own array. */
export function channel(q, energies, a, b) {
  const s = spectrum(q, energies), N = q.sterile ? 4 : 3, r = new Float64Array(energies.length);
  for (let i = 0; i < r.length; i++) r[i] = s[i * N * N + b * N + a];
  return r;
}

/** Float32 map [iL * nE + iE] of P(a -> b). */
export function oscillogram(q, energies, baselines, a, b) {
  load(q);
  E.set(energies);
  L.set(baselines);
  x.nuosc_oscillogram(P.byteOffset, E.byteOffset, energies.length, L.byteOffset, baselines.length, a, b, MAP.byteOffset);
  return MAP.slice(0, energies.length * baselines.length);
}

/** [nu, nubar, nu, nubar, ...] for delta_CP from -pi to pi. */
export function biprob(q, e, n) {
  load(q);
  x.nuosc_biprob(P.byteOffset, e, n, OUT.byteOffset);
  return OUT.slice(0, 2 * n);
}

/** Mismatch map [ieps * nphase + iphase]; which is 0 for e-mu and 1 for e-tau. */
export function degeneracy(q, e, which, epsMax, neps, nphase, ndcp) {
  load(q);
  x.nuosc_degeneracy(P.byteOffset, e, which, epsMax, neps, nphase, ndcp, MAP.byteOffset);
  return MAP.slice(0, neps * nphase);
}

/** Five columns per energy: PDG 14.77 atmospheric, solar, interference; 14.76; vacuum Pee. */
export function textbook(q, energies) {
  load(q);
  E.set(energies);
  x.nuosc_textbook(P.byteOffset, E.byteOffset, energies.length, OUT.byteOffset);
  return OUT.slice(0, 5 * energies.length);
}

/** Two-flavour appearance. mode 0: xs are energies at L = fixed. mode 1: xs are baselines. */
export function twoFlavour(theta, dm2, fixed, rhoYe, anti, mode, xs) {
  E.set(xs);
  x.nuosc_two_flavour(theta, dm2, fixed, rhoYe, anti ? 1 : 0, mode, E.byteOffset, xs.length, OUT.byteOffset);
  return OUT.slice(0, xs.length);
}
