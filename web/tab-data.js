// Published parameters, and the live self-checks.
import * as core from "./core.js";
import { CHECKS, speed } from "./checks.js";
import { S, SETS, loadFit } from "./model.js";
import { $, seg, syncAll } from "./ui.js";

const PAR = [["s12", "sin²θ₁₂", 3], ["s13", "sin²θ₁₃", 4], ["s23", "sin²θ₂₃", 2], ["dm21", "Δm²₂₁ (10⁻⁵ eV²)", 2], ["dm3l", "", 2], ["dcp", "δ (degrees)", 0]];
const M = { ord: "NO" };
function drawM() {
  const no = M.ord === "NO";
  $("ms-forest").innerHTML = `<div class="par">${PAR.map(([k, n, d]) => {
    const rows = SETS.filter((s) => s.orderings[M.ord]?.[k]).map((s) => [s, s.orderings[M.ord][k].map((v, i) => (k === "dm3l" && !no && i === 0 ? -v : v))]);
    let lo = Math.min(...rows.map(([, v]) => v[0] - v[2])), hi = Math.max(...rows.map(([, v]) => v[0] + v[1])); const pad = (hi - lo) * 0.08; lo -= pad; hi += pad;
    const X = (v) => (100 * (v - lo)) / (hi - lo);
    return `<figure><figcaption>${k === "dm3l" ? (no ? "Δm²₃₁ (10⁻³ eV²)" : "|Δm²₃₂| (10⁻³ eV²)") : n}</figcaption>${rows.map(([s, v]) => `<div class="row ${s.kind === "measurement" ? "meas" : ""} ${s.key === S.set ? "on" : ""}" title="${s.name}: ${v[0].toFixed(d + 1)} +${v[1]} −${v[2]}"><span>${s.name}</span><div><b style="left:${X(v[0] - v[2])}%;width:${X(v[0] + v[1]) - X(v[0] - v[2])}%"></b><i style="left:${X(v[0])}%"></i></div></div>`).join("")}<div class="axis"><span></span><div><span>${lo.toFixed(d)}</span><span>${hi.toFixed(d)}</span></div></div></figure>`;
  }).join("")}</div>`;
  $("ms-note").innerHTML = `<i class="key"></i><b>Circles</b> are global fits, which combine many experiments. <i class="key meas"></i><b>Squares</b> are single results, which also feed into the fits, so they are not independent. Before JUNO, NuFIT 6.0 knew sin²θ₁₂ to about 4%. JUNO's first 59 days brought NuFIT 6.1 to about 2%.`;
  $("ms-src").innerHTML = SETS.map((s) => `<div><b>${s.name}</b><p>${s.note}<br><a href="${s.url}" target="_blank" rel="noopener">${s.source}</a></p>${s.kind === "global fit" ? `<button class="btn" data-k="${s.key}" ${s.key === S.set ? "disabled" : ""}>${s.key === S.set ? "In use" : "Use this fit"}</button>` : ""}</div>`).join("");
}
export const measurements = {
  draw: drawM,
  init() {
    seg($("ms-ord"), () => M.ord, (v) => { M.ord = v; drawM(); });
    $("ms-src").addEventListener("click", (e) => { const b = e.target.closest("button"); if (b) { loadFit(b.dataset.k, S.ord); syncAll(); drawM(); } });
  },
};

const EXT = [
  ["OscLib, NOvA's calculator", "600 committed points and a separate 20,000-point scan: T2K, NOvA and DUNE, both orderings and beam modes, all nine channels, diagonal and off-diagonal NSI.", "2 × 10⁻¹⁴"],
  ["nuprobe, an independent analytic code", "NSI in both orderings, and 3+1 with the neutral-current potential.", "10⁻⁹"],
  ["NumPy reference engine", "3,000 random points per test run, exact diagonalization with LAPACK.", "2 × 10⁻¹⁴"],
  ["NuFast (arXiv:2405.02400)", "Standard oscillations. The gap comes from rounded constants in NuFast, not from either method.", "3 × 10⁻⁵"],
  ["JUNO matter bias (arXiv:1910.12900)", "Fitting JUNO without matter effects should shift sin²θ₁₂ by −1.1% and Δm²₂₁ by +0.19%. The Rust test repeats that fit and lands on both.", "agrees"],
];
let ran = false;
function run() {
  ran = true;
  const list = $("ck-list"); list.innerHTML = ""; let ok = 0, i = 0; const t0 = performance.now();
  const next = () => {
    if (i === CHECKS.length) { const s = speed(); $("ck-sum").innerHTML = `<b>${ok} of ${CHECKS.length} passed</b> in ${((performance.now() - t0) / 1e3).toFixed(1)} s. Your device computes ${Math.round(s / 1e6)} million probabilities per second.`; return; }
    const [n, d, f] = CHECKS[i++]; let r; try { r = f(); } catch (e) { r = { ok: false, text: e.message }; }
    ok += r.ok; const el = document.createElement("div");
    el.innerHTML = `<p><b style="white-space:normal">${n}</b><br><span>${d}</span></p><b class="${r.ok ? "ok" : "no"}">${r.ok ? "Pass" : "Fail"}, ${r.text}</b>`; list.append(el);
    $("ck-sum").textContent = `Running ${i} of ${CHECKS.length}`; setTimeout(next);
  };
  next();
}
export const checks = {
  draw() { if (!ran) run(); },
  init() {
    $("ck-run").addEventListener("click", run);
    $("ck-ext").innerHTML = EXT.map(([n, d, v]) => `<div><p><b style="white-space:normal">${n}</b><br><span>${d}</span></p><b>${v}</b></div>`).join("");
  },
};
