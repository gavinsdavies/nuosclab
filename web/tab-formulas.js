// The formulas, one idea per step, each with a live figure.
import * as core from "./core.js";
import { chart, col, describe, fit, flavorFill, onFlavor } from "./plot.js";
import { D, EXPS, FC, FL, S, bestFit, grid, pc, pct, point } from "./model.js";
import { $, slider, select, check, byLevel, syncAll, deg, f3 } from "./ui.js";
import { tex } from "./math.js";

const F = { d1: 212, o1: "NO", le: 400, c2: "10", s3: 0.95, d3: 2.5, ch4: "11", d5: 270, rho: 2.848, d6: 212, exp7: "NOvA", d7: 212, o7: "NO", off: {}, book: true, ee: -2, et: 0.3 };
const K = 1.266932, a2 = (v) => Math.asin(Math.sqrt(v));
const font = (g, w = 600, s = 14) => { g.font = `${w} ${s}px "Archivo", system-ui, sans-serif`; };

/** PDG mixing matrix as [alpha][i] = [re, im]. */
function mix(p, dcp) {
  const [s12, s13, s23] = [p.s12, p.s13, p.s23].map(Math.sqrt), [c12, c13, c23] = [p.s12, p.s13, p.s23].map((v) => Math.sqrt(1 - v)), c = Math.cos(dcp * D), s = Math.sin(dcp * D);
  return [[[c12 * c13, 0], [s12 * c13, 0], [s13 * c, -s13 * s]],
    [[-s12 * c23 - c12 * s23 * s13 * c, -c12 * s23 * s13 * s], [c12 * c23 - s12 * s23 * s13 * c, -s12 * s23 * s13 * s], [s23 * c13, 0]],
    [[s12 * s23 - c12 * c23 * s13 * c, -c12 * c23 * s13 * s], [-c12 * s23 - s12 * c23 * s13 * c, -s12 * c23 * s13 * s], [c23 * c13, 0]]];
}
const mul = (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]], cj = (a) => [a[0], -a[1]], n2 = (a) => a[0] ** 2 + a[1] ** 2;
const splits = (p) => { const d21 = p.dm21 * 1e-5, d31 = p.dm32 * 1e-3 + d21; return [d21, d31, d31 - d21]; };

// ---- figures ----
function masses(cv) {
  const { g, w, h } = fit(cv), p = bestFit("nufit60", F.o1), U = mix(p, F.d1), no = F.o1 === "NO";
  const y = no ? [h * 0.8, h * 0.66, h * 0.2] : [h * 0.34, h * 0.2, h * 0.8], x0 = 58, W = w - 74, bh = 32;
  font(g); g.textBaseline = "middle";
  for (let i = 0; i < 3; i++) {
    let x = x0; g.fillStyle = col("ink"); g.textAlign = "left"; g.fillText(`ν${"₁₂₃"[i]}`, 14, y[i]);
    for (let a = 0; a < 3; a++) {
      const v = n2(U[a][i]), k = v * W; g.beginPath(); g.rect(x, y[i] - bh / 2, k - 2, bh); flavorFill(g, FC[a]);
      if (k > 58) { g.textAlign = "center"; onFlavor(g, FC[a], `${FL[a]} ${pct(v, 0)}`, x + k / 2, y[i]); }
      x += k;
    }
  }
  describe(cv, `${no ? "Normal" : "Inverted"} ordering. ` + [0, 1, 2].map((i) => `Mass state ${i + 1}: ${["electron", "muon", "tau"].map((n, a) => `${pct(n2(U[a][i]), 0)} ${n}`).join(", ")}.`).join(" "));
  g.fillStyle = col("soft"); font(g, 500, 13); g.textAlign = "left";
  g.fillText(`large gap, about 2.5 × 10⁻³ eV²`, x0, h * 0.5 - (no ? 14 : -6)); g.fillText("heavier ↑", 14, 14);
}
function phasors(cv) {
  const { g, w, h } = fit(cv), p = bestFit("nufit60", "NO"), U = mix(p, F.d1), m = [0, ...splits(p).slice(0, 2)];
  const R = Math.min(w / 6.6, h * 0.34), cy = h * 0.44, said = [];
  for (let b = 0; b < 3; b++) {
    const cx = (w * (b + 0.5)) / 3; g.strokeStyle = col("line"); g.lineWidth = 2; g.beginPath(); g.arc(cx, cy, R, 0, 7); g.stroke();
    let t = [0, 0];
    for (let i = 0; i < 3; i++) {
      const z = mul(mul(cj(U[1][i]), U[b][i]), [Math.cos(2 * K * m[i] * F.le), -Math.sin(2 * K * m[i] * F.le)]), n = [t[0] + z[0], t[1] + z[1]];
      g.strokeStyle = col("ink"); g.globalAlpha = 0.35 + 0.2 * i; g.lineWidth = 3; g.beginPath(); g.moveTo(cx + t[0] * R, cy - t[1] * R); g.lineTo(cx + n[0] * R, cy - n[1] * R); g.stroke(); g.globalAlpha = 1;
      t = n;
    }
    g.strokeStyle = col(FC[b]); g.lineWidth = 6; g.lineCap = "round"; g.beginPath(); g.moveTo(cx, cy); g.lineTo(cx + t[0] * R, cy - t[1] * R); g.stroke();
    g.fillStyle = col("ink"); font(g); g.textAlign = "center"; g.fillText(`${FL[b]}: ${pct(n2(t), 0)}`, cx, cy + R + 28); said.push(`${["electron", "muon", "tau"][b]} ${pct(n2(t), 0)}`);
  }
  describe(cv, `Three amplitudes added end to end for each flavor at L/E = ${F.le} km/GeV. Chance of each: ${said.join(", ")}.`);
}
const plain2 = (cv) => {
  const x = grid(0, 2000, 500), y = x.map((v) => F.s3 * Math.sin(K * F.d3 * 1e-3 * v) ** 2);
  chart(cv, { x: [0, 2000], y: [0, 1.04], xl: "L/E (km/GeV)", yl: "Chance of changing", series: [{ x, y, c: "e" }], vl: [{ x: 1.2398 / (F.d3 * 1e-3), name: "first maximum" }], read: (v) => [`L/E ${v.toFixed(0)}`, pct(F.s3 * Math.sin(K * F.d3 * 1e-3 * v) ** 2)] });
};
function pairs(cv) {
  const p = bestFit("nufit60", "NO"), U = mix(p, p.dcp), [d21, d31, d32] = splits(p), [a, b] = [+F.ch4[0], +F.ch4[1]], x = grid(0, a || b ? 2500 : 40000, 900);
  const W = (i, j) => mul(mul(cj(U[a][i]), U[b][i]), mul(U[a][j], cj(U[b][j]))), t21 = W(1, 0), t31 = W(2, 0), t32 = W(2, 1);
  const f = (t, d) => x.map((v) => -4 * t[0] * Math.sin(K * d * v) ** 2 + 2 * t[1] * Math.sin(2 * K * d * v)), s = f(t21, d21), l = f(t31, d31), m = f(t32, d32), fast = l.map((v, i) => v + m[i]), k = a === b ? 1 : 0, tot = x.map((_, i) => k + s[i] + fast[i]);
  const lo = Math.min(...s, ...fast, 0), hi = Math.max(...tot, ...s, ...fast);
  chart(cv, { x: [0, x[899]], y: [lo * 1.08, hi * 1.08 + 0.01], xl: "L/E (km/GeV)", yl: `P(ν${FL[a]} → ν${FL[b]}) in vacuum`, series: [{ x, y: s, c: "tau", w: 2, dash: [2, 4], name: "slow, Δm²₂₁", at: 0.62, dy: a === b ? 16 : -12 }, { x, y: fast, c: "mu", w: 2, name: "fast, Δm²₃₁ and Δm²₃₂", at: 0.3, dy: a === b ? 16 : -12 }, { x, y: tot, c: "ink", name: "total", at: 0.93 }], read: (v) => { const i = Math.round((v / x[899]) * 899); return [`L/E ${v.toFixed(0)}`, `total ${pct(tot[i])}`]; } });
}
function cp(cv) {
  const p = { ...bestFit("nufit60", "NO"), dcp: F.d5 }, site = { ...EXPS.DUNE, rho: 0 }, e = grid(0.5, 6, 500), q = point({ site, p, ord: "NO", res: 0 }), a = core.channel(q, e, 1, 0), b = core.channel({ ...q, anti: true }, e, 1, 0);
  chart(cv, { x: [0.5, 6], y: [0, 0.14], xl: "Energy (GeV)", yl: "P(νμ → νe), 1285 km of vacuum", yf: pc, series: [{ x: e, y: b, c: "e", w: 2, dash: [7, 5], name: "antineutrinos", at: 0.62, dy: -14 }, { x: e, y: a, c: "e", name: "neutrinos", at: 0.32, dy: -14 }], read: (v) => [`${v.toFixed(2)} GeV`, `ν ${pct(core.channel(q, [v], 1, 0)[0], 2)}`, `ν̄ ${pct(core.channel({ ...q, anti: true }, [v], 1, 0)[0], 2)}`] });
  const j = (Math.sin(2 * a2(p.s12)) * Math.sin(2 * a2(p.s23)) * Math.sin(2 * a2(p.s13)) * Math.sqrt(1 - p.s13)) / 8;
  $("o-cp").textContent = `J = ${j.toFixed(4)} × sin(${F.d5}°) = ${(j * Math.sin(F.d5 * D)).toFixed(4)}`;
}
function matter(cv) {
  const site = { ...EXPS.DUNE, rho: F.rho }, e = grid(0.5, 8, 600), y = (o) => core.channel(point({ site, ord: o, p: { ...bestFit("nufit60", o), dcp: F.d6 }, res: 0 }), e, 1, 0);
  chart(cv, { x: [0.5, 8], y: [0, 0.14], xl: "Energy (GeV)", yl: "P(νμ → νe) at 1285 km", yf: pc, series: [{ x: e, y: y("IO"), c: "mu", name: "inverted", at: 0.5, dy: 18 }, { x: e, y: y("NO"), c: "e", name: "normal", at: 0.36, dy: -14 }] });
}
function appearance(cv) {
  const x = EXPS[F.exp7], b = bestFit("nufit60", F.o7), q = point({ site: x, ord: F.o7, p: { ...b, dcp: F.d7 }, res: 0 }), e = grid(x.peak * 0.45, x.e[1], 500), ex = core.channel(q, e, 1, 0), t = core.textbook(q, e), T = (k) => Float64Array.from(e, (_, i) => t[5 * i + k]);
  const at = T(0), so = T(1), it = T(2), sum = e.map((_, i) => (F.off.atm ? 0 : at[i]) + (F.off.sol ? 0 : so[i]) + (F.off.int ? 0 : it[i])), any = F.off.atm || F.off.sol || F.off.int;
  const hi = 1.15 * Math.max(...ex, ...at), lo = 1.15 * Math.min(0, ...it);
  chart(cv, { x: [e[0], e[499]], y: [lo, hi], xl: "Energy (GeV)", yl: `P(νμ → νe) at ${x.name}`, yf: pc, series: [
    ...(F.off.atm ? [] : [{ x: e, y: at, c: "mu", w: 2 }]), ...(F.off.sol ? [] : [{ x: e, y: so, c: "e", w: 2, dash: [7, 5] }]), ...(F.off.int ? [] : [{ x: e, y: it, c: "tau", w: 2, dash: [2, 4] }]),
    { x: e, y: ex, c: "ref", w: 7, dash: [], name: "exact", at: 0.7, dy: -16 }, { x: e, y: sum, c: "ink", w: 2, name: any ? "sum of what is on" : "", at: 0.5, dy: 18 }],
  read: (v) => { const z = core.textbook(q, [v]), k = core.channel(q, [v], 1, 0)[0]; return [`${v.toFixed(2)} GeV`, `exact ${pct(k, 2)}`, `formula ${pct(z[0] + z[1] + z[2], 2)}`]; } });
  let m = 0; ex.forEach((v, i) => { if (e[i] > x.peak * 0.65) m = Math.max(m, Math.abs(v - at[i] - so[i] - it[i])); });
  $("o-app").textContent = `Largest gap between the full formula and the exact result above ${(x.peak * 0.65).toFixed(1)} GeV: ${pct(m, 2)}`;
  for (const n of document.querySelectorAll("#f-appearance .term")) n.classList.toggle("off", !!F.off[n.dataset.term]);
}
function ordering(cv) {
  const p = bestFit("nufit60", "NO"), d = p.dm21 / 100, dee = p.dm32 + (1 - p.s12) * d, x = EXPS.JUNO, e = grid(0.0018, 0.009, 1600), y = (o) => core.channel(point({ site: x, anti: true, ord: o, p: { ...p, dm32: o === "NO" ? p.dm32 : dee + (1 - p.s12) * d }, res: 0 }), e, 0, 0);
  chart(cv, { x: [0.0018, 0.009], y: [0, 1.02], xf: (v) => String(+(v * 1e3).toFixed(1)), xl: "Energy (MeV)", yl: "JUNO: chance of survival", yf: pc, series: [{ x: e, y: y("IO"), c: "mu", w: 2, name: "inverted", at: 0.1, dy: -24 }, { x: e, y: y("NO"), c: "e", w: 2, name: "normal", at: 0.93, dy: 20 }] });
}
function nsiFig(cv) {
  const e = grid(0.5, 8, 500), x = EXPS.DUNE, q = point({ site: x, ord: "NO", p: bestFit("nufit60", "NO"), res: 0 }), a = core.channel(q, e, 1, 0), io = { ...q, th12: Math.PI / 2 - q.th12, dm31: q.dm21 - q.dm31, dcp: Math.PI - q.dcp, nsi: { ee: F.ee } }, b = core.channel(io, e, 1, 0);
  chart(cv, { x: [0.5, 8], y: [0, 0.14], xl: "Energy (GeV)", yl: "P(νμ → νe) at DUNE", yf: pc, series: [{ x: e, y: a, c: "ref", w: 7, dash: [], name: "normal, no NSI", at: 0.62, dy: -18 }, { x: e, y: b, c: "e", w: 2.5, name: "inverted with NSI", at: 0.24, dy: -16 }] });
  $("o-nsi").textContent = `Largest difference: ${pct(a.reduce((m, v, i) => Math.max(m, Math.abs(v - b[i])), 0), 2)}`;
}
function sterileFig(cv) {
  const L = grid(0.1, 1300, 900, true), q = point({ site: EXPS.NOvA, ord: "NO", p: bestFit("nufit60", "NO"), res: 0.05, sterile: { th24: a2(0.04), dm41: 1 } }), y = (z) => { const o = core.oscillogram(z, [2], L, 1, 1); return Float64Array.from(o); };
  chart(cv, { x: [0.1, 1300], y: [0, 1.04], logx: true, xl: "Distance (km)", yl: "Muon survival at 2 GeV", yf: pc, series: [{ x: L, y: y({ ...q, sterile: null }), c: "ref", w: 2, name: "three flavors", at: 0.72, dy: -16 }, { x: L, y: y(q), c: "mu", name: "with a sterile", at: 0.5, dy: 26 }], vl: [{ x: 1, name: "near detector" }, { x: 810, name: "NOvA" }] });
}

// ---- text ----
// [id, title, formula(level), words by level, citation, figure, controls]
const STEPS = [
  ["mixing", "Flavors are blends of masses", () => tex("|\\nu_\\alpha\\rangle = \\sum_i U_{\\alpha i}^\\ast |\\nu_i\\rangle"), [
    "The neutrino you make has a flavor: electron, muon or tau. The neutrino that travels has a mass: 1, 2 or 3. They are not the same thing. Each mass state is a mixture of all three flavors, shown by the colored bars.",
    "U is a rotation between two sets of axes, set by three angles and one phase δ<sub>CP</sub>. Each bar shows |U<sub>αi</sub>|², the chance that mass state i is found with flavor α.",
    "The PMNS matrix has three angles and one Dirac phase. Majorana phases drop out of oscillation. Changing δ<sub>CP</sub> only moves ν<sub>μ</sub> and ν<sub>τ</sub> content between ν₁ and ν₂.",
  ], "PDG 14.33–14.34. Values from NuFIT 6.0.", masses, (h, go) => { slider(h, { id: "f-d1", label: "δ<sub>CP</sub>", min: 0, max: 360, step: 1, get: () => F.d1, set: (v) => { F.d1 = v; }, fmt: deg }, go); select(h, { id: "f-o1", label: "Mass ordering", options: [["NO", "Normal"], ["IO", "Inverted"]], get: () => F.o1, set: (v) => { F.o1 = v; } }, go); }],
  ["phases", "Each mass keeps its own time", () => tex("|\\nu(L)\\rangle = \\sum_i U_{\\alpha i}^\\ast \\, e^{-i m_i^2 L / 2E} |\\nu_i\\rangle") + tex("P(\\nu_\\alpha\\to\\nu_\\beta) = |\\langle\\nu_\\beta|\\nu(L)\\rangle|^2"), [
    "Heavier waves turn a little differently from lighter ones. For each flavor, lay the three small arrows end to end. The colored arrow is where you finish. A longer arrow means a better chance of that flavor.",
    "Three amplitudes add for every final flavor. At L/E = 0 they line up perfectly for ν<sub>μ</sub> and cancel for the others. As the phases slip, the cancellation fails.",
    "Only phase differences matter, so oscillation measures Δm², never the absolute mass. The colored arrow is ⟨ν<sub>β</sub>|ν(L)⟩ for an initial ν<sub>μ</sub> in vacuum.",
  ], "PDG 14.36–14.39.", phasors, (h, go) => slider(h, { id: "f-le", label: "Distance ÷ energy", min: 0, max: 2000, step: 5, get: () => F.le, set: (v) => { F.le = v; }, fmt: (v) => `${v} km/GeV` }, go)],
  ["two", "The two-flavor formula", () => tex("P = \\sin^2 2\\theta \\, \\sin^2(1.267 \\, \\Delta m^2 \\frac{L}{E})"), [
    "With only two flavors the arrows reduce to one wave. The mixing sets how tall it is. The mass difference sets how quickly it repeats.",
    "The amplitude is sin²2θ. The first maximum is where 1.267 Δm² L/E = π/2. Longer baselines or lower energies reach smaller Δm².",
    "1.267 converts eV²·km/GeV into Δm²L/4E. An experiment sits at its chosen maximum by picking L/E, which is why T2K at 295 km runs at 0.6 GeV and NOvA at 810 km near 2 GeV.",
  ], "PDG 14.40 and 14.43.", plain2, (h, go) => { slider(h, { id: "f-s3", label: "sin²2θ", min: 0, max: 1, step: 0.01, get: () => F.s3, set: (v) => { F.s3 = v; }, fmt: (v) => v.toFixed(2) }, go); slider(h, { id: "f-d3", label: "Δm² (10⁻³ eV²)", min: 0.5, max: 8, step: 0.05, get: () => F.d3, set: (v) => { F.d3 = v; }, fmt: (v) => v.toFixed(2) }, go); }],
  ["three", "Three flavors: two rhythms at once", () => tex("P_{\\alpha\\beta} = \\delta_{\\alpha\\beta} - 4 \\sum_{i>j} \\Re(W_{ij}) \\sin^2\\Delta_{ij}") + tex("\\quad + 2 \\sum_{i>j} \\Im(W_{ij}) \\sin 2\\Delta_{ij}") + (S.lv > 1 ? tex("W_{ij} = U_{\\alpha i}^\\ast U_{\\beta i} U_{\\alpha j} U_{\\beta j}^\\ast, \\quad \\Delta_{ij} = \\frac{\\Delta m_{ij}^2 L}{4E}") : ""), [
    "Three masses give two gaps, a small one and one about 34 times bigger. So there is a slow wave and a fast wave, and what you see is both added together.",
    "Every pair of mass states contributes a wave. Two of the three pairs have nearly the same Δm², so they beat together as one fast oscillation on top of a slow one.",
    "The real part conserves CP. The imaginary part changes sign for antineutrinos and vanishes for α = β, so disappearance cannot show CP violation.",
  ], "PDG 14.39–14.40.", pairs, (h, go) => select(h, { id: "f-ch4", label: "Channel", options: [["11", "νμ → νμ"], ["10", "νμ → νe"], ["12", "νμ → ντ"], ["00", "νe → νe"]], get: () => F.ch4, set: (v) => { F.ch4 = v; } }, go)],
  ["cp", "Matter against antimatter", () => tex("P(\\nu_\\mu\\to\\nu_e) - P(\\bar{\\nu}_\\mu\\to\\bar{\\nu}_e) = -16 \\, J \\, \\sin\\Delta_{21} \\sin\\Delta_{31} \\sin\\Delta_{32}") + (S.lv > 1 ? tex("J = c_{12} s_{12} c_{23} s_{23} c_{13}^2 s_{13} \\sin\\delta") : ""), [
    "If δ is anything except 0° or 180°, neutrinos and antineutrinos change flavor at different rates, even in empty space. That could be a clue to why the universe is made of matter.",
    "All the CP violation sits in one number, J. It needs every angle to be nonzero, which is why measuring θ₁₃ in 2012 mattered so much.",
    "J is rephasing invariant, and J<sub>max</sub> = 0.0333 ± 0.0007 in PDG 2026. The quark sector's value is about a thousand times smaller.",
  ], "PDG 14.84. Checked to 10⁻¹² in the test suite.", cp, (h, go) => { slider(h, { id: "f-d5", label: "δ<sub>CP</sub>", min: 0, max: 360, step: 1, get: () => F.d5, set: (v) => { F.d5 = v; }, fmt: deg }, go); out(h, "o-cp"); }],
  ["matter", "Rock is not empty", () => tex("H = \\frac{1}{2E} U \\matrix{0&0&0;0&\\Delta m_{21}^2&0;0&0&\\Delta m_{31}^2} U^\\dagger + \\matrix{V&0&0;0&0&0;0&0&0}") + tex("V = \\sqrt{2} G_F n_e"), [
    "Electron neutrinos feel the electrons in rock; the other two hardly do. That slows them slightly and changes the rhythm. The effect is opposite for the two mass orderings, and that is how DUNE will tell them apart.",
    "Coherent forward scattering on electrons adds a potential V for ν<sub>e</sub> only, and −V for antineutrinos. Set the density to zero and the two orderings nearly coincide.",
    "In the crust the θ₁₃ resonance is near 11 GeV, above every accelerator beam, but A = 2EV/Δm²₃₁ is already about 0.2 at DUNE. The sign of A follows the ordering and swaps for ν̄.",
  ], "PDG 14.53–14.63.", matter, (h, go) => { slider(h, { id: "f-rho", label: "Density", min: 0, max: 6, step: 0.05, get: () => F.rho, set: (v) => { F.rho = v; }, fmt: (v) => `${v.toFixed(2)} g/cm³` }, go); slider(h, { id: "f-d6", label: "δ<sub>CP</sub>", min: 0, max: 360, step: 1, get: () => F.d6, set: (v) => { F.d6 = v; }, fmt: deg }, go); }],
  ["appearance", "The formula behind NOvA, T2K and DUNE", () => tex("P(\\nu_\\mu\\to\\nu_e) \\approx \\t{atm}{4 s_{13}^2 s_{23}^2 \\frac{\\sin^2[(1-A)\\Delta]}{(1-A)^2}}") + tex("\\quad + \\t{sol}{\\alpha^2 \\sin^2 2\\theta_{12} c_{23}^2 \\frac{\\sin^2(A\\Delta)}{A^2}}") + tex("\\quad + \\t{int}{8 \\alpha J_{max} \\cos(\\Delta \\pm \\delta) \\frac{\\sin(A\\Delta)}{A} \\frac{\\sin[(1-A)\\Delta]}{1-A}}"), [
    "Physicists use this shortcut to plan experiments. It has three pieces: a big one, a tiny one, and one that mixes them. Only the mixed piece knows about δ. Tap a piece to switch it off.",
    "Three terms: atmospheric, solar, and their interference. δ<sub>CP</sub> appears only in the interference. The thick gray line is the exact answer. Tap a term to remove it.",
    "Expansion in α = Δm²₂₁/Δm²₃₁ and s₁₃, with Δ = Δm²₃₁L/4E and A = 2EV/Δm²₃₁. The upper sign is for neutrinos, and A flips for antineutrinos. It degrades at low energy, where αΔ is no longer small.",
  ], "PDG 14.77.", appearance, (h, go) => { select(h, { id: "f-x7", label: "Experiment", options: [["T2K", "T2K"], ["NOvA", "NOvA"], ["DUNE", "DUNE"]], get: () => F.exp7, set: (v) => { F.exp7 = v; } }, go); select(h, { id: "f-o7", label: "Mass ordering", options: [["NO", "Normal"], ["IO", "Inverted"]], get: () => F.o7, set: (v) => { F.o7 = v; } }, go); slider(h, { id: "f-d7", label: "δ<sub>CP</sub>", min: 0, max: 360, step: 1, get: () => F.d7, set: (v) => { F.d7 = v; }, fmt: deg }, go);
    for (const [k, n, c] of [["atm", "Atmospheric", "mu"], ["sol", "Solar", "e"], ["int", "Interference", "tau"]]) check(h, { id: "f-t-" + k, label: `<i class="sw" style="border-color:var(--${c});border-top-style:${{ mu: "solid", e: "dashed", tau: "dotted" }[c]}"></i>${n}`, get: () => !F.off[k], set: (v) => { F.off[k] = !v; } }, go); out(h, "o-app"); }],
  ["ordering", "How reactors join in", () => tex("P(\\bar{\\nu}_e\\to\\bar{\\nu}_e) \\approx 1 - c_{13}^4 \\sin^2 2\\theta_{12} \\sin^2\\Delta_{21} - \\sin^2 2\\theta_{13} \\sin^2\\Delta_{ee}") + (S.lv > 2 ? tex("\\Delta m_{ee}^2 = c_{12}^2 \\Delta m_{31}^2 + s_{12}^2 \\Delta m_{32}^2") + tex("\\Delta m_{\\mu\\mu}^2 \\approx s_{12}^2 \\Delta m_{31}^2 + c_{12}^2 \\Delta m_{32}^2") + tex("\\quad + \\cos\\delta \\, s_{13} \\sin 2\\theta_{12} \\tan\\theta_{23} \\, \\Delta m_{21}^2") : ""), [
    "A reactor makes electron antineutrinos. JUNO, 52.5 km away, sees a slow dip with fast ripples riding on it. In the two orderings the ripples slide past each other very slightly.",
    "Reactors and accelerators each measure a slightly different average of Δm²₃₁ and Δm²₃₂. The two agree on one true splitting only if you assume the correct ordering.",
    "Muon disappearance measures Δm²<sub>μμ</sub>, reactors Δm²<sub>ee</sub>. Their difference is ±cos2θ₁₂ Δm²₂₁ plus a δ term, about 1 to 2%, so percent-level measurements of each fix the ordering. That logic assumes exactly three flavors with standard interactions.",
  ], "PDG 14.75–14.81; arXiv:1910.12900.", ordering, null],
  ["nsi-step", "What if there is another force?", () => tex("V \\matrix{1&0&0;0&0&0;0&0&0} \\to V \\matrix{1+\\epsilon_{ee}&\\epsilon_{e\\mu}&\\epsilon_{e\\tau};\\epsilon_{e\\mu}^\\ast&\\epsilon_{\\mu\\mu}&\\epsilon_{\\mu\\tau};\\epsilon_{e\\tau}^\\ast&\\epsilon_{\\mu\\tau}^\\ast&\\epsilon_{\\tau\\tau}}"), [
    "Suppose neutrinos also feel a force we have not found. It could disguise one mass ordering as the other. Move the slider to −2 and watch two different worlds become identical.",
    "Every ε is the strength of a new interaction relative to the weak force. With ε<sub>ee</sub> = −2 the matter potential changes sign, and inverted ordering mimics normal exactly.",
    "The generalized mass ordering degeneracy: Δm²₃₁ → −Δm²₃₂, θ₁₂ → π/2 − θ₁₂, δ → π − δ, ε<sub>ee</sub> → −ε<sub>ee</sub> − 2. No oscillation experiment in matter of fixed composition can break it. Scattering data can.",
  ], "arXiv:1604.05772 and arXiv:2403.07266.", nsiFig, (h, go) => { slider(h, { id: "f-ee", label: "ε<sub>ee</sub>, inverted ordering", min: -3, max: 1, step: 0.05, get: () => F.ee, set: (v) => { F.ee = v; }, fmt: (v) => v.toFixed(2) }, go); out(h, "o-nsi"); link(h, "#nsi", "Explore new interactions"); }],
  ["sterile-step", "What if there is a fourth neutrino?", () => tex("P(\\nu_\\mu\\to\\nu_\\mu) \\approx 1 - 4|U_{\\mu 4}|^2 (1 - |U_{\\mu 4}|^2) \\sin^2\\frac{\\Delta m_{41}^2 L}{4E}") + (S.lv > 2 ? tex("|U_{\\mu 4}|^2 = \\cos^2\\theta_{14} \\sin^2\\theta_{24}") : ""), [
    "A fourth neutrino with a bigger mass would add a very fast wave. Muon neutrinos would already be missing in a detector one kilometer from the source.",
    "Close to the source only Δm²₄₁ matters. Far away its oscillation is too fast to resolve and leaves an overall deficit.",
    "The short-baseline limit. At the far detector the fast phase averages out, and the sterile state's missing neutral-current potential distorts what is left.",
  ], "Short-baseline limit of 3+1, Δm²₄₁ = 1 eV² and sin²θ₂₄ = 0.04 here.", sterileFig, (h) => link(h, "#sterile", "Explore sterile neutrinos")],
];
function out(h, id) { const p = document.createElement("p"); p.id = id; p.style.cssText = "margin:0;font-weight:600;grid-column:1/-1"; h.append(p); }
function link(h, href, t) { const a = document.createElement("a"); a.href = href; a.textContent = t; a.style.fontWeight = 640; h.append(a); }

let lastLv = 0;
function draw() {
  if (lastLv !== S.lv) {
    lastLv = S.lv;
    for (const [id, , eq, words] of STEPS) { $("eq-" + id).innerHTML = eq(); $("w-" + id).innerHTML = byLevel(words); }
  }
  for (const s of STEPS) s[5]($("c-" + s[0]));
}
export default {
  draw,
  init() {
    $("f-steps").innerHTML = STEPS.map(([id, t]) => `<a href="#f-${id}">${t}</a>`).join("");
    $("f-body").innerHTML = STEPS.map(([id, t, , , cite]) => `<article class="step" id="f-${id}"><div><h2>${t}</h2><div class="eq" id="eq-${id}"></div><p id="w-${id}"></p><p class="cite">${cite}</p></div><div><canvas id="c-${id}" role="img" aria-label="${t}, interactive figure"></canvas><div class="side" id="k-${id}"></div></div></article>`).join("");
    for (const s of STEPS) s[6]?.($("k-" + s[0]), () => s[5]($("c-" + s[0])));
    $("f-body").addEventListener("click", (e) => { const t = e.target.closest?.(".term"); if (t) { F.off[t.dataset.term] = !F.off[t.dataset.term]; syncAll(); appearance($("c-appearance")); } });
  },
};
