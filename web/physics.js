/**
 * Pure-JavaScript neutrino oscillation engines for the nuosclab lightweight web PoC.
 *
 * Mirrors:
 *   - nuosclab/physics.py  (PDG-2024 constants via OscLib/Constants.h, closed-form
 *                           3x3 Hermitian eigenvalues + Sylvester propagator)
 *   - nuosclab/nufast.py   (vendored port of NuFast_LBL.cpp by Peter B. Denton and
 *                           Stephen J. Parke, arXiv:2405.02400, MIT License; see
 *                           ../THIRD_PARTY_LICENSES.md)
 *   - nuosclab/presets.py  (NOvA, DUNE, T2K geometry presets)
 *   - nuosclab/themes.py   (light, dracula, paper, high_contrast)
 *
 * Index convention matches nuosclab: P[n][beta * 3 + alpha] = P(nu_alpha -> nu_beta).
 * Zero external dependencies; works identically in browsers and Node.js.
 */

// ── Physical constants (matching nuosclab/physics.py exactly) ────────────────
const GEV_TO_EV = 1e9;
const KM_TO_M = 1e3;
const G_F = 1.1663788e-5; // GeV^-2
const N_A = 6.02214076e23; // mol^-1
const C_LIGHT = 299792458.0; // m/s
const HBAR = 6.582119569e-25; // GeV·s
const HBAR_C_EV_M = C_LIGHT * HBAR * GEV_TO_EV;
const HBAR_C_EV_CM = HBAR_C_EV_M * 100.0;
const Y_E = 0.5;
const KMATTER =
  Math.SQRT2 * (G_F / (GEV_TO_EV * GEV_TO_EV)) * N_A * Math.pow(HBAR_C_EV_CM, 3);

// Upstream NuFast constants (kept bit-identical to nuosclab/nufast.py)
const EVSQKM_TO_GEV_OVER4 = (1e-9 / 1.97327e-7) * 1e3 / 4.0;
const YERHOE2A = 1.52588e-4;

export const DEFAULT_PMNS = Object.freeze({
  th12: (33.44 * Math.PI) / 180.0,
  th13: (8.57 * Math.PI) / 180.0,
  th23: (49.2 * Math.PI) / 180.0,
  dm21: 7.42e-5,
  dm31: 2.515e-3,
  delta_cp: -1.601,
});

export const DEFAULT_NSI = Object.freeze({
  eps_emu: 0.0,
  eps_etau: 0.0,
  eps_mutau: 0.0,
  delta_emu: 0.0,
  delta_etau: 0.0,
  delta_mutau: 0.0,
});

export const PRESETS = Object.freeze({
  NOvA: Object.freeze({
    name: "NOvA",
    L_km: 810,
    rho_gcc: 2.79,
    E_range: [0.3, 5.0],
    E_peak: 1.9,
    subtitle: "Off-axis long-baseline",
  }),
  DUNE: Object.freeze({
    name: "DUNE",
    L_km: 1300,
    rho_gcc: 2.848,
    E_range: [0.3, 10.0],
    E_peak: 2.5,
    subtitle: "Deep underground neutrinos",
  }),
  T2K: Object.freeze({
    name: "T2K",
    L_km: 295,
    rho_gcc: 2.6,
    E_range: [0.1, 2.0],
    E_peak: 0.6,
    subtitle: "Tokai to Kamioka",
  }),
});

export const STORIES = Object.freeze([
  {
    id: "pdg",
    label: "PDG Default",
    experiment: "NOvA",
    ordering: "NO",
    antineutrino: false,
    sin2_th23: 0.573,
    abs_dm32: 2.44,
    delta_cp: -1.601,
    nsi: { ...DEFAULT_NSI },
  },
  {
    id: "dune_matter",
    label: "DUNE Matter Peak",
    experiment: "DUNE",
    ordering: "NO",
    antineutrino: false,
    sin2_th23: 0.573,
    abs_dm32: 2.44,
    delta_cp: -Math.PI / 2,
    nsi: { ...DEFAULT_NSI },
  },
  {
    id: "nova_island",
    label: "NOvA NSI Island",
    experiment: "NOvA",
    ordering: "NO",
    antineutrino: false,
    sin2_th23: 0.57,
    abs_dm32: 2.41,
    delta_cp: 0.96 * Math.PI,
    nsi: {
      eps_emu: 0.0,
      eps_etau: 1.6,
      eps_mutau: 0.0,
      delta_emu: 0.0,
      delta_etau: 1.5 * Math.PI - 0.96 * Math.PI,
      delta_mutau: 0.0,
    },
  },
  {
    id: "t2k_cp",
    label: "T2K Max CPV",
    experiment: "T2K",
    ordering: "NO",
    antineutrino: false,
    sin2_th23: 0.55,
    abs_dm32: 2.44,
    delta_cp: -Math.PI / 2,
    nsi: { ...DEFAULT_NSI },
  },
]);

export const THEMES = Object.freeze({
  light: {
    name: "light",
    displayName: "Light",
    pageBg: "#f7f9fc",
    panelBg: "#ffffff",
    plotBg: "#ffffff",
    border: "#d9dee8",
    text: "#1f2937",
    muted: "#52606d",
    grid: "#d9e2ec",
    axis: "#486581",
    reference: "#6b7280",
    nominal: "#9ca3af",
    peak: "#64748b",
    liveNu: "#d55e00",
    liveNubar: "#0072b2",
    experiments: { NOvA: "#183a67", DUNE: "#d55e00", T2K: "#009e73" },
    isDark: false,
  },
  dracula: {
    name: "dracula",
    displayName: "Dracula",
    pageBg: "#21222c",
    panelBg: "#282a36",
    plotBg: "#282a36",
    border: "#44475a",
    text: "#f8f8f2",
    muted: "#b6bdd6",
    grid: "#44475a",
    axis: "#9aa5ce",
    reference: "#a9b1d6",
    nominal: "#6272a4",
    peak: "#bd93f9",
    liveNu: "#ffb86c",
    liveNubar: "#8be9fd",
    experiments: { NOvA: "#8be9fd", DUNE: "#ffb86c", T2K: "#50fa7b" },
    isDark: true,
  },
  paper: {
    name: "paper",
    displayName: "Paper",
    pageBg: "#ffffff",
    panelBg: "#ffffff",
    plotBg: "#ffffff",
    border: "#cbd5e1",
    text: "#111827",
    muted: "#374151",
    grid: "#e5e7eb",
    axis: "#111827",
    reference: "#4b5563",
    nominal: "#6b7280",
    peak: "#374151",
    liveNu: "#000000",
    liveNubar: "#0072b2",
    experiments: { NOvA: "#1e3a8a", DUNE: "#b45309", T2K: "#047857" },
    isDark: false,
  },
  high_contrast: {
    name: "high_contrast",
    displayName: "High contrast",
    pageBg: "#000000",
    panelBg: "#0a0a0a",
    plotBg: "#000000",
    border: "#ffffff",
    text: "#ffffff",
    muted: "#e5e7eb",
    grid: "#4b5563",
    axis: "#ffffff",
    reference: "#e5e7eb",
    nominal: "#9ca3af",
    peak: "#facc15",
    liveNu: "#ffdd00",
    liveNubar: "#00e5ff",
    experiments: { NOvA: "#00e5ff", DUNE: "#ffdd00", T2K: "#00ff7f" },
    isDark: true,
  },
});

export function linspace(start, stop, n) {
  const out = new Float64Array(n);
  if (n === 1) {
    out[0] = start;
    return out;
  }
  const step = (stop - start) / (n - 1);
  for (let i = 0; i < n; i++) out[i] = start + i * step;
  return out;
}

/** Build 3x3 PMNS matrix U[row*3 + col] as (re, im) Float64Arrays of length 9. */
function pmnsMatrix(pmns) {
  const s12 = Math.sin(pmns.th12), c12 = Math.cos(pmns.th12);
  const s13 = Math.sin(pmns.th13), c13 = Math.cos(pmns.th13);
  const s23 = Math.sin(pmns.th23), c23 = Math.cos(pmns.th23);
  const cd = Math.cos(pmns.delta_cp), sd = Math.sin(pmns.delta_cp);

  const re = new Float64Array(9);
  const im = new Float64Array(9);

  // Row 0 (e)
  re[0] = c12 * c13;
  re[1] = s12 * c13;
  re[2] = s13 * cd; im[2] = -s13 * sd;

  // Row 1 (mu)
  re[3] = -s12 * c23 - c12 * s23 * s13 * cd; im[3] = -c12 * s23 * s13 * sd;
  re[4] = c12 * c23 - s12 * s23 * s13 * cd; im[4] = -s12 * s23 * s13 * sd;
  re[5] = s23 * c13;

  // Row 2 (tau)
  re[6] = s12 * s23 - c12 * c23 * s13 * cd; im[6] = -c12 * c23 * s13 * sd;
  re[7] = -c12 * s23 - s12 * c23 * s13 * cd; im[7] = -s12 * c23 * s13 * sd;
  re[8] = c23 * c13;

  return { re, im };
}

/**
 * Compute P[n][beta*3 + alpha] = P(nu_alpha -> nu_beta) for 3-flavour PMNS +
 * off-diagonal NSI in constant-density matter via closed-form 3x3 Hermitian
 * eigenvalues and Sylvester's formula (no external linear algebra library).
 */
export function oscillationProbabilities(
  energies,
  L_km,
  rho_gcc,
  pmns = DEFAULT_PMNS,
  nsi = DEFAULT_NSI,
  antineutrino = false,
) {
  const n = energies.length;
  const out = new Array(n);
  const U = pmnsMatrix(pmns);
  const Ure = U.re;
  const Uim = U.im;
  const signAnti = antineutrino ? -1.0 : 1.0;

  // Precompute Hermitian basis matrices B_k[a,b] = U_ak * conj(U_bk) (conjugated for antinu)
  const b1Re = new Float64Array(9), b1Im = new Float64Array(9);
  const b2Re = new Float64Array(9), b2Im = new Float64Array(9);
  for (let a = 0; a < 3; a++) {
    for (let b = 0; b < 3; b++) {
      const idx = a * 3 + b;
      const ua1r = Ure[a * 3 + 1], ua1i = signAnti * Uim[a * 3 + 1];
      const ub1r = Ure[b * 3 + 1], ub1i = -signAnti * Uim[b * 3 + 1];
      b1Re[idx] = ua1r * ub1r - ua1i * ub1i;
      b1Im[idx] = ua1r * ub1i + ua1i * ub1r;

      const ua2r = Ure[a * 3 + 2], ua2i = signAnti * Uim[a * 3 + 2];
      const ub2r = Ure[b * 3 + 2], ub2i = -signAnti * Uim[b * 3 + 2];
      b2Re[idx] = ua2r * ub2r - ua2i * ub2i;
      b2Im[idx] = ua2r * ub2i + ua2i * ub2r;
    }
  }

  // Matter + NSI potential V in eV (matching physics.py::_nsi_potential)
  const V0 = KMATTER * (rho_gcc * Y_E);
  const vSign = antineutrino ? -V0 : V0;
  const v00 = vSign;
  const e01r = nsi.eps_emu * Math.cos(nsi.delta_emu);
  const e01i = signAnti * nsi.eps_emu * Math.sin(nsi.delta_emu);
  const e02r = nsi.eps_etau * Math.cos(nsi.delta_etau);
  const e02i = signAnti * nsi.eps_etau * Math.sin(nsi.delta_etau);
  const e12r = nsi.eps_mutau * Math.cos(nsi.delta_mutau);
  const e12i = signAnti * nsi.eps_mutau * Math.sin(nsi.delta_mutau);

  const scale = (L_km * KM_TO_M) / HBAR_C_EV_M;
  const Kr = new Float64Array(9);
  const Ki = new Float64Array(9);
  const K2r = new Float64Array(9);
  const K2i = new Float64Array(9);
  const lam = new Float64Array(3);
  const er = new Float64Array(3);
  const ei = new Float64Array(3);

  for (let idxE = 0; idxE < n; idxE++) {
    const E_eV = energies[idxE] * GEV_TO_EV;
    const d1 = pmns.dm21 / (2.0 * E_eV);
    const d2 = pmns.dm31 / (2.0 * E_eV);

    // K = H * L / hbar_c
    Kr[0] = (d1 * b1Re[0] + d2 * b2Re[0] + v00) * scale;
    Kr[4] = (d1 * b1Re[4] + d2 * b2Re[4]) * scale;
    Kr[8] = (d1 * b1Re[8] + d2 * b2Re[8]) * scale;
    Ki[0] = 0; Ki[4] = 0; Ki[8] = 0;

    Kr[1] = (d1 * b1Re[1] + d2 * b2Re[1] + vSign * e01r) * scale;
    Ki[1] = (d1 * b1Im[1] + d2 * b2Im[1] + vSign * e01i) * scale;
    Kr[3] = Kr[1]; Ki[3] = -Ki[1];

    Kr[2] = (d1 * b1Re[2] + d2 * b2Re[2] + vSign * e02r) * scale;
    Ki[2] = (d1 * b1Im[2] + d2 * b2Im[2] + vSign * e02i) * scale;
    Kr[6] = Kr[2]; Ki[6] = -Ki[2];

    Kr[5] = (d1 * b1Re[5] + d2 * b2Re[5] + vSign * e12r) * scale;
    Ki[5] = (d1 * b1Im[5] + d2 * b2Im[5] + vSign * e12i) * scale;
    Kr[7] = Kr[5]; Ki[7] = -Ki[5];

    // Make K traceless
    const tr = (Kr[0] + Kr[4] + Kr[8]) / 3.0;
    Kr[0] -= tr; Kr[4] -= tr; Kr[8] -= tr;

    const a = Kr[0], b = Kr[4], c = Kr[8];
    const x01r = Kr[1], x01i = Ki[1];
    const x02r = Kr[2], x02i = Ki[2];
    const x12r = Kr[5], x12i = Ki[5];
    const n01 = x01r * x01r + x01i * x01i;
    const n02 = x02r * x02r + x02i * x02i;
    const n12 = x12r * x12r + x12i * x12i;

    const p = Math.sqrt((a * a + b * b + c * c + 2.0 * (n01 + n02 + n12)) / 6.0);
    const P = new Float64Array(9);

    if (p === 0.0 || L_km === 0.0) {
      P[0] = 1.0; P[4] = 1.0; P[8] = 1.0;
      out[idxE] = P;
      continue;
    }

    // Re(x01 * x12 * conj(x02))
    const prodRe = x01r * x12r - x01i * x12i;
    const prodIm = x01r * x12i + x01i * x12r;
    const tripleRe = prodRe * x02r + prodIm * x02i;
    const det = a * b * c + 2.0 * tripleRe - a * n12 - b * n02 - c * n01;
    let arg = det / (2.0 * p * p * p);
    if (arg > 1.0) arg = 1.0;
    else if (arg < -1.0) arg = -1.0;
    const t = Math.acos(arg) / 3.0;

    for (let k = 0; k < 3; k++) {
      lam[k] = 2.0 * p * Math.cos(t + (2.0 * Math.PI * k) / 3.0);
      er[k] = Math.cos(lam[k]);
      ei[k] = -Math.sin(lam[k]);
    }

    // K^2
    for (let r = 0; r < 3; r++) {
      for (let col = 0; col < 3; col++) {
        let sr = 0.0, si = 0.0;
        for (let m = 0; m < 3; m++) {
          const ar = Kr[r * 3 + m], ai = Ki[r * 3 + m];
          const br = Kr[m * 3 + col], bi = Ki[m * 3 + col];
          sr += ar * br - ai * bi;
          si += ar * bi + ai * br;
        }
        K2r[r * 3 + col] = sr;
        K2i[r * 3 + col] = si;
      }
    }

    // Sylvester weights for each matrix element: U = sum_i e^{-i lam_i} (K^2 - (lj+lk) K + lj*lk I) / ((li-lj)(li-lk))
    const w0Re = new Float64Array(3), w0Im = new Float64Array(3);
    let c0r = 0, c0i = 0, c1r = 0, c1i = 0, c2r = 0, c2i = 0;
    for (let i = 0; i < 3; i++) {
      const j = (i + 1) % 3;
      const k = (i + 2) % 3;
      const den = (lam[i] - lam[j]) * (lam[i] - lam[k]);
      if (Math.abs(den) < 1e-30) {
        // Fallback for exact eigenvalue degeneracy (rare): identity limit
        w0Re[i] = 0; w0Im[i] = 0;
        continue;
      }
      const fRe = er[i] / den;
      const fIm = ei[i] / den;
      const ljlk = lam[j] * lam[k];
      const lsum = -(lam[j] + lam[k]);
      c0r += fRe * ljlk; c0i += fIm * ljlk;
      c1r += fRe * lsum; c1i += fIm * lsum;
      c2r += fRe; c2i += fIm;
    }

    for (let r = 0; r < 3; r++) {
      for (let col = 0; col < 3; col++) {
        const idx = r * 3 + col;
        let ar = c2r * K2r[idx] - c2i * K2i[idx] + (c1r * Kr[idx] - c1i * Ki[idx]);
        let ai = c2r * K2i[idx] + c2i * K2r[idx] + (c1r * Ki[idx] + c1i * Kr[idx]);
        if (r === col) {
          ar += c0r;
          ai += c0i;
        }
        P[idx] = ar * ar + ai * ai;
      }
    }
    out[idxE] = P;
  }

  return out;
}

/**
 * Pure-JS port of nuosclab/nufast.py (standard PMNS, constant matter, no NSI).
 * Returns P[n][beta*3 + alpha] matching oscillationProbabilities().
 */
export function nufastProbabilities(
  energies,
  L_km,
  rho_gcc,
  pmns = DEFAULT_PMNS,
  antineutrino = false,
  nNewton = 1,
) {
  const s12sq = Math.sin(pmns.th12) ** 2;
  const s13sq = Math.sin(pmns.th13) ** 2;
  const s23sq = Math.sin(pmns.th23) ** 2;
  const c13sq = 1 - s13sq;
  const rhoYe = rho_gcc * Y_E;

  const ue2sq = c13sq * s12sq;
  const ue3sq = s13sq;
  const um3sq = c13sq * s23sq;
  const ut2sq = s13sq * s12sq * s23sq;
  let um2sq = (1 - s12sq) * (1 - s23sq);

  const jrr = Math.sqrt(um2sq * ut2sq);
  um2sq = um2sq + ut2sq - 2 * jrr * Math.cos(pmns.delta_cp);
  const jmatterVac = 8 * jrr * c13sq * Math.sin(pmns.delta_cp);
  const dmsqee = pmns.dm31 - s12sq * pmns.dm21;

  const aVac = pmns.dm21 + pmns.dm31;
  const see = aVac - pmns.dm21 * ue2sq - pmns.dm31 * ue3sq;
  const tmmVac = pmns.dm21 * pmns.dm31;
  const tee = tmmVac * (1 - ue3sq - ue2sq);

  const out = new Array(energies.length);
  for (let i = 0; i < energies.length; i++) {
    const eSigned = antineutrino ? -energies[i] : energies[i];
    const amatter = rhoYe * eSigned * YERHOE2A;
    const bigC = amatter * tee;
    const bigA = aVac + amatter;
    const bigB = tmmVac + amatter * see;

    let lambda3;
    if (nNewton < 0) {
      const rootAsqB = Math.sqrt(bigA * bigA - 3 * bigB);
      let ss0 = Math.acos(
        (bigA ** 3 - 4.5 * bigA * bigB + 13.5 * bigC) / rootAsqB ** 3,
      );
      if (pmns.dm31 < 0) ss0 += 2 * Math.PI;
      lambda3 = (bigA + 2 * rootAsqB * Math.cos(ss0 / 3)) / 3;
    } else {
      const xmat = amatter / dmsqee;
      const tmp0 = 1 - xmat;
      lambda3 =
        pmns.dm31 +
        0.5 * dmsqee * (xmat - 1 + Math.sqrt(tmp0 * tmp0 + 4 * s13sq * xmat));
      for (let it = 0; it < nNewton; it++) {
        lambda3 =
          (lambda3 * lambda3 * (lambda3 + lambda3 - bigA) + bigC) /
          (lambda3 * (2 * (lambda3 - bigA) + lambda3) + bigB);
      }
    }

    const tmp = bigA - lambda3;
    const dlambda21 = Math.sqrt(tmp * tmp - (4 * bigC) / lambda3);
    const lambda2 = 0.5 * (bigA - lambda3 + dlambda21);
    const dlambda32 = lambda3 - lambda2;
    const dlambda31 = dlambda32 + dlambda21;

    const piDlambdaInv = 1 / (dlambda31 * dlambda32 * dlambda21);
    const xp3 = piDlambdaInv * dlambda21;
    const xp2 = -piDlambdaInv * dlambda31;

    const ue3sqM = (lambda3 * (lambda3 - see) + tee) * xp3;
    const ue2sqM = (lambda2 * (lambda2 - see) + tee) * xp2;
    const smm = bigA - pmns.dm21 * um2sq - pmns.dm31 * um3sq;
    const tmm = tmmVac * (1 - um3sq - um2sq) + amatter * (see + smm - bigA);
    const um3sqM = (lambda3 * (lambda3 - smm) + tmm) * xp3;
    const um2sqM = (lambda2 * (lambda2 - smm) + tmm) * xp2;
    const jmatter =
      jmatterVac * pmns.dm21 * pmns.dm31 * (pmns.dm31 - pmns.dm21) * piDlambdaInv;

    const ue1sqM = 1 - ue3sqM - ue2sqM;
    const um1sqM = 1 - um3sqM - um2sqM;
    const ut3sqM = 1 - um3sqM - ue3sqM;
    const ut2sqM = 1 - um2sqM - ue2sqM;
    const ut1sqM = 1 - um1sqM - ue1sqM;

    const lover4e = (EVSQKM_TO_GEV_OVER4 * L_km) / eSigned;
    const d21 = dlambda21 * lover4e;
    const d32 = dlambda32 * lover4e;
    const sinD21 = Math.sin(d21);
    const sinD31 = Math.sin(d32 + d21);
    const sinD32 = Math.sin(d32);
    const tripleSin = sinD21 * sinD31 * sinD32;
    const s2_21 = 2 * sinD21 * sinD21;
    const s2_31 = 2 * sinD31 * sinD31;
    const s2_32 = 2 * sinD32 * sinD32;

    const pmeTc =
      (ut3sqM - um2sqM * ue1sqM - um1sqM * ue2sqM) * s2_21 +
      (ut2sqM - um3sqM * ue1sqM - um1sqM * ue3sqM) * s2_31 +
      (ut1sqM - um3sqM * ue2sqM - um2sqM * ue3sqM) * s2_32;
    const pmeTv = -jmatter * tripleSin;

    const pmm =
      1 -
      2 *
        (um2sqM * um1sqM * s2_21 +
          um3sqM * um1sqM * s2_31 +
          um3sqM * um2sqM * s2_32);
    const pee =
      1 -
      2 *
        (ue2sqM * ue1sqM * s2_21 +
          ue3sqM * ue1sqM * s2_31 +
          ue3sqM * ue2sqM * s2_32);

    // Transpose from NuFast (alpha, beta) to nuosclab (beta, alpha)
    const p01 = pmeTc - pmeTv; // nu_e -> nu_mu
    const p10 = pmeTc + pmeTv; // nu_mu -> nu_e
    const p02 = 1 - pee - p01;
    const p12 = 1 - p10 - pmm;
    const p20 = 1 - pee - p10;
    const p21 = 1 - p01 - pmm;
    const p22 = 1 - p02 - p12;

    const P = new Float64Array(9);
    // Row 0 (dst=e)
    P[0] = pee; P[1] = p10; P[2] = p20;
    // Row 1 (dst=mu)
    P[3] = p01; P[4] = pmm; P[5] = p21;
    // Row 2 (dst=tau)
    P[6] = p02; P[7] = p12; P[8] = p22;
    out[i] = P;
  }
  return out;
}

export function computeCurves({
  experiment = "NOvA",
  engine = "js_exact",
  pmns = DEFAULT_PMNS,
  nsi = DEFAULT_NSI,
  antineutrino = false,
  nPoints = 250,
} = {}) {
  const preset = PRESETS[experiment];
  const energies = linspace(preset.E_range[0], preset.E_range[1], nPoints);
  const useNufast = engine === "nufast";
  const activeNsi = useNufast ? DEFAULT_NSI : nsi;

  const evalFn = useNufast
    ? (e, L, rho, p, _nsi, anti) => nufastProbabilities(e, L, rho, p, anti)
    : oscillationProbabilities;

  const live = evalFn(energies, preset.L_km, preset.rho_gcc, pmns, activeNsi, antineutrino);
  const standard = evalFn(energies, preset.L_km, preset.rho_gcc, pmns, DEFAULT_NSI, antineutrino);
  const nominal = evalFn(energies, preset.L_km, preset.rho_gcc, DEFAULT_PMNS, DEFAULT_NSI, antineutrino);

  return { preset, energies, live, standard, nominal, antineutrino, engine, pmns, nsi: activeNsi };
}

/** Bi-probability ellipse P(nu_mu -> nu_e) vs P(nubar_mu -> nubar_e) at E_peak. */
export function computeBiprobability({
  experiment = "NOvA",
  pmns = DEFAULT_PMNS,
  nsi = DEFAULT_NSI,
  nSteps = 96,
} = {}) {
  const preset = PRESETS[experiment];
  const eArr = [preset.E_peak];
  const makeEllipse = (dm31Sign, nsiParams) => {
    const absDm32 = Math.abs(pmns.dm31 - DEFAULT_PMNS.dm21);
    const dm31 = dm31Sign * absDm32 + DEFAULT_PMNS.dm21;
    const nu = new Float64Array(nSteps + 1);
    const nubar = new Float64Array(nSteps + 1);
    for (let i = 0; i <= nSteps; i++) {
      const dcp = -Math.PI + (2 * Math.PI * i) / nSteps;
      const p = { ...pmns, dm31, delta_cp: dcp };
      nu[i] = oscillationProbabilities(eArr, preset.L_km, preset.rho_gcc, p, nsiParams, false)[0][1];
      nubar[i] = oscillationProbabilities(eArr, preset.L_km, preset.rho_gcc, p, nsiParams, true)[0][1];
    }
    return { nu, nubar };
  };

  const hasNsi = nsi.eps_emu !== 0 || nsi.eps_etau !== 0 || nsi.eps_mutau !== 0;
  const activeSign = pmns.dm31 < 0 ? -1 : 1;
  return {
    preset,
    no: makeEllipse(1, DEFAULT_NSI),
    io: makeEllipse(-1, DEFAULT_NSI),
    liveNsi: hasNsi ? makeEllipse(activeSign, nsi) : null,
    current: {
      nu: oscillationProbabilities(eArr, preset.L_km, preset.rho_gcc, pmns, nsi, false)[0][1],
      nubar: oscillationProbabilities(eArr, preset.L_km, preset.rho_gcc, pmns, nsi, true)[0][1],
    },
  };
}

/** Build energy grid + normalised Gaussian weights (mirrors degeneracy.py::_energy_points). */
function energyPoints(energy, sigma, nEnergy = 9) {
  if (sigma <= 0) return { energies: [energy], weights: [1.0] };
  const energies = [];
  const weights = [];
  let sum = 0.0;
  for (let i = 0; i < nEnergy; i++) {
    const offset = sigma * (-2.0 + (4.0 * i) / (nEnergy - 1));
    const e = energy + offset;
    if (e > 0.05) {
      const w = Math.exp(-0.5 * (offset / sigma) ** 2);
      energies.push(e);
      weights.push(w);
      sum += w;
    }
  }
  for (let i = 0; i < weights.length; i++) weights[i] /= sum;
  return { energies, weights };
}

/** Fast P(nu_mu -> nu_e) for a single 3x3 Hermitian H (flattened eV arrays) at fixed L_km. */
function pMueFromH(
  h00, h11, h22,
  h01r, h01i, h02r, h02i, h12r, h12i,
  scale,
) {
  const k00 = h00 * scale;
  const k11 = h11 * scale;
  const k22 = h22 * scale;
  const tr = (k00 + k11 + k22) / 3.0;
  const a = k00 - tr;
  const b = k11 - tr;
  const c = k22 - tr;
  const x01r = h01r * scale, x01i = h01i * scale;
  const x02r = h02r * scale, x02i = h02i * scale;
  const x12r = h12r * scale, x12i = h12i * scale;
  const n01 = x01r * x01r + x01i * x01i;
  const n02 = x02r * x02r + x02i * x02i;
  const n12 = x12r * x12r + x12i * x12i;

  const p = Math.sqrt((a * a + b * b + c * c + 2.0 * (n01 + n02 + n12)) / 6.0);
  if (p === 0.0) return 0.0;

  const prodRe = x01r * x12r - x01i * x12i;
  const prodIm = x01r * x12i + x01i * x12r;
  const det = a * b * c + 2.0 * (prodRe * x02r + prodIm * x02i) - a * n12 - b * n02 - c * n01;
  let arg = det / (2.0 * p * p * p);
  if (arg > 1.0) arg = 1.0;
  else if (arg < -1.0) arg = -1.0;
  const t = Math.acos(arg) / 3.0;

  const l0 = 2.0 * p * Math.cos(t);
  const l1 = 2.0 * p * Math.cos(t + (2.0 * Math.PI) / 3.0);
  const l2 = 2.0 * p * Math.cos(t + (4.0 * Math.PI) / 3.0);

  // [e, mu] element of K^2 = (a + b) * x01 + x02 * conj(x12)
  const k2r = (a + b) * x01r + (x02r * x12r + x02i * x12i);
  const k2i = (a + b) * x01i + (x02i * x12r - x02r * x12i);

  let ar = 0.0, ai = 0.0;
  const ls = [l0, l1, l2];
  for (let i = 0; i < 3; i++) {
    const j = (i + 1) % 3;
    const k = (i + 2) % 3;
    const den = (ls[i] - ls[j]) * (ls[i] - ls[k]);
    if (Math.abs(den) < 1e-30) continue;
    const sumJK = ls[j] + ls[k];
    const numr = k2r - sumJK * x01r;
    const numi = k2i - sumJK * x01i;
    const er = Math.cos(ls[i]) / den;
    const ei = -Math.sin(ls[i]) / den;
    ar += er * numr - ei * numi;
    ai += er * numi + ei * numr;
  }
  return ar * ar + ai * ai;
}

/** Precompute vacuum+SM matter Hamiltonian components for one (energies, pmns, rho, anti). */
function baseHamiltonians(energies, rho_gcc, pmns, antineutrino) {
  const U = pmnsMatrix(pmns);
  const Ure = U.re;
  const Uim = U.im;
  const signAnti = antineutrino ? -1.0 : 1.0;

  const b1Re = new Float64Array(9), b1Im = new Float64Array(9);
  const b2Re = new Float64Array(9), b2Im = new Float64Array(9);
  for (let a = 0; a < 3; a++) {
    for (let b = 0; b < 3; b++) {
      const idx = a * 3 + b;
      const ua1r = Ure[a * 3 + 1], ua1i = signAnti * Uim[a * 3 + 1];
      const ub1r = Ure[b * 3 + 1], ub1i = -signAnti * Uim[b * 3 + 1];
      b1Re[idx] = ua1r * ub1r - ua1i * ub1i;
      b1Im[idx] = ua1r * ub1i + ua1i * ub1r;

      const ua2r = Ure[a * 3 + 2], ua2i = signAnti * Uim[a * 3 + 2];
      const ub2r = Ure[b * 3 + 2], ub2i = -signAnti * Uim[b * 3 + 2];
      b2Re[idx] = ua2r * ub2r - ua2i * ub2i;
      b2Im[idx] = ua2r * ub2i + ua2i * ub2r;
    }
  }

  const vCc = (antineutrino ? -1.0 : 1.0) * KMATTER * (rho_gcc * Y_E);
  const out = new Array(energies.length);
  for (let k = 0; k < energies.length; k++) {
    const E_eV = energies[k] * GEV_TO_EV;
    const d1 = pmns.dm21 / (2.0 * E_eV);
    const d2 = pmns.dm31 / (2.0 * E_eV);
    out[k] = {
      h00: d1 * b1Re[0] + d2 * b2Re[0] + vCc,
      h11: d1 * b1Re[4] + d2 * b2Re[4],
      h22: d1 * b1Re[8] + d2 * b2Re[8],
      h01r: d1 * b1Re[1] + d2 * b2Re[1],
      h01i: d1 * b1Im[1] + d2 * b2Im[1],
      h02r: d1 * b1Re[2] + d2 * b2Re[2],
      h02i: d1 * b1Im[2] + d2 * b2Im[2],
      h12r: d1 * b1Re[5] + d2 * b2Re[5],
      h12i: d1 * b1Im[5] + d2 * b2Im[5],
    };
  }
  return { H0: out, vCc };
}

/**
 * Fixed-delta_CP^NSI e-tau degeneracy map (mirrors nuosclab.compute_etau_degeneracy).
 * deltaNu and deltaNubar are flat Float64Arrays of length nPhase * nEps (row-major).
 */
export function computeEtauDegeneracy({
  experiment = "NOvA",
  energyGev = null,
  pmns = DEFAULT_PMNS,
  deltaCpNsi = 0.0,
  epsMax = 3.0,
  nEps = 80,
  nPhase = 91,
  energySigma = 0.0,
  nEnergy = 9,
} = {}) {
  const preset = PRESETS[experiment];
  const energy = energyGev === null ? preset.E_peak : energyGev;
  const eps = new Float64Array(nEps);
  for (let j = 0; j < nEps; j++) eps[j] = (epsMax * (j + 1)) / nEps;
  const phaseSum = linspace(0.0, 2.0 * Math.PI, nPhase);
  const { energies, weights } = energyPoints(energy, energySigma, nEnergy);
  const scale = (preset.L_km * KM_TO_M) / HBAR_C_EV_M;
  const pmnsNsi = { ...pmns, delta_cp: deltaCpNsi };

  const runBeam = (anti) => {
    const pSiArr = oscillationProbabilities(energies, preset.L_km, preset.rho_gcc, pmns, DEFAULT_NSI, anti);
    let pSi = 0.0;
    for (let k = 0; k < energies.length; k++) pSi += weights[k] * pSiArr[k][1];
    const { H0, vCc } = baseHamiltonians(energies, preset.rho_gcc, pmnsNsi, anti);
    const delta = new Float64Array(nPhase * nEps);
    const sAnti = anti ? -1.0 : 1.0;

    for (let i = 0; i < nPhase; i++) {
      const phi = phaseSum[i] - deltaCpNsi;
      const cphi = Math.cos(phi);
      const sphi = sAnti * Math.sin(phi);
      for (let j = 0; j < nEps; j++) {
        const er = vCc * eps[j] * cphi;
        const ei = vCc * eps[j] * sphi;
        let pAvg = 0.0;
        for (let k = 0; k < energies.length; k++) {
          const h = H0[k];
          pAvg += weights[k] * pMueFromH(
            h.h00, h.h11, h.h22,
            h.h01r, h.h01i, h.h02r + er, h.h02i + ei, h.h12r, h.h12i,
            scale,
          );
        }
        delta[i * nEps + j] = pAvg - pSi;
      }
    }
    return { pSi, delta };
  };

  const nu = runBeam(false);
  const nubar = runBeam(true);
  return {
    preset,
    energyGev: energy,
    eps,
    phaseSum,
    nEps,
    nPhase,
    pSiNu: nu.pSi,
    pSiNubar: nubar.pSi,
    deltaNu: nu.delta,
    deltaNubar: nubar.delta,
    deltaCpSm: pmns.delta_cp,
    deltaCpNsi,
  };
}

/**
 * delta_CP^NSI-profiled mismatch map (mirrors nuosclab.compute_etau_profile).
 * mismatch and bestDeltaCpNsi are flat Float64Arrays of length nPhase * nEps.
 */
export function computeEtauProfile({
  experiment = "NOvA",
  energyGev = null,
  pmns = DEFAULT_PMNS,
  epsMax = 3.0,
  nEps = 60,
  nPhase = 45,
  nDeltaCp = 20,
  energySigma = 0.0,
  nEnergy = 7,
  average = "rate",
} = {}) {
  const preset = PRESETS[experiment];
  const energy = energyGev === null ? preset.E_peak : energyGev;
  const eps = new Float64Array(nEps);
  for (let j = 0; j < nEps; j++) eps[j] = (epsMax * (j + 1)) / nEps;
  const phaseSum = linspace(0.0, 2.0 * Math.PI, nPhase);
  const step = (2.0 * Math.PI) / nDeltaCp;
  const deltaCps = new Float64Array(nDeltaCp);
  for (let d = 0; d < nDeltaCp; d++) deltaCps[d] = -Math.PI + step * d;

  const { energies, weights } = energyPoints(energy, energySigma, nEnergy);
  const nE = energies.length;
  const scale = (preset.L_km * KM_TO_M) / HBAR_C_EV_M;
  const nGrid = nPhase * nEps;
  const chi2 = new Float64Array(nDeltaCp * nGrid);

  for (const anti of [false, true]) {
    const pSiObj = oscillationProbabilities(energies, preset.L_km, preset.rho_gcc, pmns, DEFAULT_NSI, anti);
    const pSi = new Float64Array(nE);
    let rateSi = 0.0;
    for (let k = 0; k < nE; k++) {
      pSi[k] = pSiObj[k][1];
      rateSi += weights[k] * pSi[k];
    }
    const sAnti = anti ? -1.0 : 1.0;

    for (let d = 0; d < nDeltaCp; d++) {
      const dcp = deltaCps[d];
      const { H0, vCc } = baseHamiltonians(energies, preset.rho_gcc, { ...pmns, delta_cp: dcp }, anti);
      const baseOff = d * nGrid;
      for (let i = 0; i < nPhase; i++) {
        const phi = phaseSum[i] - dcp;
        const cphi = Math.cos(phi);
        const sphi = sAnti * Math.sin(phi);
        const rowOff = baseOff + i * nEps;
        for (let j = 0; j < nEps; j++) {
          const er = vCc * eps[j] * cphi;
          const ei = vCc * eps[j] * sphi;
          let term;
          if (average === "rate") {
            let pAvg = 0.0;
            for (let k = 0; k < nE; k++) {
              const h = H0[k];
              pAvg += weights[k] * pMueFromH(
                h.h00, h.h11, h.h22,
                h.h01r, h.h01i, h.h02r + er, h.h02i + ei, h.h12r, h.h12i,
                scale,
              );
            }
            const rel = (pAvg - rateSi) / rateSi;
            term = rel * rel;
          } else {
            let acc = 0.0;
            for (let k = 0; k < nE; k++) {
              const h = H0[k];
              const pk = pMueFromH(
                h.h00, h.h11, h.h22,
                h.h01r, h.h01i, h.h02r + er, h.h02i + ei, h.h12r, h.h12i,
                scale,
              );
              const dp = pk - pSi[k];
              acc += (weights[k] / pSi[k]) * dp * dp;
            }
            term = acc / rateSi;
          }
          chi2[rowOff + j] += 0.5 * term;
        }
      }
    }
  }

  // Parabolic refinement over periodic delta_CP^NSI
  const mismatch = new Float64Array(nGrid);
  const bestDeltaCpNsi = new Float64Array(nGrid);
  for (let idx = 0; idx < nGrid; idx++) {
    let k0 = 0;
    let c0 = chi2[idx];
    for (let d = 1; d < nDeltaCp; d++) {
      const val = chi2[d * nGrid + idx];
      if (val < c0) {
        c0 = val;
        k0 = d;
      }
    }
    const km = (k0 - 1 + nDeltaCp) % nDeltaCp;
    const kp = (k0 + 1) % nDeltaCp;
    const cm = chi2[km * nGrid + idx];
    const cp = chi2[kp * nGrid + idx];
    const curv = cm - 2.0 * c0 + cp;
    let offset = 0.0;
    let cmin = c0;
    if (curv > 0.0) {
      offset = (0.5 * (cm - cp)) / curv;
      cmin = c0 - 0.25 * (cm - cp) * offset;
    }
    mismatch[idx] = Math.sqrt(Math.max(0.0, cmin));
    let best = deltaCps[k0] + offset * step;
    best = ((((best + Math.PI) % (2.0 * Math.PI)) + 2.0 * Math.PI) % (2.0 * Math.PI)) - Math.PI;
    bestDeltaCpNsi[idx] = best;
  }

  return {
    preset,
    energyGev: energy,
    eps,
    phaseSum,
    nEps,
    nPhase,
    mismatch,
    bestDeltaCpNsi,
  };
}

/** Pure-JS marching squares returning line segments [[x0,y0,x1,y1], ...] for row-major z[row*nEps+col]. */
export function marchingSquaresSegments(xVals, yVals, zFlat, level) {
  const nx = xVals.length;
  const ny = yVals.length;
  const segs = [];
  const interp = (p0, p1, v0, v1) => {
    const d = v1 - v0;
    if (d === 0.0) return 0.5 * (p0 + p1);
    const t = Math.max(0.0, Math.min(1.0, -v0 / d));
    return p0 + t * (p1 - p0);
  };
  for (let j = 0; j < ny - 1; j++) {
    const y0 = yVals[j], y1 = yVals[j + 1];
    for (let i = 0; i < nx - 1; i++) {
      const v00 = zFlat[j * nx + i] - level;
      const v10 = zFlat[j * nx + i + 1] - level;
      const v11 = zFlat[(j + 1) * nx + i + 1] - level;
      const v01 = zFlat[(j + 1) * nx + i] - level;
      const mask = (v00 >= 0 ? 1 : 0) | (v10 >= 0 ? 2 : 0) | (v11 >= 0 ? 4 : 0) | (v01 >= 0 ? 8 : 0);
      if (mask === 0 || mask === 15) continue;
      const x0 = xVals[i], x1 = xVals[i + 1];
      const pts = [];
      if ((mask & 1) !== ((mask >> 1) & 1)) pts.push([interp(x0, x1, v00, v10), y0]);
      if (((mask >> 1) & 1) !== ((mask >> 2) & 1)) pts.push([x1, interp(y0, y1, v10, v11)]);
      if (((mask >> 2) & 1) !== ((mask >> 3) & 1)) pts.push([interp(x0, x1, v01, v11), y1]);
      if (((mask >> 3) & 1) !== (mask & 1)) pts.push([x0, interp(y0, y1, v00, v01)]);
      if (pts.length === 2) {
        segs.push([pts[0][0], pts[0][1], pts[1][0], pts[1][1]]);
      } else if (pts.length === 4) {
        segs.push([pts[0][0], pts[0][1], pts[1][0], pts[1][1]]);
        segs.push([pts[2][0], pts[2][1], pts[3][0], pts[3][1]]);
      }
    }
  }
  return segs;
}
