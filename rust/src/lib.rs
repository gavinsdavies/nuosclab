//! Neutrino oscillation core for nuosclab. No dependencies; builds natively and to WebAssembly.
//!
//! Units: E in GeV, L in km, mass splittings in eV^2, density in g/cm^3, angles in radians.
//! Conventions: PDG mixing matrix, H = U diag(0, dm21, dm31[, dm41]) U^dagger / 2E + V, and for
//! antineutrinos H -> conj(H_vac) - conj(V). Probabilities are indexed P[beta * N + alpha] for
//! nu_alpha -> nu_beta, matching the Python package.

#![allow(clippy::needless_range_loop, clippy::too_many_arguments, clippy::excessive_precision)]

pub mod approx;
pub mod ffi;
pub mod lanes;
pub mod linalg;
pub mod scan;

use linalg::{eig3, jacobi, sincos, C};

pub const GEV_TO_EV: f64 = 1e9;
pub const G_F: f64 = 1.1663788e-5;
pub const N_A: f64 = 6.02214076e23;
pub const HBAR_C_EV_M: f64 = 299792458.0 * 6.582119569e-25 * GEV_TO_EV;
/// L[km] -> phase per eV: exp(-i lambda * L * KM)
pub const KM: f64 = 1e3 / HBAR_C_EV_M;
/// sqrt(2) G_F N_A (hbar c)^3: potential in eV per mol/cm^3 of electrons.
pub const KMATTER: f64 = core::f64::consts::SQRT_2 * (G_F / (GEV_TO_EV * GEV_TO_EV)) * N_A
    * (HBAR_C_EV_M * 100.0) * (HBAR_C_EV_M * 100.0) * (HBAR_C_EV_M * 100.0);

/// One complete physics point.
#[derive(Clone, Copy, Debug)]
pub struct Params {
    pub l: f64,
    pub rho: f64,
    pub ye: f64,
    pub yn: f64,
    pub anti: bool,
    pub th12: f64,
    pub th13: f64,
    pub th23: f64,
    pub dcp: f64,
    pub dm21: f64,
    pub dm31: f64,
    /// Diagonal NSI: ee, mumu, tautau
    pub ed: [f64; 3],
    /// Off-diagonal NSI magnitude and phase: emu, etau, mutau
    pub eo: [(f64, f64); 3],
    pub sterile: bool,
    pub th14: f64,
    pub th24: f64,
    pub th34: f64,
    pub d14: f64,
    pub d24: f64,
    pub dm41: f64,
    /// Fractional Gaussian energy resolution sigma_E / E. Zero means none.
    pub res: f64,
}

impl Default for Params {
    fn default() -> Self {
        // NuFIT 6.0 normal ordering, IC24 with SK-atm (JHEP 12 (2024) 216; PDG 2026)
        let a = |s2: f64| s2.sqrt().asin();
        Params {
            l: 810.0, rho: 2.79, ye: 0.5, yn: 0.5, anti: false,
            th12: a(0.308), th13: a(0.02215), th23: a(0.470), dcp: 212f64.to_radians(),
            dm21: 7.49e-5, dm31: 2.513e-3,
            ed: [0.0; 3], eo: [(0.0, 0.0); 3], sterile: false,
            th14: 0.0, th24: 0.0, th34: 0.0, d14: 0.0, d24: 0.0, dm41: 1.0, res: 0.0,
        }
    }
}

/// Rotation in the (i, j) plane applied from the right: U <- U * R_ij(th, d), with
/// R_ij = sin(th) e^{-i d} and R_ji = -sin(th) e^{+i d}.
fn rot<const N: usize>(u: &mut [[C; N]; N], i: usize, j: usize, th: f64, d: f64) {
    let (s, c) = th.sin_cos();
    let e = C::new(d.cos(), -d.sin()) * s;
    for row in u.iter_mut() {
        let (a, b) = (row[i], row[j]);
        row[i] = a * c - b * e.conj();
        row[j] = a * e + b * c;
    }
}

/// Mixing matrix U[alpha][i]. N = 3 is the PDG form; N = 4 is R34 R24 R14 R23 R13 R12.
pub fn mixing<const N: usize>(p: &Params) -> [[C; N]; N] {
    let mut u = [[C::ZERO; N]; N];
    for (i, row) in u.iter_mut().enumerate() {
        row[i] = C::ONE;
    }
    if N == 4 {
        rot(&mut u, 2, 3, p.th34, 0.0);
        rot(&mut u, 1, 3, p.th24, p.d24);
        rot(&mut u, 0, 3, p.th14, p.d14);
    }
    rot(&mut u, 1, 2, p.th23, 0.0);
    rot(&mut u, 0, 2, p.th13, p.dcp);
    rot(&mut u, 0, 1, p.th12, 0.0);
    u
}

/// Hamiltonian split as vac / E + pot, both in units of 1/km, so a spectrum only
/// builds the mixing matrix once.
#[derive(Clone, Copy)]
pub struct Ham<const N: usize> {
    pub vac: [[C; N]; N],
    pub pot: [[C; N]; N],
}

impl<const N: usize> Ham<N> {
    pub fn new(p: &Params) -> Self {
        let u = mixing::<N>(p);
        let mut m = [0.0; N];
        m[1] = p.dm21;
        m[2] = p.dm31;
        if N == 4 {
            m[3] = p.dm41;
        }
        let mut vac = [[C::ZERO; N]; N];
        let k = KM / (2.0 * GEV_TO_EV);
        for a in 0..N {
            for b in 0..N {
                let mut s = C::ZERO;
                for i in 1..N {
                    s = s + u[a][i] * u[b][i].conj() * (m[i] * k);
                }
                vac[a][b] = if p.anti { s.conj() } else { s };
            }
        }
        let v = KMATTER * p.rho * KM * if p.anti { -1.0 } else { 1.0 };
        let vc = v * p.ye;
        let mut pot = [[C::ZERO; N]; N];
        pot[0][0] = C::new(vc * (1.0 + p.ed[0]), 0.0);
        pot[1][1] = C::new(vc * p.ed[1], 0.0);
        pot[2][2] = C::new(vc * p.ed[2], 0.0);
        for (n, (a, b)) in [(0, 1), (0, 2), (1, 2)].into_iter().enumerate() {
            let (mag, ph) = p.eo[n];
            let e = C::new(ph.cos(), ph.sin()) * (mag * vc);
            let e = if p.anti { e.conj() } else { e };
            pot[a][b] = e;
            pot[b][a] = e.conj();
        }
        if N == 4 {
            // Active flavours feel V_NC = -G_F N_n / sqrt2; removing that common phase
            // leaves +V_CC-like/2 per neutron on the sterile state.
            pot[3][3] = C::new(v * p.yn * 0.5, 0.0);
        }
        Ham { vac, pot }
    }

    #[inline]
    pub fn at(&self, e: f64) -> [[C; N]; N] {
        let ie = 1.0 / e;
        let mut h = self.pot;
        for a in 0..N {
            for b in 0..N {
                h[a][b] = h[a][b] + self.vac[a][b] * ie;
            }
        }
        h
    }
}

/// Eigenvalues (1/km) and projectors M_k = v_k v_k^dagger of a Hermitian matrix.
pub struct Modes<const N: usize> {
    pub lam: [f64; N],
    pub proj: [[[C; N]; N]; N],
}

pub fn modes<const N: usize>(h: &[[C; N]; N]) -> Modes<N> {
    if N == 3 {
        if let Some((lam, proj)) = eig3(h) {
            return Modes { lam, proj };
        }
    }
    let (lam, v) = jacobi(h);
    let mut proj = [[[C::ZERO; N]; N]; N];
    for k in 0..N {
        for a in 0..N {
            for b in 0..N {
                proj[k][a][b] = v[a][k] * v[b][k].conj();
            }
        }
    }
    Modes { lam, proj }
}

impl<const N: usize> Modes<N> {
    /// P[beta][alpha] at baseline `l`, with optional energy-resolution damping.
    ///
    /// The damping multiplies each interference term by exp(-(res * phase)^2 / 2), which is the
    /// Gaussian average over energy when the phase scales as 1/E and `res` is small.
    pub fn prob(&self, l: f64, res: f64) -> [[f64; N]; N] {
        let mut out = [[0.0; N]; N];
        if res <= 0.0 {
            let mut ph = [C::ZERO; N];
            for k in 0..N {
                let (s, c) = sincos(self.lam[k] * l);
                ph[k] = C::new(c, -s);
            }
            for b in 0..N {
                for a in 0..N {
                    let mut s = C::ZERO;
                    for k in 0..N {
                        s = s + self.proj[k][b][a] * ph[k];
                    }
                    out[b][a] = s.norm2();
                }
            }
            return out;
        }
        for b in 0..N {
            for a in 0..N {
                for k in 0..N {
                    out[b][a] += self.proj[k][b][a].norm2();
                }
            }
        }
        for j in 0..N {
            for k in 0..j {
                let phi = (self.lam[j] - self.lam[k]) * l;
                let d = 2.0 * (-0.5 * (phi * res) * (phi * res)).exp();
                let (s, c) = sincos(phi);
                for b in 0..N {
                    for a in 0..N {
                        let m = self.proj[j][b][a] * self.proj[k][b][a].conj();
                        out[b][a] += d * (m.re * c + m.im * s);
                    }
                }
            }
        }
        out
    }
}

/// Full probability matrix at one energy.
pub fn prob<const N: usize>(p: &Params, e: f64) -> [[f64; N]; N] {
    modes(&Ham::<N>::new(p).at(e)).prob(p.l, p.res)
}

/// Fill `out[n * N * N]` with P[beta * N + alpha] over an energy grid.
pub fn spectrum<const N: usize>(p: &Params, e: &[f64], out: &mut [f64]) {
    let h = Ham::<N>::new(p);
    let one = |en: f64, o: &mut [f64]| {
        let q = modes(&h.at(en)).prob(p.l, p.res);
        for b in 0..N {
            o[b * N..b * N + N].copy_from_slice(&q[b]);
        }
    };
    let nn = N * N;
    if N != 3 || p.res > 0.0 {
        for (i, &en) in e.iter().enumerate() {
            one(en, &mut out[i * nn..(i + 1) * nn]);
        }
        return;
    }
    use lanes::{coefficients, matrix, K, M};
    // Traceless pieces, already multiplied by the baseline
    let tr = |m: &[[C; N]; N]| (m[0][0].re + m[1][1].re + m[2][2].re) / 3.0;
    let (tv, tp) = (tr(&h.vac), tr(&h.pot));
    let el = |a: usize, b: usize| {
        let (v, w) = (h.vac[a][b], h.pot[a][b]);
        let d = if a == b { 1.0 } else { 0.0 };
        [(v.re - d * tv) * p.l, (w.re - d * tp) * p.l, v.im * p.l, w.im * p.l]
    };
    let (d0, d1, d2) = (el(0, 0), el(1, 1), el(2, 2));
    let (o1, o2, o3) = (el(0, 1), el(0, 2), el(1, 2));
    for (chunk, o) in e.chunks(M).zip(out.chunks_mut(M * nn)) {
        let mut en = [chunk[0]; M];
        en[..chunk.len()].copy_from_slice(chunk);
        let mut k = K::ZERO;
        for j in 0..M {
            let x = 1.0 / en[j];
            k.a[j] = d0[0] * x + d0[1];
            k.b[j] = d1[0] * x + d1[1];
            k.c[j] = d2[0] * x + d2[1];
            k.r01[j] = o1[0] * x + o1[1];
            k.i01[j] = o1[2] * x + o1[3];
            k.r02[j] = o2[0] * x + o2[1];
            k.i02[j] = o2[2] * x + o2[3];
            k.r12[j] = o3[0] * x + o3[1];
            k.i12[j] = o3[2] * x + o3[3];
        }
        let f = coefficients(&k);
        let q = matrix(&k, &f);
        for j in 0..chunk.len() {
            let s = &mut o[j * nn..(j + 1) * nn];
            if f.ok[j] {
                for (n, v) in s.iter_mut().enumerate() {
                    *v = q[n][j];
                }
            } else {
                one(en[j], s);
            }
        }
    }
}
