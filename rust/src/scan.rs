//! Two-dimensional scans, arranged so the expensive eigenproblem is solved as rarely as possible.

use crate::lanes::{coefficients, mu_to_e, K as Lanes};
use crate::linalg::{sincos, C};
use crate::{modes, Ham, Params, KM, KMATTER};
use core::f64::consts::PI;

/// P(alpha -> beta) on an (E, L) grid, out[iL * nE + iE]. For each energy the eigenproblem is
/// solved once and every baseline reuses it.
pub fn oscillogram<const N: usize>(
    p: &Params, e: &[f64], l: &[f64], alpha: usize, beta: usize, out: &mut [f32],
) {
    let h = Ham::<N>::new(p);
    let ne = e.len();
    for (i, &en) in e.iter().enumerate() {
        let m = modes(&h.at(en));
        let mut diag = 0.0;
        let mut pairs = [(0.0, 0.0, 0.0); 6];
        let mut n = 0;
        for j in 0..N {
            diag += m.proj[j][beta][alpha].norm2();
            for k in 0..j {
                let z = m.proj[j][beta][alpha] * m.proj[k][beta][alpha].conj();
                pairs[n] = (m.lam[j] - m.lam[k], 2.0 * z.re, 2.0 * z.im);
                n += 1;
            }
        }
        for (j, &bl) in l.iter().enumerate() {
            let mut s = diag;
            for &(dl, re, im) in &pairs[..n] {
                let phi = dl * bl;
                let (sn, cs) = sincos(phi);
                let d = if p.res > 0.0 { (-0.5 * (phi * p.res).powi(2)).exp() } else { 1.0 };
                s += d * (re * cs + im * sn);
            }
            out[j * ne + i] = s as f32;
        }
    }
}

/// P(nu_mu -> nu_e) and its antineutrino partner around the delta_CP circle at one energy.
pub fn biprobability(p: &Params, e: f64, n: usize, out: &mut [f64]) {
    for i in 0..n {
        let mut q = *p;
        q.dcp = -PI + 2.0 * PI * i as f64 / (n - 1) as f64;
        for (k, anti) in [false, true].into_iter().enumerate() {
            q.anti = anti;
            out[2 * i + k] = crate::prob::<3>(&q, e)[0][1];
        }
    }
}

/// Number of delta_CP values solved exactly per cell. P is a smooth periodic function of delta,
/// so a trigonometric interpolation from these is accurate well below the map's own resolution.
const NS: usize = 8;

/// Degeneracy map for one off-diagonal coupling (which = 0 for e-mu, 1 for e-tau).
///
/// For each (delta_CP + phase, |eps|) cell, the smallest relative RMS mismatch between the NSI
/// hypothesis and the standard point, over nu and nubar together, profiled over the NSI
/// hypothesis's own delta_CP on `ndcp` points. out[ieps * nphase + iphase].
pub fn degeneracy(
    p: &Params, e: f64, which: usize, eps_max: f64, neps: usize, nphase: usize, ndcp: usize,
    out: &mut [f32],
) {
    let ndcp = ndcp.clamp(NS, 64);
    let mut std = [0.0; 2];
    let mut base = [[[[C::ZERO; 3]; 3]; NS]; 2];
    let mut vcc = [0.0; 2];
    for (k, anti) in [false, true].into_iter().enumerate() {
        let mut q = *p;
        q.anti = anti;
        q.eo = [(0.0, 0.0); 3];
        vcc[k] = KMATTER * p.rho * p.ye * KM * if anti { -1.0 } else { 1.0 };
        std[k] = crate::prob::<3>(&q, e)[0][1];
        for (d, slot) in base[k].iter_mut().enumerate() {
            q.dcp = 2.0 * PI * d as f64 / NS as f64;
            *slot = Ham::<3>::new(&q).at(e);
        }
    }
    // Trigonometric interpolation weights from the NS samples to the ndcp scan points
    let mut w = [[0.0f64; NS]; 64];
    for (i, row) in w.iter_mut().enumerate().take(ndcp) {
        for (s, v) in row.iter_mut().enumerate() {
            let x = 2.0 * PI * (i as f64 / ndcp as f64 - s as f64 / NS as f64);
            let mut t = 1.0;
            for m in 1..NS / 2 {
                t += 2.0 * (m as f64 * x).cos();
            }
            *v = (t + (NS as f64 / 2.0 * x).cos()) / NS as f64;
        }
    }
    let col = which + 1;
    for ip in 0..nphase {
        let sum = 2.0 * PI * ip as f64 / (nphase - 1) as f64;
        let ph: [(f64, f64); NS] =
            core::array::from_fn(|d| (sum - 2.0 * PI * d as f64 / NS as f64).sin_cos());
        for ie in 0..neps {
            let eps = eps_max * (ie + 1) as f64 / neps as f64;
            let mut chi = [0.0f64; 64];
            for k in 0..2 {
                let pr = beam(&base[k], &ph, vcc[k] * eps, k == 1, col, p.l);
                let inv = 1.0 / std[k];
                for d in 0..ndcp {
                    let mut v = 0.0;
                    for s in 0..NS {
                        v += w[d][s] * pr[s];
                    }
                    let r = v * inv - 1.0;
                    chi[d] += 0.5 * r * r;
                }
            }
            let mut k0 = 0;
            for d in 1..ndcp {
                if chi[d] < chi[k0] {
                    k0 = d;
                }
            }
            let (c0, cm, cp) = (chi[k0], chi[(k0 + ndcp - 1) % ndcp], chi[(k0 + 1) % ndcp]);
            let curv = cm - 2.0 * c0 + cp;
            let best = if curv > 0.0 { c0 - 0.125 * (cm - cp) * (cm - cp) / curv } else { c0 };
            out[ie * nphase + ip] = best.max(0.0).sqrt() as f32;
        }
    }
}

/// P(mu -> e) for the NS sampled delta values, with one coupling added.
#[inline(always)]
fn beam(
    base: &[[[C; 3]; 3]; NS], ph: &[(f64, f64); NS], amp: f64, anti: bool, col: usize, l: f64,
) -> [f64; NS] {
    let mut k = Lanes::ZERO;
    let mut hs = *base;
    for d in 0..NS {
        let h = &mut hs[d];
        let z = C::new(ph[d].1, if anti { -ph[d].0 } else { ph[d].0 }) * amp;
        h[0][col] = h[0][col] + z;
        h[col][0] = h[0][col].conj();
        let tr = (h[0][0].re + h[1][1].re + h[2][2].re) / 3.0;
        k.a[d] = (h[0][0].re - tr) * l;
        k.b[d] = (h[1][1].re - tr) * l;
        k.c[d] = (h[2][2].re - tr) * l;
        (k.r01[d], k.i01[d]) = (h[0][1].re * l, h[0][1].im * l);
        (k.r02[d], k.i02[d]) = (h[0][2].re * l, h[0][2].im * l);
        (k.r12[d], k.i12[d]) = (h[1][2].re * l, h[1][2].im * l);
    }
    let f = coefficients(&k);
    let mut o = mu_to_e(&k, &f);
    for d in 0..NS {
        if !f.ok[d] {
            o[d] = modes(&hs[d]).prob(l, 0.0)[0][1];
        }
    }
    o
}
