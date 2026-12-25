//! Textbook approximations, kept separate from the exact engine so the two can be compared.
//! Equation numbers refer to the PDG 2026 review "Neutrino Masses, Mixing, and Oscillations".

use crate::{Params, GEV_TO_EV, KM, KMATTER};

/// Delta m^2 L / 4E in radians (PDG Eq. 14.40; the familiar 1.267).
#[inline]
pub fn phase(dm2: f64, l: f64, e: f64) -> f64 {
    dm2 * l * KM / (4.0 * e * GEV_TO_EV)
}

/// Two-flavour appearance probability, in vacuum or constant matter. In matter this uses the
/// effective mixing angle and splitting of PDG Eqs. 14.62-14.63.
pub fn two_flavour(theta: f64, dm2: f64, l: f64, e: f64, rho_ye: f64, anti: bool) -> f64 {
    let a = 2.0 * e * GEV_TO_EV * KMATTER * rho_ye * if anti { -1.0 } else { 1.0 };
    let (s, c) = (2.0 * theta).sin_cos();
    let x = dm2 * c - a;
    let y = dm2 * s;
    let dmm = (x * x + y * y).sqrt();
    if dmm == 0.0 {
        return 0.0;
    }
    let sn = phase(dmm, l, e).sin();
    (y / dmm) * (y / dmm) * sn * sn
}

/// The three pieces of P(nu_mu -> nu_e) in PDG Eq. 14.77: atmospheric, solar, interference.
pub fn appearance_terms(p: &Params, e: f64) -> [f64; 3] {
    let al = p.dm21 / p.dm31;
    let d = phase(p.dm31, p.l, e);
    let sgn = if p.anti { -1.0 } else { 1.0 };
    let a = sgn * 2.0 * e * GEV_TO_EV * KMATTER * p.rho * p.ye / p.dm31;
    let (s13, c13) = p.th13.sin_cos();
    let (s23, c23) = p.th23.sin_cos();
    let (s12, c12) = p.th12.sin_cos();
    // sin(x d) / x, finite as x -> 0
    let f = |x: f64| if x.abs() < 1e-9 { d } else { (x * d).sin() / x };
    let (fa, fs) = (f(1.0 - a), f(a));
    let jm = c12 * s12 * c23 * s23 * c13 * c13 * s13;
    [
        4.0 * s13 * s13 * s23 * s23 * fa * fa,
        al * al * (2.0 * p.th12).sin().powi(2) * c23 * c23 * fs * fs,
        8.0 * al * jm * (d + sgn * p.dcp).cos() * fs * fa,
    ]
}

/// nu_mu survival with the effective splitting Delta m^2_mumu (PDG Eq. 14.76).
pub fn disappearance(p: &Params, e: f64) -> f64 {
    let s2 = (p.th13.cos() * p.th23.sin()).powi(2);
    let (s12, c12) = p.th12.sin_cos();
    let dm = s12 * s12 * p.dm31
        + c12 * c12 * (p.dm31 - p.dm21)
        + p.dcp.cos() * p.th13.sin() * (2.0 * p.th12).sin() * p.th23.tan() * p.dm21;
    1.0 - 4.0 * s2 * (1.0 - s2) * phase(dm, p.l, e).sin().powi(2)
}

/// Exact three-flavour nu_e survival in vacuum (arXiv:1910.12900 Eq. 3).
pub fn reactor_vacuum(p: &Params, l: f64, e: f64) -> f64 {
    let (s12, c12) = p.th12.sin_cos();
    let q = |dm: f64| phase(dm, l, e).sin().powi(2);
    1.0 - p.th13.cos().powi(4) * (2.0 * p.th12).sin().powi(2) * q(p.dm21)
        - (2.0 * p.th13).sin().powi(2)
            * (c12 * c12 * q(p.dm31) + s12 * s12 * q(p.dm31 - p.dm21))
}

/// Jarlskog invariant without the sine: c12 s12 c23 s23 c13^2 s13.
pub fn jmax(p: &Params) -> f64 {
    let (s12, c12) = p.th12.sin_cos();
    let (s23, c23) = p.th23.sin_cos();
    let (s13, c13) = p.th13.sin_cos();
    s12 * c12 * s23 * c23 * c13 * c13 * s13
}

/// Short-baseline 3+1 survival, Delta m^2_41 dominance: 1 - 4|U_a4|^2 (1 - |U_a4|^2) sin^2.
pub fn sbl_survival(ua4sq: f64, dm41: f64, l: f64, e: f64) -> f64 {
    1.0 - 4.0 * ua4sq * (1.0 - ua4sq) * phase(dm41, l, e).sin().powi(2)
}
