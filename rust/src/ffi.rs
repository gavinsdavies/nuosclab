//! Flat C ABI shared by the browser (WebAssembly) and Python (ctypes).
//!
//! Parameter block, 30 doubles:
//!  0 L  1 rho  2 Ye  3 Yn  4 anti  5 th12  6 th13  7 th23  8 dcp  9 dm21  10 dm31
//! 11..13 eps_ee eps_mumu eps_tautau
//! 14 |emu| 15 ph 16 |etau| 17 ph 18 |mutau| 19 ph
//! 20 nflavour (3 or 4)  21 th14 22 th24 23 th34 24 d14 25 d24 26 dm41  27 resolution  28,29 spare

use crate::{approx, scan, spectrum, Params};
use std::slice::{from_raw_parts as rd, from_raw_parts_mut as wr};

pub const NPAR: usize = 30;

fn params(q: &[f64]) -> Params {
    Params {
        l: q[0], rho: q[1], ye: q[2], yn: q[3], anti: q[4] != 0.0,
        th12: q[5], th13: q[6], th23: q[7], dcp: q[8], dm21: q[9], dm31: q[10],
        ed: [q[11], q[12], q[13]],
        eo: [(q[14], q[15]), (q[16], q[17]), (q[18], q[19])],
        sterile: q[20] == 4.0,
        th14: q[21], th24: q[22], th34: q[23], d14: q[24], d24: q[25], dm41: q[26],
        res: q[27],
    }
}

/// Allocate `n` doubles for the caller. Browser buffers are kept for the page's lifetime.
#[no_mangle]
pub extern "C" fn nuosc_alloc(n: usize) -> *mut f64 {
    let mut v = vec![0.0f64; n].into_boxed_slice();
    let p = v.as_mut_ptr();
    core::mem::forget(v);
    p
}

/// # Safety
/// `q` holds NPAR doubles, `e` holds `n`, `out` holds n * N * N with N = q[20].
#[no_mangle]
pub unsafe extern "C" fn nuosc_spectrum(q: *const f64, e: *const f64, n: usize, out: *mut f64) {
    let p = params(rd(q, NPAR));
    if p.sterile {
        spectrum::<4>(&p, rd(e, n), wr(out, n * 16));
    } else {
        spectrum::<3>(&p, rd(e, n), wr(out, n * 9));
    }
}

/// `m` parameter blocks, one energy grid: out[m][n][N * N]. All blocks must share N.
///
/// # Safety
/// As `nuosc_spectrum`, with `q` holding m * NPAR doubles.
#[no_mangle]
pub unsafe extern "C" fn nuosc_batch(
    q: *const f64, m: usize, e: *const f64, n: usize, out: *mut f64,
) {
    let nf = if *q.add(20) == 4.0 { 16 } else { 9 };
    for i in 0..m {
        nuosc_spectrum(q.add(i * NPAR), e, n, out.add(i * n * nf));
    }
}

/// # Safety
/// `out` holds ne * nl floats.
#[no_mangle]
pub unsafe extern "C" fn nuosc_oscillogram(
    q: *const f64, e: *const f64, ne: usize, l: *const f64, nl: usize, a: usize, b: usize,
    out: *mut f32,
) {
    let p = params(rd(q, NPAR));
    let (e, l, o) = (rd(e, ne), rd(l, nl), wr(out, ne * nl));
    if p.sterile {
        scan::oscillogram::<4>(&p, e, l, a, b, o)
    } else {
        scan::oscillogram::<3>(&p, e, l, a, b, o)
    }
}

/// # Safety
/// `out` holds 2 * n doubles.
#[no_mangle]
pub unsafe extern "C" fn nuosc_biprob(q: *const f64, e: f64, n: usize, out: *mut f64) {
    scan::biprobability(&params(rd(q, NPAR)), e, n, wr(out, 2 * n));
}

/// # Safety
/// `out` holds neps * nphase floats.
#[no_mangle]
pub unsafe extern "C" fn nuosc_degeneracy(
    q: *const f64, e: f64, which: usize, eps_max: f64, neps: usize, nphase: usize, ndcp: usize,
    out: *mut f32,
) {
    let o = wr(out, neps * nphase);
    scan::degeneracy(&params(rd(q, NPAR)), e, which, eps_max, neps, nphase, ndcp, o);
}

/// Textbook formulas over an energy grid, five columns per energy: atmospheric, solar and
/// interference terms of PDG 14.77, PDG 14.76, and vacuum nu_e survival.
///
/// # Safety
/// `out` holds 5 * n doubles.
#[no_mangle]
pub unsafe extern "C" fn nuosc_textbook(q: *const f64, e: *const f64, n: usize, out: *mut f64) {
    let p = params(rd(q, NPAR));
    let o = wr(out, 5 * n);
    for (i, &en) in rd(e, n).iter().enumerate() {
        o[5 * i..5 * i + 3].copy_from_slice(&approx::appearance_terms(&p, en));
        o[5 * i + 3] = approx::disappearance(&p, en);
        o[5 * i + 4] = approx::reactor_vacuum(&p, p.l, en);
    }
}

/// Two-flavour appearance over a grid. `mode` 0: x is energy at fixed `l`; 1: x is baseline at
/// fixed energy `fixed`.
///
/// # Safety
/// `x` and `out` hold `n` doubles.
#[no_mangle]
pub unsafe extern "C" fn nuosc_two_flavour(
    theta: f64, dm2: f64, fixed: f64, rho_ye: f64, anti: u32, mode: u32, x: *const f64, n: usize,
    out: *mut f64,
) {
    let o = wr(out, n);
    for (i, &v) in rd(x, n).iter().enumerate() {
        let (l, e) = if mode == 0 { (fixed, v) } else { (v, fixed) };
        o[i] = approx::two_flavour(theta, dm2, l, e, rho_ye, anti != 0);
    }
}
