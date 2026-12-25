//! Structure-of-arrays kernel for three flavours. Every loop is branch-free so the compiler can
//! vectorise it (SSE2, NEON or WebAssembly SIMD).
//!
//! exp(-iK) = c0 + c1 K + c2 K^2 for a traceless Hermitian K, by Sylvester's formula. Lanes where
//! two eigenvalues nearly coincide are flagged so the caller can redo them with the robust solver.

use core::f64::consts::{FRAC_2_PI, FRAC_PI_2, PI};

pub const M: usize = 8;
pub type F = [f64; M];
const S3: f64 = 0.866_025_403_784_438_6;

/// acos for |x| <= 1 (fdlibm rational approximation, selects instead of branches).
#[inline(always)]
fn acos(x: f64) -> f64 {
    let ax = x.abs();
    let small = ax < 0.5;
    let z = if small { x * x } else { 0.5 * (1.0 - ax) };
    let s = if small { ax } else { z.sqrt() };
    let p = z * (1.666_666_666_666_666_574_15e-1 + z * (-3.255_658_186_224_009_154_05e-1
        + z * (2.012_125_321_348_629_258_81e-1 + z * (-4.005_553_450_067_941_140_27e-2
        + z * (7.915_349_942_898_145_321_76e-4 + z * 3.479_331_075_960_211_675_70e-5)))));
    let q = 1.0 + z * (-2.403_394_911_734_414_218_78 + z * (2.020_945_760_233_505_694_71
        + z * (-6.882_839_716_054_532_930_30e-1 + z * 7.703_815_055_590_193_527_91e-2)));
    let t = s + s * (p / q);
    let r = if small { FRAC_PI_2 - t } else { 2.0 * t };
    let r2 = if small { FRAC_PI_2 + t } else { PI - 2.0 * t };
    if x < 0.0 { r2 } else { r }
}

/// (sin, cos), accurate for |x| < 1e5.
#[inline(always)]
fn sincos(x: f64) -> (f64, f64) {
    const MAGIC: f64 = 6_755_399_441_055_744.0;
    let m = x * FRAC_2_PI + MAGIC;
    let n = m - MAGIC;
    let k = m.to_bits();
    let y = ((x - n * 1.570_796_326_734_125_614_17) - n * 6.077_100_506_303_965_976_6e-11)
        - n * 2.022_266_248_795_950_631_54e-21;
    let z = y * y;
    let s = y + y * z * (-1.666_666_666_666_663_243_48e-1
        + z * (8.333_333_333_322_489_461_24e-3 + z * (-1.984_126_982_985_794_931_34e-4
        + z * (2.755_731_370_707_006_767_89e-6 + z * (-2.505_076_025_340_686_341_95e-8
        + z * 1.589_690_995_211_550_102_21e-10)))));
    let c = 1.0 - 0.5 * z + z * z * (4.166_666_666_666_660_190_37e-2
        + z * (-1.388_888_888_887_410_957_49e-3 + z * (2.480_158_728_947_672_941_78e-5
        + z * (-2.755_731_435_139_066_330_35e-7 + z * (2.087_572_321_298_174_827_90e-9
        + z * -1.135_964_755_778_819_482_65e-11)))));
    // Odd quadrants swap; the signs are bit 1 of k and of k + 1
    let sw = 0u64.wrapping_sub(k & 1);
    let (sb, cb) = (s.to_bits(), c.to_bits());
    let (s2, c2) = ((sb & !sw) | (cb & sw), (cb & !sw) | (sb & sw));
    (
        f64::from_bits(s2 ^ ((k & 2) << 62)),
        f64::from_bits(c2 ^ ((k.wrapping_add(1) & 2) << 62)),
    )
}

/// Traceless K = (H - tr H / 3) L, one matrix per lane.
#[derive(Clone, Copy)]
pub struct K {
    pub a: F,
    pub b: F,
    pub c: F,
    pub r01: F,
    pub i01: F,
    pub r02: F,
    pub i02: F,
    pub r12: F,
    pub i12: F,
}
impl K {
    pub const ZERO: K = K {
        a: [0.0; M], b: [0.0; M], c: [0.0; M], r01: [0.0; M], i01: [0.0; M],
        r02: [0.0; M], i02: [0.0; M], r12: [0.0; M], i12: [0.0; M],
    };
}

/// Complex Sylvester coefficients c0, c1, c2 per lane, and whether each lane is trustworthy.
pub struct Coef {
    pub r: [F; 3],
    pub i: [F; 3],
    pub ok: [bool; M],
}

#[inline(always)]
pub fn coefficients(k: &K) -> Coef {
    let mut o = Coef { r: [[0.0; M]; 3], i: [[0.0; M]; 3], ok: [false; M] };
    for j in 0..M {
        let (a, b, c) = (k.a[j], k.b[j], k.c[j]);
        let (r1, i1, r2, i2, r3, i3) = (k.r01[j], k.i01[j], k.r02[j], k.i02[j], k.r12[j], k.i12[j]);
        let n1 = r1 * r1 + i1 * i1;
        let n2 = r2 * r2 + i2 * i2;
        let n3 = r3 * r3 + i3 * i3;
        let p2 = (a * a + b * b + c * c + 2.0 * (n1 + n2 + n3)) / 6.0;
        let p = p2.sqrt();
        let tri = (r1 * r3 - i1 * i3) * r2 + (r1 * i3 + i1 * r3) * i2;
        let det = a * b * c + 2.0 * tri - a * n3 - b * n2 - c * n1;
        let x = det / (2.0 * p * p2);
        let x = if x > 1.0 { 1.0 } else { x };
        let x = if x < -1.0 { -1.0 } else { x };
        let (s, co) = sincos(acos(x) * (1.0 / 3.0));
        let l0 = 2.0 * p * co;
        let l1 = p * (2.0 * S3 * s - co);
        let l2 = -p * (2.0 * S3 * s + co);
        let (d01, d12, d02) = (l0 - l1, l1 - l2, l0 - l2);
        let (s0, c0) = sincos(l0);
        let (s1, c1) = sincos(l1);
        // l0 + l1 + l2 = 0, so the third phase is the conjugate of the product of the others
        let (c2, s2) = (c0 * c1 - s0 * s1, -(s0 * c1 + c0 * s1));
        // One division for all three denominators
        let inv = 1.0 / (d01 * d12 * d02);
        let (w0, w1, w2) = (inv * d12, -inv * d02, inv * d01);
        let (q0, q1, q2) = (w0 * l1 * l2, w1 * l0 * l2, w2 * l0 * l1);
        let (t0, t1, t2) = (w0 * l0, w1 * l1, w2 * l2);
        o.r[0][j] = q0 * c0 + q1 * c1 + q2 * c2;
        o.i[0][j] = -(q0 * s0 + q1 * s1 + q2 * s2);
        o.r[1][j] = t0 * c0 + t1 * c1 + t2 * c2;
        o.i[1][j] = -(t0 * s0 + t1 * s1 + t2 * s2);
        o.r[2][j] = w0 * c0 + w1 * c1 + w2 * c2;
        o.i[2][j] = -(w0 * s0 + w1 * s1 + w2 * s2);
        let gap = if d01 < d12 { d01 } else { d12 };
        o.ok[j] = (gap > 1e-4 * p) & (p < 4e4);
    }
    o
}

/// P[beta * 3 + alpha] for every lane.
#[inline(always)]
pub fn matrix(k: &K, f: &Coef) -> [F; 9] {
    let mut o = [[0.0; M]; 9];
    for j in 0..M {
        let (a, b, c) = (k.a[j], k.b[j], k.c[j]);
        let (r1, i1, r2, i2, r3, i3) = (k.r01[j], k.i01[j], k.r02[j], k.i02[j], k.r12[j], k.i12[j]);
        let (n1, n2, n3) = (r1 * r1 + i1 * i1, r2 * r2 + i2 * i2, r3 * r3 + i3 * i3);
        let (p0, q0) = (f.r[0][j], f.i[0][j]);
        let (p1, q1) = (f.r[1][j], f.i[1][j]);
        let (p2, q2) = (f.r[2][j], f.i[2][j]);
        let dia = |kd: f64, k2: f64| {
            let (x, y) = (p0 + p1 * kd + p2 * k2, q0 + q1 * kd + q2 * k2);
            x * x + y * y
        };
        o[0][j] = dia(a, a * a + n1 + n2);
        o[4][j] = dia(b, b * b + n1 + n3);
        o[8][j] = dia(c, c * c + n2 + n3);
        // Off-diagonals of K^2, using a + b + c = 0
        let off = |kr: f64, ki: f64, ur: f64, ui: f64| {
            let (xr, xi) = (p1 * kr + p2 * ur, q1 * kr + q2 * ur);
            let (yr, yi) = (p1 * ki + p2 * ui, q1 * ki + q2 * ui);
            // |x + i y|^2 and |x - i y|^2: the element and its transpose
            let (ur, ui, vr, vi) = (xr - yi, xi + yr, xr + yi, xi - yr);
            (ur * ur + ui * ui, vr * vr + vi * vi)
        };
        let (u, v) = off(r1, i1, r2 * r3 + i2 * i3 - c * r1, i2 * r3 - r2 * i3 - c * i1);
        o[1][j] = u;
        o[3][j] = v;
        let (u, v) = off(r2, i2, r1 * r3 - i1 * i3 - b * r2, r1 * i3 + i1 * r3 - b * i2);
        o[2][j] = u;
        o[6][j] = v;
        let (u, v) = off(r3, i3, r1 * r2 + i1 * i2 - a * r3, r1 * i2 - i1 * r2 - a * i3);
        o[5][j] = u;
        o[7][j] = v;
    }
    o
}

/// P(mu -> e) only.
#[inline(always)]
pub fn mu_to_e(k: &K, f: &Coef) -> F {
    let mut o = [0.0; M];
    for j in 0..M {
        let (r1, i1, c) = (k.r01[j], k.i01[j], k.c[j]);
        let (r2, i2, r3, i3) = (k.r02[j], k.i02[j], k.r12[j], k.i12[j]);
        let ur = r2 * r3 + i2 * i3 - c * r1;
        let ui = i2 * r3 - r2 * i3 - c * i1;
        let (p1, q1, p2, q2) = (f.r[1][j], f.i[1][j], f.r[2][j], f.i[2][j]);
        let x = p1 * r1 - q1 * i1 + p2 * ur - q2 * ui;
        let y = p1 * i1 + q1 * r1 + p2 * ui + q2 * ur;
        o[j] = x * x + y * y;
    }
    o
}
