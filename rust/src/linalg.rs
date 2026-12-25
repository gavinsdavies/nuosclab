//! Small complex Hermitian eigenproblems.

use core::ops::{Add, Mul, Sub};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct C {
    pub re: f64,
    pub im: f64,
}

impl C {
    pub const ZERO: C = C { re: 0.0, im: 0.0 };
    pub const ONE: C = C { re: 1.0, im: 0.0 };
    #[inline(always)]
    pub const fn new(re: f64, im: f64) -> C {
        C { re, im }
    }
    #[inline(always)]
    pub fn conj(self) -> C {
        C::new(self.re, -self.im)
    }
    #[inline(always)]
    pub fn norm2(self) -> f64 {
        self.re * self.re + self.im * self.im
    }
}
impl Add for C {
    type Output = C;
    #[inline(always)]
    fn add(self, o: C) -> C {
        C::new(self.re + o.re, self.im + o.im)
    }
}
impl Sub for C {
    type Output = C;
    #[inline(always)]
    fn sub(self, o: C) -> C {
        C::new(self.re - o.re, self.im - o.im)
    }
}
impl Mul for C {
    type Output = C;
    #[inline(always)]
    fn mul(self, o: C) -> C {
        C::new(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    }
}
impl Mul<f64> for C {
    type Output = C;
    #[inline(always)]
    fn mul(self, o: f64) -> C {
        C::new(self.re * o, self.im * o)
    }
}

/// sin and cos together. fdlibm kernels after a three-part pi/2 reduction; inlines, and is several
/// times faster than the software sin and cos that WebAssembly links in. Falls back to std beyond
/// 1e5 rad, where the reduction would start to lose bits.
#[inline(always)]
pub fn sincos(x: f64) -> (f64, f64) {
    if x.abs() >= 1e5 || x.is_nan() {
        return x.sin_cos();
    }
    let n = (x * core::f64::consts::FRAC_2_PI).round_ties_even();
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
    match (n as i32) & 3 {
        0 => (s, c),
        1 => (c, -s),
        2 => (-s, -c),
        _ => (-c, s),
    }
}

const S3: f64 = 0.866_025_403_784_438_6;

/// Eigenvalues of a traceless Hermitian 3x3, given its scale p, ordered lam0 >= lam1 >= lam2.
#[inline(always)]
pub fn eigvals3(a: f64, b: f64, c: f64, x01: C, x02: C, x12: C) -> (f64, [f64; 3]) {
    let (n01, n02, n12) = (x01.norm2(), x02.norm2(), x12.norm2());
    let p = ((a * a + b * b + c * c + 2.0 * (n01 + n02 + n12)) / 6.0).sqrt();
    if p == 0.0 {
        return (0.0, [0.0; 3]);
    }
    let t = x01 * x12;
    let tri = t.re * x02.re + t.im * x02.im;
    let det = a * b * c + 2.0 * tri - a * n12 - b * n02 - c * n01;
    let r = (det / (2.0 * p * p * p)).clamp(-1.0, 1.0);
    let (s, co) = sincos(r.acos() / 3.0);
    (p, [2.0 * p * co, p * (-co + 2.0 * S3 * s), p * (-co - 2.0 * S3 * s)])
}

/// Eigenvalues with their projectors.
pub type Spectral<const N: usize> = ([f64; N], [[[C; N]; N]; N]);

/// Closed-form spectral decomposition of a Hermitian matrix with N = 3. Returns None when two
/// eigenvalues nearly coincide, where the projector formula loses precision.
#[inline]
pub fn eig3<const N: usize>(h: &[[C; N]; N]) -> Option<Spectral<N>> {
    let tr = (h[0][0].re + h[1][1].re + h[2][2].re) / 3.0;
    let (a, b, c) = (h[0][0].re - tr, h[1][1].re - tr, h[2][2].re - tr);
    let (x01, x02, x12) = (h[0][1], h[0][2], h[1][2]);
    let (p, l) = eigvals3(a, b, c, x01, x02, x12);
    let gap = (l[0] - l[1]).min(l[1] - l[2]);
    if p == 0.0 || gap < 1e-5 * p {
        return None;
    }
    let (n01, n02, n12) = (x01.norm2(), x02.norm2(), x12.norm2());
    // K^2 for traceless K; the off-diagonals use a + b + c = 0
    let k2d = [a * a + n01 + n02, b * b + n01 + n12, c * c + n02 + n12];
    let k01 = x02 * x12.conj() - x01 * c;
    let k02 = x01 * x12 - x02 * b;
    let k12 = x01.conj() * x02 - x12 * a;
    let mut lam = [0.0; N];
    let mut proj = [[[C::ZERO; N]; N]; N];
    for i in 0..3 {
        let (lj, lk) = (l[(i + 1) % 3], l[(i + 2) % 3]);
        let d = 1.0 / ((l[i] - lj) * (l[i] - lk));
        let s = -(lj + lk);
        let q = lj * lk;
        let m = &mut proj[i];
        m[0][0] = C::new((k2d[0] + s * a + q) * d, 0.0);
        m[1][1] = C::new((k2d[1] + s * b + q) * d, 0.0);
        m[2][2] = C::new((k2d[2] + s * c + q) * d, 0.0);
        m[0][1] = (k01 + x01 * s) * d;
        m[0][2] = (k02 + x02 * s) * d;
        m[1][2] = (k12 + x12 * s) * d;
        m[1][0] = m[0][1].conj();
        m[2][0] = m[0][2].conj();
        m[2][1] = m[1][2].conj();
        lam[i] = l[i] + tr;
    }
    Some((lam, proj))
}

/// Cyclic complex Jacobi. Slower than the closed form but robust for any N and any degeneracy.
pub fn jacobi<const N: usize>(h: &[[C; N]; N]) -> ([f64; N], [[C; N]; N]) {
    let mut a = *h;
    let mut v = [[C::ZERO; N]; N];
    for (i, row) in v.iter_mut().enumerate() {
        row[i] = C::ONE;
    }
    let mut total = 0.0;
    for row in &a {
        for z in row {
            total += z.norm2();
        }
    }
    for _ in 0..40 {
        let mut off = 0.0;
        for p in 0..N {
            for q in p + 1..N {
                off += a[p][q].norm2();
            }
        }
        if off <= 1e-34 * total {
            break;
        }
        for p in 0..N {
            for q in p + 1..N {
                let g = a[p][q];
                let m = g.norm2().sqrt();
                if m == 0.0 {
                    continue;
                }
                let tau = (a[q][q].re - a[p][p].re) / (2.0 * m);
                let t = if tau >= 0.0 { 1.0 } else { -1.0 } / (tau.abs() + (1.0 + tau * tau).sqrt());
                let c = 1.0 / (1.0 + t * t).sqrt();
                let w = g * (t * c / m); // s * e^{i arg g}
                for k in 0..N {
                    let (x, y) = (a[k][p], a[k][q]);
                    a[k][p] = x * c - y * w.conj();
                    a[k][q] = x * w + y * c;
                }
                for k in 0..N {
                    let (x, y) = (a[p][k], a[q][k]);
                    a[p][k] = x * c - y * w;
                    a[q][k] = x * w.conj() + y * c;
                }
                for k in 0..N {
                    let (x, y) = (v[k][p], v[k][q]);
                    v[k][p] = x * c - y * w.conj();
                    v[k][q] = x * w + y * c;
                }
            }
        }
    }
    let mut lam = [0.0; N];
    for i in 0..N {
        lam[i] = a[i][i].re;
    }
    (lam, v)
}
