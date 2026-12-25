//! Physics validation of the core. Three kinds of check: exact identities, limits with a known
//! analytic answer, and numbers or statements published elsewhere.

use nuosc::linalg::{jacobi, sincos, C};
use nuosc::{approx, mixing, modes, prob, scan, Ham, Params, KMATTER};
use std::f64::consts::PI;

/// Small deterministic generator (SplitMix64) so failures reproduce without a dependency.
struct Rng(u64);
impl Rng {
    fn u(&mut self, lo: f64, hi: f64) -> f64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        lo + (hi - lo) * ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
    fn coin(&mut self) -> bool {
        self.u(0.0, 1.0) < 0.5
    }
    fn point(&mut self, sterile: bool, nsi: bool) -> (Params, f64) {
        let site = [(295.0, 2.6, 0.2, 2.0), (810.0, 2.79, 0.5, 5.0), (1300.0, 2.848, 0.5, 8.0)]
            [self.u(0.0, 3.0) as usize];
        let s = if self.coin() { 1.0 } else { -1.0 };
        let mut p = Params {
            l: site.0, rho: site.1, anti: self.coin(),
            th12: asin2(self.u(0.25, 0.36)), th13: asin2(self.u(0.015, 0.03)),
            th23: asin2(self.u(0.35, 0.65)), dcp: self.u(-PI, PI),
            dm21: self.u(6.8e-5, 8.2e-5), dm31: s * self.u(2.3e-3, 2.6e-3),
            ..Params::default()
        };
        if nsi {
            p.ed = [self.u(-3.0, 3.0), self.u(-3.0, 3.0), self.u(-3.0, 3.0)];
            for e in &mut p.eo {
                *e = (self.u(0.0, 2.0), self.u(-PI, PI));
            }
        }
        if sterile {
            p.sterile = true;
            p.th14 = self.u(0.0, 0.4);
            p.th24 = self.u(0.0, 0.4);
            p.th34 = self.u(0.0, 0.6);
            p.d14 = self.u(-PI, PI);
            p.d24 = self.u(-PI, PI);
            p.dm41 = 10f64.powf(self.u(-3.0, 1.5));
        }
        (p, self.u(site.2, site.3))
    }
}

fn asin2(s2: f64) -> f64 {
    s2.sqrt().asin()
}
fn max_diff<const N: usize>(a: &[[f64; N]; N], b: &[[f64; N]; N]) -> f64 {
    a.iter().flatten().zip(b.iter().flatten()).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max)
}
fn unitarity<const N: usize>(q: &[[f64; N]; N]) -> f64 {
    let mut m = 0.0f64;
    for i in 0..N {
        m = m.max((q[i].iter().sum::<f64>() - 1.0).abs());
        m = m.max((q.iter().map(|r| r[i]).sum::<f64>() - 1.0).abs());
    }
    m
}

// ---- exact identities ------------------------------------------------------------------------

#[test]
fn probability_is_conserved_everywhere() {
    let mut r = Rng(1);
    for i in 0..20_000 {
        let (p, e) = r.point(false, i % 2 == 0);
        assert!(unitarity(&prob::<3>(&p, e)) < 1e-12, "{p:?} E={e}");
        let (p, e) = r.point(true, i % 2 == 0);
        assert!(unitarity(&prob::<4>(&p, e)) < 1e-12, "{p:?} E={e}");
    }
}

#[test]
fn fast_sincos_is_accurate() {
    let mut r = Rng(12);
    for i in 0..200_000 {
        let x = r.u(-1.0, 1.0) * 10f64.powi(i % 8 - 1);
        let ((s, c), (ws, wc)) = (sincos(x), x.sin_cos());
        assert!((s - ws).abs() < 4e-16 && (c - wc).abs() < 4e-16, "x={x}");
    }
}

#[test]
fn zero_baseline_is_the_identity() {
    let mut r = Rng(2);
    for _ in 0..200 {
        let (mut p, e) = r.point(true, true);
        p.l = 0.0;
        let q = prob::<4>(&p, e);
        for (b, row) in q.iter().enumerate() {
            for (a, v) in row.iter().enumerate() {
                assert!((v - if a == b { 1.0 } else { 0.0 }).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn closed_form_matches_jacobi() {
    let mut r = Rng(3);
    for _ in 0..20_000 {
        let (p, e) = r.point(false, true);
        let h = Ham::<3>::new(&p).at(e);
        let (lam, v) = jacobi(&h);
        let q = modes(&h).prob(p.l, 0.0);
        for b in 0..3 {
            for a in 0..3 {
                let mut s = C::ZERO;
                for k in 0..3 {
                    let ph = lam[k] * p.l;
                    s = s + v[b][k] * v[a][k].conj() * C::new(ph.cos(), -ph.sin());
                }
                assert!((s.norm2() - q[b][a]).abs() < 1e-9);
            }
        }
    }
}

#[test]
fn cpt_and_t_symmetry() {
    let mut r = Rng(4);
    for _ in 0..2_000 {
        // CPT in vacuum: P(a -> b) = P(bbar -> abar)
        let (mut p, e) = r.point(false, false);
        p.rho = 0.0;
        p.anti = false;
        let q = prob::<3>(&p, e);
        p.anti = true;
        let qb = prob::<3>(&p, e);
        // T with constant density: reversing the process flips the sign of delta
        let (mut t, e2) = r.point(false, false);
        let f = prob::<3>(&t, e2);
        t.dcp = -t.dcp;
        let g = prob::<3>(&t, e2);
        for a in 0..3 {
            for b in 0..3 {
                assert!((q[b][a] - qb[a][b]).abs() < 1e-12);
                assert!((f[b][a] - g[a][b]).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn vacuum_cp_asymmetry_is_the_jarlskog_formula() {
    let mut r = Rng(5);
    for _ in 0..2_000 {
        let (mut p, e) = r.point(false, false);
        p.rho = 0.0;
        p.anti = false;
        let nu = prob::<3>(&p, e)[0][1];
        p.anti = true;
        let nb = prob::<3>(&p, e)[0][1];
        let s = |dm| approx::phase(dm, p.l, e).sin();
        let want = -16.0 * approx::jmax(&p) * p.dcp.sin()
            * s(p.dm21) * s(p.dm31) * s(p.dm31 - p.dm21);
        assert!((nu - nb - want).abs() < 1e-12, "{} vs {want}", nu - nb);
    }
}

#[test]
fn naumov_harrison_scott_identity() {
    // J * dm21 * dm31 * dm32 is the same in matter as in vacuum
    let mut r = Rng(6);
    for _ in 0..2_000 {
        let (p, e) = r.point(false, false);
        let inv = |rho: f64| {
            let mut q = p;
            q.rho = rho;
            let m = modes(&Ham::<3>::new(&q).at(e));
            let mut l = [0, 1, 2];
            l.sort_by(|&i, &j| m.lam[i].total_cmp(&m.lam[j]));
            let (a, b) = (&m.proj[l[0]], &m.proj[l[1]]);
            let j = (a[0][1] * b[0][1].conj()).im;
            j * (m.lam[l[1]] - m.lam[l[0]]) * (m.lam[l[2]] - m.lam[l[0]])
                * (m.lam[l[2]] - m.lam[l[1]])
        };
        let (v, m) = (inv(0.0), inv(p.rho));
        assert!((v - m).abs() < 1e-9 * v.abs().max(1e-14), "{v} {m}");
    }
}

#[test]
fn generalized_mass_ordering_degeneracy() {
    // Coloma & Schwetz, arXiv:1604.05772, written for the PDG phase convention
    let mut r = Rng(7);
    for _ in 0..5_000 {
        let (p, e) = r.point(false, true);
        let mut q = p;
        q.th12 = PI / 2.0 - p.th12;
        q.dm31 = p.dm21 - p.dm31;
        q.dcp = PI - p.dcp;
        q.ed = [-2.0 - p.ed[0], -p.ed[1], -p.ed[2]];
        q.eo = [(p.eo[0].0, -p.eo[0].1), (p.eo[1].0, -p.eo[1].1), (p.eo[2].0, PI - p.eo[2].1)];
        assert!(max_diff(&prob::<3>(&p, e), &prob::<3>(&q, e)) < 1e-10);
    }
}

#[test]
fn only_differences_of_diagonal_nsi_matter() {
    let mut r = Rng(8);
    for _ in 0..2_000 {
        let (p, e) = r.point(false, true);
        let mut q = p;
        let c = r.u(-2.0, 2.0);
        q.ed = [p.ed[0] + c, p.ed[1] + c, p.ed[2] + c];
        assert!(max_diff(&prob::<3>(&p, e), &prob::<3>(&q, e)) < 1e-11);
    }
}

// ---- limits with a known answer --------------------------------------------------------------

#[test]
fn degenerate_masses_use_the_fallback_correctly() {
    // dm21 = 0 in vacuum has two equal eigenvalues, where the closed form divides by zero
    let mut p = Params { rho: 0.0, dm21: 0.0, ..Params::default() };
    for i in 1..200 {
        let e = 0.05 * i as f64;
        let q = prob::<3>(&p, e);
        let s = approx::phase(p.dm31, p.l, e).sin().powi(2);
        let (u2, u3) = ((p.th13.cos() * p.th23.sin()).powi(2), p.th13.sin().powi(2));
        assert!((q[0][1] - 4.0 * u2 * u3 * s).abs() < 1e-12);
        assert!((q[1][1] - (1.0 - 4.0 * u2 * (1.0 - u2) * s)).abs() < 1e-12);
    }
    p.dm31 = 0.0;
    assert!((prob::<3>(&p, 2.0)[1][1] - 1.0).abs() < 1e-15);
}

#[test]
fn nearly_degenerate_masses_are_continuous() {
    for k in 0..40 {
        let dm = 1e-3 * 10f64.powf(-0.4 * k as f64);
        let p = Params { rho: 0.0, dm21: dm, ..Params::default() };
        let q = prob::<3>(&p, 1.9);
        assert!(unitarity(&q) < 1e-9, "dm21={dm} {}", unitarity(&q));
        let want = approx::reactor_vacuum(&p, p.l, 1.9);
        assert!((q[0][0] - want).abs() < 1e-9, "dm21={dm}");
    }
}

#[test]
fn msw_two_flavour_limit() {
    // With dm21 = 0 the nu_e survival is exactly two-flavour in theta13, matter included
    let mut r = Rng(9);
    for _ in 0..2_000 {
        let (mut p, e) = r.point(false, false);
        p.dm21 = 0.0;
        let want = 1.0 - approx::two_flavour(p.th13, p.dm31, p.l, e, p.rho * p.ye, p.anti);
        assert!((prob::<3>(&p, e)[0][0] - want).abs() < 1e-9);
    }
}

#[test]
fn msw_resonance_energy() {
    // PDG Eq. 14.63: maximal mixing in matter when A = dm2 cos(2 theta)
    let p = Params::default();
    let e = p.dm31 * (2.0 * p.th13).cos() / (2.0 * 1e9 * KMATTER * 2.8 * 0.5);
    assert!((10.0..13.0).contains(&e), "crust resonance at {e} GeV");
    // On resonance the splitting shrinks to dm2 sin(2 theta); at that oscillation maximum P = 1
    let l = PI / 2.0 / approx::phase(p.dm31 * (2.0 * p.th13).sin(), 1.0, e);
    assert!((approx::two_flavour(p.th13, p.dm31, l, e, 1.4, false) - 1.0).abs() < 1e-12);
    assert!(approx::two_flavour(p.th13, p.dm31, l, e, 1.4, true) < 0.1);
}

#[test]
fn reactor_survival_matches_the_analytic_formula() {
    let p = Params { rho: 0.0, l: 52.5, anti: true, ..Params::default() };
    for i in 0..500 {
        let e = (1.8 + 0.0124 * i as f64) * 1e-3;
        assert!((prob::<3>(&p, e)[0][0] - approx::reactor_vacuum(&p, p.l, e)).abs() < 1e-11);
    }
}

#[test]
fn sterile_decouples_and_reduces_to_short_baseline() {
    let mut r = Rng(10);
    for _ in 0..3_000 {
        let (p, e) = r.point(false, true);
        let mut q = p;
        q.sterile = true;
        q.dm41 = r.u(0.1, 10.0);
        let (a, b) = (prob::<3>(&p, e), prob::<4>(&q, e));
        for i in 0..3 {
            for j in 0..3 {
                assert!((a[i][j] - b[i][j]).abs() < 1e-10);
            }
        }
    }
    // Near detector, dm41 dominance: 1 - 4|U|^2 (1 - |U|^2) sin^2
    let p = Params { l: 1.0, sterile: true, th24: 0.2, th14: 0.15, dm41: 1.7, ..Params::default() };
    let u = mixing::<4>(&p);
    for i in 1..100 {
        let e = 0.2 * i as f64;
        let q = prob::<4>(&p, e);
        assert!((q[1][1] - approx::sbl_survival(u[1][3].norm2(), p.dm41, 1.0, e)).abs() < 3e-3);
        assert!((q[0][0] - approx::sbl_survival(u[0][3].norm2(), p.dm41, 1.0, e)).abs() < 3e-3);
    }
}

#[test]
fn neutral_current_potential_matters_only_with_a_sterile() {
    let mut p = Params { l: 1284.9, sterile: true, th24: 0.2, th34: 0.4, ..Params::default() };
    let a = prob::<4>(&p, 2.5);
    p.yn = 0.0;
    assert!(max_diff(&a, &prob::<4>(&p, 2.5)) > 1e-3);
    p.th24 = 0.0;
    p.th34 = 0.0;
    let b = prob::<4>(&p, 2.5);
    p.yn = 0.5;
    assert!(max_diff(&b, &prob::<4>(&p, 2.5)) < 1e-12);
}

#[test]
fn resolution_damping_matches_a_numerical_average() {
    let base = Params { rho: 0.0, ..Params::default() };
    for &(e, res) in &[(1.9, 0.03), (1.9, 0.06), (0.8, 0.03), (3.0, 0.08)] {
        let (mut s, mut w) = ([0.0; 2], 0.0);
        for i in -400..=400 {
            let x = i as f64 / 100.0;
            let g = (-0.5 * x * x).exp();
            let q = prob::<3>(&base, e * (1.0 + res * x));
            s[0] += g * q[1][1];
            s[1] += g * q[0][1];
            w += g;
        }
        let q = prob::<3>(&Params { res, ..base }, e);
        assert!((q[1][1] - s[0] / w).abs() < 0.012, "Pmm {e} {res}: {} {}", q[1][1], s[0] / w);
        assert!((q[0][1] - s[1] / w).abs() < 0.002);
    }
}

#[test]
fn fast_oscillations_average_out() {
    // Fully damped: P = sum |U_ai|^2 |U_bi|^2
    let p = Params { rho: 0.0, l: 1e9, res: 0.1, ..Params::default() };
    let (q, u) = (prob::<3>(&p, 1.0), mixing::<3>(&p));
    for a in 0..3 {
        for b in 0..3 {
            let want: f64 = (0..3).map(|i| u[a][i].norm2() * u[b][i].norm2()).sum();
            assert!((q[b][a] - want).abs() < 1e-12);
        }
    }
}

// ---- published numbers -----------------------------------------------------------------------

#[test]
fn pdg_constants() {
    // PDG 2026 Eq. 14.40: 1.267 dm2[eV2] L[km] / E[GeV]
    assert!((approx::phase(1.0, 1.0, 1.0) - 1.267).abs() < 5e-4);
    // arXiv:2204.13249 Eq. 7: A = 1.52e-4 eV2 Ye rho E
    let a = 2.0 * 1e9 * KMATTER;
    assert!((a - 1.52e-4).abs() < 1e-6, "{a}");
    // PDG 2026: Jmax = 0.0333 +- 0.0007
    assert!((approx::jmax(&Params::default()) - 0.0333).abs() < 0.0007);
}

#[test]
fn pdg_approximations_track_the_exact_result() {
    // Largest absolute error of PDG 14.77 and 14.76 near the first maximum of each experiment
    for &(l, rho, lo, hi, tol_app, tol_dis) in &[
        (295.0, 2.6, 0.4, 1.2, 0.0030, 0.005),
        (810.0, 2.74, 1.2, 3.5, 0.0040, 0.007),
        (1284.9, 2.848, 1.6, 6.0, 0.0060, 0.015),
    ] {
        for ord in [1.0, -1.0] {
            for anti in [false, true] {
                for d in 0..8 {
                    let mut p = Params { l, rho, anti, dcp: d as f64 * PI / 4.0, ..Params::default() };
                    p.dm31 *= ord;
                    for i in 0..60 {
                        let e = lo + (hi - lo) * i as f64 / 59.0;
                        let q = prob::<3>(&p, e);
                        let t: f64 = approx::appearance_terms(&p, e).iter().sum();
                        assert!((q[0][1] - t).abs() < tol_app, "app L={l} E={e} {}", q[0][1] - t);
                        let m = approx::disappearance(&p, e);
                        assert!((q[1][1] - m).abs() < tol_dis, "dis L={l} E={e} {}", q[1][1] - m);
                    }
                }
            }
        }
    }
}

#[test]
fn solar_limits() {
    // Averaged vacuum: 1 - sin^2(2 th12)/2 at low energy (PDG 14.73, theta13 = 0)
    let p = Params { th13: 0.0, rho: 0.0, l: 1.5e8, res: 0.1, ..Params::default() };
    let want = 1.0 - 0.5 * (2.0 * p.th12).sin().powi(2);
    assert!((prob::<3>(&p, 1e-4)[0][0] - want).abs() < 1e-10);
    // Solar core: nu_e is almost purely nu_2 above a few MeV, so P -> sin^2 th12 (PDG 14.74)
    let core = Params { rho: 150.0, ye: 0.67, th13: 0.0, ..Params::default() };
    let m = modes(&Ham::<3>::new(&core).at(0.015));
    let top = (0..3).map(|k| m.proj[k][0][0].re).fold(0.0, f64::max);
    assert!(top > 0.95, "electron fraction of the heavier light state: {top}");
}

#[test]
fn juno_vacuum_fit_bias() {
    // arXiv:1910.12900: fitting JUNO without matter effects shifts sin^2 th12 by -1.1% and
    // dm21 by +0.19%, for rho = 2.6 g/cm^3 and L = 52.5 km
    let truth = Params { l: 52.5, rho: 2.6, anti: true, ..Params::default() };
    let es: Vec<f64> = (0..240).map(|i| (1.9 + 0.025 * i as f64) * 1e-3).collect();
    // Rough IBD-weighted reactor spectrum
    let w: Vec<f64> = es.iter().map(|e| {
        let x = e * 1e3;
        (0.87 - 0.16 * x - 0.091 * x * x).exp() * (x - 1.293) * ((x - 1.293).powi(2) - 0.261).sqrt()
    }).collect();
    let data: Vec<f64> = es.iter().map(|&e| prob::<3>(&truth, e)[0][0]).collect();
    let chi = |s12: f64, dm: f64| {
        let q = Params { th12: asin2(s12), dm21: dm, rho: 0.0, ..truth };
        es.iter().zip(&data).zip(&w).map(|((&e, d), w)| {
            w * (approx::reactor_vacuum(&q, 52.5, e) - d).powi(2) / d
        }).sum::<f64>()
    };
    let (mut s, mut d, mut hs, mut hd) = (0.308, 7.49e-5, 0.004, 2e-6);
    let mut best = chi(s, d);
    while hs > 1e-7 {
        let mut moved = false;
        for (ds, dd) in [(hs, 0.0), (-hs, 0.0), (0.0, hd), (0.0, -hd)] {
            let c = chi(s + ds, d + dd);
            if c < best {
                (best, s, d, moved) = (c, s + ds, d + dd, true);
            }
        }
        if !moved {
            hs *= 0.5;
            hd *= 0.5;
        }
    }
    let (bd, bs) = ((d / truth.dm21 - 1.0) * 100.0, (s / 0.308 - 1.0) * 100.0);
    println!("JUNO vacuum-fit bias: dm21 {bd:+.2}%  sin2th12 {bs:+.2}%");
    assert!((bd - 0.19).abs() < 0.04, "dm21 bias {bd}%");
    assert!((bs + 1.1).abs() < 0.1, "sin2 th12 bias {bs}%");
}

#[test]
fn nova_nsi_paper_degenerate_point() {
    // arXiv:2403.07266 Fig. 1: |eps_etau| = 1.8 at dcp + phase = 3 pi / 2 looks like standard
    // oscillations, with rho = 2.74, dm32 = 2.41e-3, sin^2 th23 = 0.57, dcp = 0.82 pi
    let p = Params {
        rho: 2.74, th12: 33.44f64.to_radians(), th13: 8.57f64.to_radians(), th23: asin2(0.57),
        dm21: 7.42e-5, dm31: 2.41e-3 + 7.42e-5, dcp: 0.82 * PI, ..Params::default()
    };
    let (np, ne) = (61, 100);
    let mut m = vec![0f32; np * ne];
    scan::degeneracy(&p, 1.9, 1, 2.5, ne, np, 48, &mut m);
    let at = |eps: f64, ph: f64| m[((eps / 2.5 * ne as f64).round() as usize - 1) * np
        + (ph / (2.0 * PI) * (np - 1) as f64).round() as usize];
    assert!(at(1.8, 1.5 * PI) < 0.05, "mismatch at the published point: {}", at(1.8, 1.5 * PI));
    assert!(at(1.0, 0.5 * PI) > 0.3);
    assert!(at(2.4, 1.5 * PI) > 0.3);
}

#[test]
fn near_detector_first_maximum() {
    // dm41 = 1 eV2 at 2 GeV peaks near 2.5 km
    let l = PI / 2.0 / approx::phase(1.0, 1.0, 2.0);
    assert!((l - 2.48).abs() < 0.01);
}

// ---- scans agree with the point-by-point engine ----------------------------------------------

#[test]
fn vectorised_spectrum_matches_the_scalar_engine() {
    let mut r = Rng(13);
    for i in 0..4_000 {
        let (mut p, _) = r.point(false, i % 2 == 0);
        if i % 7 == 0 {
            // Exercise the near-degenerate fallback
            p.rho = 0.0;
            p.dm21 = 10f64.powf(r.u(-14.0, -5.0));
        }
        let e: Vec<f64> = (0..11).map(|_| r.u(0.1, 10.0)).collect();
        let mut out = vec![0.0; 9 * e.len()];
        nuosc::spectrum::<3>(&p, &e, &mut out);
        for (n, &en) in e.iter().enumerate() {
            let q = prob::<3>(&p, en);
            for b in 0..3 {
                for a in 0..3 {
                    let d = (out[9 * n + 3 * b + a] - q[b][a]).abs();
                    assert!(d < 1e-9, "{d} {p:?} E={en}");
                }
            }
        }
    }
}

#[test]
fn degeneracy_interpolation_is_accurate() {
    // The map profiles delta from 8 samples; compare with a brute-force scan
    let mut r = Rng(14);
    for _ in 0..12 {
        let (mut p, _) = r.point(false, false);
        p.anti = false;
        let e = if p.l < 500.0 { 0.6 } else { 2.0 };
        let which = r.coin() as usize;
        let mut m = [0f32; 20];
        scan::degeneracy(&p, e, which, 2.0, 4, 5, 48, &mut m);
        for ie in 0..4 {
            for ip in 0..5 {
                let (eps, sum) = (0.5 * (ie + 1) as f64, PI / 2.0 * ip as f64);
                let std = [false, true].map(|a| prob::<3>(&Params { anti: a, ..p }, e)[0][1]);
                let mut best = f64::MAX;
                for d in 0..720 {
                    let dcp = PI * d as f64 / 360.0;
                    let mut c = 0.0;
                    for (k, anti) in [false, true].into_iter().enumerate() {
                        let mut q = Params { anti, dcp, ..p };
                        q.eo[which] = (eps, sum - dcp);
                        c += 0.5 * (prob::<3>(&q, e)[0][1] / std[k] - 1.0).powi(2);
                    }
                    best = best.min(c);
                }
                let (got, want) = (m[ie * 5 + ip] as f64, best.sqrt());
                assert!((got - want).abs() < 0.01 + 0.01 * want, "{got} vs {want} eps={eps} {p:?}");
            }
        }
    }
}

#[test]
fn oscillogram_matches_spectrum() {
    let mut r = Rng(11);
    for res in [0.0, 0.05] {
        let (mut p, _) = r.point(true, true);
        p.res = res;
        let e: Vec<f64> = (1..20).map(|i| 0.3 * i as f64).collect();
        let l: Vec<f64> = (0..15).map(|i| 100.0 * i as f64).collect();
        let mut o = vec![0f32; e.len() * l.len()];
        scan::oscillogram::<4>(&p, &e, &l, 1, 0, &mut o);
        for (j, &bl) in l.iter().enumerate() {
            for (i, &en) in e.iter().enumerate() {
                let q = prob::<4>(&Params { l: bl, ..p }, en)[0][1];
                assert!((o[j * e.len() + i] as f64 - q).abs() < 1e-6);
            }
        }
    }
}
