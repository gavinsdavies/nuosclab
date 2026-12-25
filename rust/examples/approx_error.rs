//! Prints the largest error of the PDG approximations near each experiment's first maximum.
use nuosc::{approx, prob, Params};
fn main() {
    println!("experiment  appearance  relative-to-peak  disappearance");
    for (name, l, rho, lo, hi) in [
        ("T2K", 295.0, 2.6, 0.4, 1.2), ("NOvA", 810.0, 2.74, 1.2, 3.5), ("DUNE", 1284.9, 2.848, 1.6, 6.0),
    ] {
        let (mut a, mut d, mut pk) = (0.0f64, 0.0f64, 0.0f64);
        for k in 0..32 {
            let mut p = Params { l, rho, anti: k & 1 == 1, dcp: (k / 4) as f64 * std::f64::consts::FRAC_PI_4, ..Params::default() };
            if k & 2 == 2 { p.dm31 = -p.dm31; }
            for i in 0..100 {
                let e = lo + (hi - lo) * i as f64 / 99.0;
                let q = prob::<3>(&p, e);
                a = a.max((q[0][1] - approx::appearance_terms(&p, e).iter().sum::<f64>()).abs());
                d = d.max((q[1][1] - approx::disappearance(&p, e)).abs());
                pk = pk.max(q[0][1]);
            }
        }
        println!("{name:10}  {a:.4}      {:.1}%             {d:.4}", 100.0 * a / pk);
    }
}
