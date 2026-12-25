//! Quick timings: cargo run --release --example bench
use nuosc::linalg::{eig3, eigvals3, jacobi, sincos};
use nuosc::{modes, scan, spectrum, Ham, Params};
use std::hint::black_box;
use std::time::Instant;

fn time(name: &str, n: usize, mut f: impl FnMut(usize)) {
    let mut best = f64::MAX;
    for _ in 0..7 {
        let t = Instant::now();
        for i in 0..n {
            f(i);
        }
        best = best.min(t.elapsed().as_secs_f64() / n as f64);
    }
    println!("{name:34} {:9.1} ns", best * 1e9);
}

fn main() {
    let p = Params::default();
    let h = Ham::<3>::new(&p);
    let e: Vec<f64> = (0..1000).map(|i| 0.5 + 0.005 * i as f64).collect();
    time("acos", 1000, |i| { black_box(black_box(e[i] * 0.15).acos()); });
    time("sincos", 1000, |i| { black_box(sincos(black_box(e[i]))); });
    time("std sin_cos", 1000, |i| { black_box(black_box(e[i]).sin_cos()); });
    time("hamiltonian", 1000, |i| { black_box(h.at(black_box(e[i]))); });
    time("eigenvalues", 1000, |i| {
        let m = h.at(e[i]);
        black_box(eigvals3(m[0][0].re, m[1][1].re, -m[0][0].re - m[1][1].re, m[0][1], m[0][2], m[1][2]));
    });
    time("eigensystem, closed form", 1000, |i| { black_box(eig3(&h.at(e[i]))); });
    time("eigensystem, Jacobi", 1000, |i| { black_box(jacobi(&h.at(e[i]))); });
    let ms: Vec<_> = e.iter().map(|&x| modes(&h.at(x))).collect();
    time("probability matrix from modes", 1000, |i| { black_box(ms[i].prob(p.l, 0.0)); });
    let mut out = vec![0.0; 9000];
    time("full spectrum, per energy x1000", 20, |_| spectrum::<3>(&p, &e, &mut out));
    let mut m = vec![0f32; 90 * 91];
    time("degeneracy map 90 x 91 x 24", 1, |_| scan::degeneracy(&p, 1.9, 1, 2.5, 90, 91, 24, &mut m));
}
