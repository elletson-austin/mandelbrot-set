use rayon::prelude::*;
use rug::Float;

fn mandelbrot(x: f64, y: f64, max_iter: u32) -> u32 {
    
    let mut z: [f64;2] = [0.0_f64, 0.0_f64];
    let c: [f64; 2] = [x, y];

    for iter in 0..max_iter {
        if z[0].powi(2) + z[1].powi(2) >= 4.0 {
            return iter;
        }
        let x_temp = z[0].powi(2) - z[1].powi(2) + c[0];
        z[1] = 2.0 * z[0] * z[1] + c[1];
        z[0] = x_temp;
    }
    max_iter
}


pub fn mandelframe(
    x0: f64, 
    x1: f64, 
    y0: f64, 
    y1: f64, 
    x_res: u64, 
    y_res: u64, 
    max_iter: u32) -> Vec<Vec<u32>> {

    let x_vals: Vec<f64> = (0..x_res)
        .map(|x| {x0 + (x1-x0) * (x as f64) / (x_res as f64)})
        .collect();

    let y_vals: Vec<f64> = (0..y_res)
        .map(|y: u64| {y0 + (y1-y0) * (y as f64) / (y_res as f64)})
        .collect();

    y_vals
        .into_par_iter()
        .map(|y| {
            x_vals
                .iter()
                .copied()
                .map(|x| {mandelbrot(x, y, max_iter)})
                .collect()})
        .collect()
}


fn ap_orbit(x: Float, y: Float, max_iter: u32, precision: u32) -> Vec<(f64, f64)> {

    let mut apo: Vec<(Float, Float)> = vec![];

    let mut z: [Float; 2]= [Float::with_val(precision, 0.0), Float::with_val(precision, 0.0)];
    let c: [Float; 2] = [x,y];

    for _ in 0..max_iter {
        apo.push((z[0].clone(), z[1].clone()));
        let z0_sqrd: Float = Float::with_val(precision, &z[0] * &z[0]);
        let z1_sqrd: Float = Float::with_val(precision, &z[1] * &z[1]);
        if z0_sqrd.clone() + z1_sqrd.clone() >= 4.0 { break }

        let x_temp = z0_sqrd - z1_sqrd + c[0].clone();
        z[1] = 2.0 * z[0].to_owned() * z[1].to_owned() + c[1].clone();
        z[0] = x_temp;
    }

    apo
        .into_iter()
        .map(|x: (Float, Float)| {
            (x.0.to_f64(), x.1.to_f64())
        })
        .collect()
}


fn perturbation_orbit(
    delta_re: f64,
    delta_im: f64,
    max_iter: u32,
    apo: &[(f64, f64)]) -> u32 {

    let mut eps_re: f64 = 0.0;
    let mut eps_im: f64 = 0.0;
    let mut ref_idx: usize = 0;

    for iter in 0..max_iter {
        let (zr, zi) = apo[ref_idx];
        let z_re = zr + eps_re;
        let z_im = zi + eps_im;

        if z_re * z_re + z_im * z_im >= 4.0 {
            return iter;
        }

        let new_re: f64 = 2.0 * (zr * eps_re - zi * eps_im)
                   + (eps_re * eps_re - eps_im * eps_im)
                   + delta_re;
        let new_im: f64 = 2.0 * (zr * eps_im + zi * eps_re)
                   + 2.0 * eps_re * eps_im
                   + delta_im;
        ref_idx += 1;

        let exhausted: bool = ref_idx >= apo.len();
        let (z_next_re, z_next_im): (f64, f64) = if !exhausted {
            let (zr_n, zi_n): (f64, f64) = apo[ref_idx];
            (zr_n + new_re, zi_n + new_im)
        } else {
            // Reference ran out: take one direct f64 step to get z_{n+1}.
            // Z_0 = 0 means apo[1] = C; so c ≈ apo[1] + δ in f64.
            let (cr, ci): (f64, f64) = apo[1];
            let zsq_re: f64 = z_re * z_re - z_im * z_im;
            let zsq_im: f64 = 2.0 * z_re * z_im;
            (zsq_re + cr + delta_re, zsq_im + ci + delta_im)
        };

        let z_mag2: f64 = z_next_re * z_next_re + z_next_im * z_next_im;
        let eps_mag2: f64 = new_re * new_re + new_im * new_im;

        if exhausted || z_mag2 < eps_mag2 {
            eps_re = z_next_re;
            eps_im = z_next_im;
            ref_idx = 0;
        } else {
            eps_re = new_re;
            eps_im = new_im;
        }
    }
    max_iter
}


pub fn perturbation_frame(
    x0: &Float,
    x1: &Float,
    y0: &Float,
    y1: &Float,
    x_res: u64,
    y_res: u64,
    max_iter: u32,
    precision: u32) -> Vec<Vec<u32>> {

    let x_d: Float = Float::with_val(precision, x1.clone() - x0.clone());
    let y_d: Float = Float::with_val(precision, y1.clone() - y0.clone());

    let x_half: Float = Float::with_val(precision, x0.clone() + (x_d.clone()/2));
    let y_half: Float = Float::with_val(precision, y0.clone() + (y_d.clone()/2));

    let apo: Vec<(f64, f64)> = ap_orbit(x_half, y_half, max_iter, precision);

    let x_vals: Vec<f64> = (0..x_res)
        .map(|x| {x_d.to_f64() * (x as f64 / x_res as f64 - 0.5)})
        .collect();

    let y_vals: Vec<f64> = (0..y_res)
        .map(|y: u64| {y_d.to_f64() * (y as f64 / y_res as f64 - 0.5)})
        .collect();

    y_vals
        .into_par_iter()
        .map(|y| {
            x_vals
                .to_owned()
                .into_iter()
                .map(|x| {
                    perturbation_orbit(x, y, max_iter, &apo)
                })
                .collect()
        })
        .collect()
}