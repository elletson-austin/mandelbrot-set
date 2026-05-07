use crate::mandelbrot::{mandelframe, perturbation_frame};

use rug::Float;
use image::{ImageBuffer, Rgb};


fn hsv_to_rgb(h: f64, s: f64, v: f64) -> (u8, u8, u8) {                                                                                            
      let c: f64 = v * s;
      let x: f64 = c * (1.0 - ((h / 60.0) % 2.0 - 1.0).abs());                                                                                            
      let m: f64 = v - c;                                                                                                                                 
      let (r, g, b) = match h as u32 {
          0..=59    => (c, x, 0.0),                                                                                                                  
          60..=119  => (x, c, 0.0),
          120..=179 => (0.0, c, x),                                                                                                                  
          180..=239 => (0.0, x, c),
          240..=299 => (x, 0.0, c),                                                                                                                  
          _         => (c, 0.0, x),                                                                                                                  
      };
      (((r + m) * 255.0) as u8, ((g + m) * 255.0) as u8, ((b + m) * 255.0) as u8)                                                                    
  }                                                                                                                                                  


fn cmap(iter: u32, wrap: u32, max_iter: u32) -> Rgb<u8> {                                                                                                 
    if iter == max_iter {
        return Rgb([0, 0, 0]); // inside the set = black
    }                                                                                                                                              
    let t: f64 = iter as f64 / wrap as f64;
    let hue: f64 = (t * 720.0) % 360.0; // two full color cycles for more bands                                                                         
    let (r, g, b) = hsv_to_rgb(hue, 1.0, 1.0);                                                                                                     
    Rgb([r, g, b])
}

pub fn render_zoom(
    x0: f64,
    x1: f64,
    y0: f64, 
    y1: f64, 
    x_center: &str, 
    y_center: &str, 
    x_res: u64, 
    y_res: u64,
    num_frames: i32,
    zoom_coef: f64,) {

    let bounds: Vec<(Float, Float, Float, Float, PrecType)> = make_bounds(
        x0, 
        x1, 
        y0, 
        y1, 
        x_res, 
        x_center, 
        y_center, 
        zoom_coef, 
        num_frames);
    
    for frame in 0..num_frames {

        let bound: &(Float, Float, Float, Float, PrecType) = &bounds[frame as usize];
        let x0: &Float = &bound.0;
        let x1: &Float = &bound.1;
        let y0: &Float = &bound.2;
        let y1: &Float = &bound.3;
        let prectype: PrecType = bound.4;
        let bits: u32 = prectype.bits();
        let max_iter: u32 = max_iterations(Float::with_val(bits, x1.clone() - x0.clone()));

        let grid: Vec<Vec<u32>> = match prectype {
            PrecType::F64 => mandelframe(
                x0.to_f64(),
                x1.to_f64(),
                y0.to_f64(),
                y1.to_f64(),
                x_res,
                y_res,
                max_iter),
            PrecType::AP(bits) => perturbation_frame(
                x0,
                x1,
                y0,
                y1,
                x_res,
                y_res,
                max_iter,
                bits,
            )
            };

        let cmap_grid: Vec<Vec<Rgb<u8>>> = grid
            .into_iter()
            .map(|y_vec| {
                y_vec
                    .into_iter()
                    .map(|x| {cmap(x, 32, max_iter)})
                    .collect()
            }).collect();
        
        let flat: Vec<u8>  = cmap_grid
            .into_iter()
            .flatten()
            .flat_map(|Rgb(px) | px)
            .collect();

        let img: Option<ImageBuffer<Rgb<u8>, Vec<u8>>> = ImageBuffer::from_raw(x_res as u32, y_res as u32, flat);
        match img {
            Some(img) => img.save(format!("frame_{:04}.png", frame)).unwrap(),
            None => panic!("check yo shit"),
            }
        }
    }

fn make_bounds(
    x0: f64,
    x1: f64,
    y0: f64,
    y1: f64,
    x_res: u64, // used for bit_precision call
    x_center: &str,
    y_center: &str,
    zoom: f64,
    num_frames: i32)-> Vec<(Float, Float, Float, Float, PrecType)> { 

    let _x0: Float = Float::with_val(512, x0);
    let _x1: Float = Float::with_val(512, x1);
    let _y0: Float = Float::with_val(512, y0);
    let _y1: Float = Float::with_val(512, y1);

    let bits: Vec<PrecType> = (0..num_frames)
        .map(|x| {
            bit_precision(Float::with_val(512, (_x1.clone() - _x0.clone())* zoom.powi(x)), x_res)
        })
        .collect();

    let x_cen: Float = Float::with_val(bits[bits.len()-1].bits(), Float::parse(x_center).unwrap());
    let y_cen: Float = Float::with_val(bits[bits.len()-1].bits(), Float::parse(y_center).unwrap());
    bits
        .into_iter()
        .enumerate()
        .map(|(idx, prec)| {
            let bits: u32 = prec.bits();
            let power = zoom.powi(idx as i32);
            (
            Float::with_val(bits, x_cen.clone() - (x_cen.clone() - _x0.clone()) * power),
            Float::with_val(bits, (_x1.clone() - x_cen.clone()) * power + x_cen.clone()),
            Float::with_val(bits, y_cen.clone() - (y_cen.clone() - _y0.clone()) * power),
            Float::with_val(bits, (_y1.clone() - y_cen.clone()) * power + y_cen.clone()),
            prec,
            )
        })
        .collect()
    }


#[derive(Clone, Copy)]
enum PrecType {
    F64,
    AP(u32), // Arbitrary Precision
}


impl PrecType {
    fn bits(self) -> u32 {
        match self {
            PrecType::F64 => 64,
            PrecType::AP(bits) => bits,
        }
    }
}


fn max_iterations(width: Float) -> u32 {
    50 * (-width.log2()).to_u32_saturating().unwrap_or(100) + 100
}

fn bit_precision(width: Float, res: u64) -> PrecType { 
    let guard: u32 = 32;
    let bits = (Float::with_val(1024, res/ width)
        .log2()
        .ceil()
        .to_u32_saturating())
        .unwrap_or(0);
    let bits = bits.saturating_add(guard);
    if bits <= 64 {
        return PrecType::F64
    }
    else {
        PrecType::AP(bits)
    }
}