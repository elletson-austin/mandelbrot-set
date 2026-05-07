mod render;
mod mandelbrot;
use crate::render::render_zoom;

fn main() {
    render_zoom(
        -2.0, 
         1.0, 
        -1.5, 
         1.5, 
        "-0.743643887037151", 
        "0.131825904295339", 
        2160, 
        1600, 
        600, 
        0.97);
}
