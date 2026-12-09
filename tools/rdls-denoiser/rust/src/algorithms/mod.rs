//! Algorithm registry.
//!
//! An algorithm implements [`Denoiser`]: `apply` returns the denoised version
//! of `band` (width*height samples, row-major). To add one, put it in its own
//! module (see `tmedian.rs`), declare the module below and add it to
//! [`registry`].
//!
//! Rules: integer arithmetic only (floating point can differ between the
//! encoding and the decoding machine, and then the image is not recovered
//! exactly); deterministic (the result depends only on the band and the
//! context); exactly width*height values returned.

pub mod classic;
pub mod tmedian;

use crate::context::Context;

pub trait Denoiser {
    fn name(&self) -> &'static str;
    fn about(&self) -> &'static str;
    fn apply(&self, band: &[i32], ctx: &Context) -> Result<Vec<i32>, String>;
}

pub fn registry() -> Vec<Box<dyn Denoiser>> {
    vec![
        Box::new(classic::Identity),
        Box::new(classic::Zero),
        Box::new(classic::Average),
        Box::new(classic::Median),
        Box::new(classic::Rcrs),
        Box::new(classic::Rcrs2),
        Box::new(classic::Rcrs3),
        Box::new(tmedian::TMedian),
    ]
}

pub fn find(name: &str) -> Result<Box<dyn Denoiser>, String> {
    let mut all = registry();
    match all.iter().position(|d| d.name() == name) {
        Some(i) => Ok(all.swap_remove(i)),
        None => {
            let mut names: Vec<_> = all.iter().map(|d| d.name()).collect();
            names.sort();
            Err(format!("unknown algorithm {name:?} (known: {})", names.join(", ")))
        }
    }
}
