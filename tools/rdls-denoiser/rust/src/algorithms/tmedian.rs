//! Template for a new algorithm: median replacement above a threshold.
//!
//! Copy this file, change `apply`, declare the module in `mod.rs` and add it
//! to `registry()`. See the rules at the top of `mod.rs`.

use super::Denoiser;
use crate::context::Context;
use crate::window::apply;

pub struct TMedian;

impl Denoiser for TMedian {
    fn name(&self) -> &'static str {
        "tmedian"
    }
    fn about(&self) -> &'static str {
        "median if |sample - median| > t, else keep; rx ry t"
    }
    fn apply(&self, band: &[i32], ctx: &Context) -> Result<Vec<i32>, String> {
        let (rx, ry) = ctx.radii()?;
        let t = ctx.get_int("t", 8)?;
        Ok(apply(band, ctx.width, ctx.height, rx, ry, |win, centre| {
            let c = win[centre];
            win.sort_unstable();
            let m = win[win.len() >> 1];
            if (c as i64 - m as i64).abs() > t {
                m
            } else {
                c
            }
        }))
    }
}
