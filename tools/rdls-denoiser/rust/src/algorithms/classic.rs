//! Reference implementations of the built-in filters of the C module.
//!
//! They are bit-exact copies of rdls_filters.c (tt 1..6) and exist so that the
//! whole external chain can be verified against the built-in filters.

use super::Denoiser;
use crate::context::Context;
use crate::window::apply;

pub struct Identity;
pub struct Zero;
pub struct Average;
pub struct Median;
pub struct Rcrs;
pub struct Rcrs2;
pub struct Rcrs3;

impl Denoiser for Identity {
    fn name(&self) -> &'static str {
        "identity"
    }
    fn about(&self) -> &'static str {
        "leave the band unchanged"
    }
    fn apply(&self, band: &[i32], _ctx: &Context) -> Result<Vec<i32>, String> {
        Ok(band.to_vec())
    }
}

impl Denoiser for Zero {
    fn name(&self) -> &'static str {
        "zero"
    }
    fn about(&self) -> &'static str {
        "replace every sample by 0 (tt 6)"
    }
    fn apply(&self, band: &[i32], _ctx: &Context) -> Result<Vec<i32>, String> {
        Ok(vec![0; band.len()])
    }
}

impl Denoiser for Average {
    fn name(&self) -> &'static str {
        "average"
    }
    fn about(&self) -> &'static str {
        "weighted average, params rx ry wc wn (tt 1)"
    }
    fn apply(&self, band: &[i32], ctx: &Context) -> Result<Vec<i32>, String> {
        let (rx, ry) = ctx.radii()?;
        let (wc, wn) = (ctx.get_int("wc", 1)?, ctx.get_int("wn", 1)?);
        Ok(apply(band, ctx.width, ctx.height, rx, ry, |win, centre| {
            let c = win[centre];
            let weights = wc + wn * (win.len() as i64 - 1);
            if weights <= 0 {
                return c;
            }
            let others: i64 = win.iter().map(|&v| v as i64).sum::<i64>() - c as i64;
            let mut total = wc * c as i64 + wn * others;
            total += if total < 0 { -(weights >> 1) } else { weights >> 1 };
            (total / weights) as i32 // Rust, like C, divides towards zero
        }))
    }
}

impl Denoiser for Median {
    fn name(&self) -> &'static str {
        "median"
    }
    fn about(&self) -> &'static str {
        "median, upper median for even counts; rx ry (tt 2)"
    }
    fn apply(&self, band: &[i32], ctx: &Context) -> Result<Vec<i32>, String> {
        let (rx, ry) = ctx.radii()?;
        Ok(apply(band, ctx.width, ctx.height, rx, ry, |win, _| {
            win.sort_unstable();
            win[win.len() >> 1]
        }))
    }
}

impl Denoiser for Rcrs {
    fn name(&self) -> &'static str {
        "rcrs"
    }
    fn about(&self) -> &'static str {
        "median only if the sample is a strict extreme; rx ry (tt 3)"
    }
    fn apply(&self, band: &[i32], ctx: &Context) -> Result<Vec<i32>, String> {
        let (rx, ry) = ctx.radii()?;
        Ok(apply(band, ctx.width, ctx.height, rx, ry, |win, centre| {
            let (c, n) = (win[centre], win.len());
            if n < 2 {
                return c;
            }
            win.sort_unstable();
            if (c == win[0] && c != win[1]) || (c == win[n - 1] && c != win[n - 2]) {
                win[n >> 1]
            } else {
                c
            }
        }))
    }
}

impl Denoiser for Rcrs2 {
    fn name(&self) -> &'static str {
        "rcrs2"
    }
    fn about(&self) -> &'static str {
        "next neighbour value if the sample is an extreme; rx ry (tt 4)"
    }
    fn apply(&self, band: &[i32], ctx: &Context) -> Result<Vec<i32>, String> {
        let (rx, ry) = ctx.radii()?;
        Ok(apply(band, ctx.width, ctx.height, rx, ry, |win, centre| {
            let (c, n) = (win[centre], win.len());
            if n < 2 {
                return c;
            }
            win.sort_unstable();
            if c == win[0] {
                win[1]
            } else if c == win[n - 1] {
                win[n - 2]
            } else {
                c
            }
        }))
    }
}

impl Denoiser for Rcrs3 {
    fn name(&self) -> &'static str {
        "rcrs3"
    }
    fn about(&self) -> &'static str {
        "closest different value not crossing the median; rx ry (tt 5)"
    }
    fn apply(&self, band: &[i32], ctx: &Context) -> Result<Vec<i32>, String> {
        let (rx, ry) = ctx.radii()?;
        Ok(apply(band, ctx.width, ctx.height, rx, ry, |win, centre| {
            let (c, n) = (win[centre], win.len());
            if n < 4 {
                return c;
            }
            win.sort_unstable();
            if c == win[0] {
                let stop = if n & 1 == 1 { n / 2 } else { n / 2 - 1 };
                let mut i = 1;
                while i < stop && win[i] == win[0] {
                    i += 1;
                }
                win[i]
            } else if c == win[n - 1] {
                let stop = n / 2;
                let mut i = n - 2;
                while i > stop && win[i] == win[n - 1] {
                    i -= 1;
                }
                win[i]
            } else {
                c
            }
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    const SPIKE: [i32; 9] = [1, 2, 3, 4, 50, 6, 7, 8, 9];

    fn run(d: &dyn Denoiser, band: &[i32], w: usize, h: usize, params: &[(&str, &str)]) -> Vec<i32> {
        let params: HashMap<String, String> =
            params.iter().map(|(k, v)| (k.to_string(), v.to_string())).collect();
        let ctx = Context { width: w, height: h, level: 0, step_id: 3, forward: true, params };
        d.apply(band, &ctx).unwrap()
    }

    #[test]
    fn identity_and_zero() {
        assert_eq!(run(&Identity, &SPIKE, 3, 3, &[]), SPIKE);
        assert_eq!(run(&Zero, &SPIKE, 3, 3, &[]), [0; 9]);
    }

    #[test]
    fn median() {
        let out = run(&Median, &SPIKE, 3, 3, &[]);
        assert_eq!((out[4], out[0], out[8]), (6, 4, 9));
        assert_eq!(run(&Median, &SPIKE, 3, 3, &[("rx", "0"), ("ry", "0")]), SPIKE);
        assert_eq!(run(&Median, &SPIKE, 3, 3, &[("rx", "99"), ("ry", "99")]), [6; 9]);
    }

    #[test]
    fn average_rounds_away_from_zero_like_c() {
        assert_eq!(run(&Average, &SPIKE, 3, 3, &[])[4], 10);
        assert_eq!(run(&Average, &[-1, -1, -2], 3, 1, &[("ry", "0")])[..2], [-1, -1]);
        assert_eq!(run(&Average, &SPIKE, 3, 3, &[("wc", "0"), ("wn", "0")]), SPIKE);
    }

    #[test]
    fn rcrs_family() {
        assert_eq!(run(&Rcrs, &SPIKE, 3, 3, &[])[4], 6);
        assert_eq!(run(&Rcrs2, &SPIKE, 3, 3, &[])[4], 9);
        assert_eq!(run(&Rcrs3, &SPIKE, 3, 3, &[])[4], 9);
        let flat = [5; 9];
        for d in [&Rcrs as &dyn Denoiser, &Rcrs2, &Rcrs3] {
            assert_eq!(run(d, &flat, 3, 3, &[]), flat);
        }
    }
}
