//! Per-call context handed to every denoising algorithm.

use std::collections::HashMap;

/// What the codec told us about the band being denoised.
///
/// The samples are row-major, x runs along a row. `level` is the
/// decomposition level (0 = finest); `step_id` is the DWT step: 3/5 vertical
/// predict/update, 7/11 horizontal on the low-pass rows, 8/12 horizontal on
/// the high-pass rows. `forward` is true while encoding; the decoder repeats
/// the same call on the reconstructed samples, so an algorithm must not use
/// it to produce different results. `params` are the `--param key=value`
/// pairs of the command line.
pub struct Context {
    pub width: usize,
    pub height: usize,
    pub level: i32,
    pub step_id: i32,
    pub forward: bool,
    pub params: HashMap<String, String>,
}

impl Context {
    pub fn get_int(&self, name: &str, default: i64) -> Result<i64, String> {
        match self.params.get(name) {
            None => Ok(default),
            Some(v) => v
                .parse::<i64>()
                .map_err(|_| format!("parameter {name}={v:?} is not an integer")),
        }
    }

    /// Window radii (rx, ry) from the params `rx` and `ry` (default 1, 1).
    pub fn radii(&self) -> Result<(usize, usize), String> {
        let rx = self.get_int("rx", 1)?;
        let ry = self.get_int("ry", 1)?;
        if rx < 0 || ry < 0 {
            return Err("window radii must not be negative".into());
        }
        Ok((rx as usize, ry as usize))
    }
}
