//! Helper for neighbourhood filters.

/// Calls `f(window, centre)` for every sample and collects the results.
///
/// The window holds the (2*rx+1) x (2*ry+1) neighbourhood clipped to the band
/// (so it is smaller at the borders), row by row; `window[centre]` is the
/// sample itself. `f` may reorder the window.
pub fn apply<F>(band: &[i32], width: usize, height: usize, rx: usize, ry: usize, mut f: F) -> Vec<i32>
where
    F: FnMut(&mut [i32], usize) -> i32,
{
    let mut out = vec![0i32; width * height];
    if width == 0 || height == 0 {
        return out;
    }
    let (rx, ry) = (rx.min(width), ry.min(height));
    let mut win: Vec<i32> = Vec::with_capacity((2 * rx + 1) * (2 * ry + 1));
    for y in 0..height {
        let (y0, y1) = (y.saturating_sub(ry), (y + ry).min(height - 1));
        for x in 0..width {
            let (x0, x1) = (x.saturating_sub(rx), (x + rx).min(width - 1));
            win.clear();
            for yy in y0..=y1 {
                win.extend_from_slice(&band[yy * width + x0..=yy * width + x1]);
            }
            let centre = (y - y0) * (x1 - x0 + 1) + (x - x0);
            out[y * width + x] = f(&mut win, centre);
        }
    }
    out
}
