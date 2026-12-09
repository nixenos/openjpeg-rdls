//! Reading and writing the raw band files exchanged with the codec.
//!
//! A band file is width*height int32 values in native byte order (little-endian
//! on every platform OpenJPEG runs on), row-major, no header.

use std::fs;

pub fn read_band(path: &str, width: usize, height: usize) -> Result<Vec<i32>, String> {
    let bytes = fs::read(path).map_err(|e| format!("{path}: {e}"))?;
    let expected = width * height * 4;
    if bytes.len() != expected {
        return Err(format!(
            "{path}: {} bytes, expected {expected} for a {width}x{height} band",
            bytes.len()
        ));
    }
    Ok(bytes
        .chunks_exact(4)
        .map(|c| i32::from_ne_bytes([c[0], c[1], c[2], c[3]]))
        .collect())
}

pub fn write_band(path: &str, band: &[i32]) -> Result<(), String> {
    let bytes: Vec<u8> = band.iter().flat_map(|v| v.to_ne_bytes()).collect();
    // write-then-rename: the codec never sees a half-written file
    let tmp = format!("{path}.tmp");
    fs::write(&tmp, bytes).map_err(|e| format!("{tmp}: {e}"))?;
    fs::rename(&tmp, path).map_err(|e| format!("{path}: {e}"))
}
