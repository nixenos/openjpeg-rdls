//! Protocol tests of the built binary.

use std::path::{Path, PathBuf};
use std::process::Command;

fn tmp(name: &str) -> PathBuf {
    let mut p = std::env::temp_dir();
    p.push(format!("rdls_denoise_{}_{}", std::process::id(), name));
    p
}

fn write(path: &Path, v: &[i32]) {
    std::fs::write(path, v.iter().flat_map(|x| x.to_ne_bytes()).collect::<Vec<u8>>()).unwrap();
}

fn read(path: &Path) -> Vec<i32> {
    std::fs::read(path)
        .unwrap()
        .chunks_exact(4)
        .map(|c| i32::from_ne_bytes([c[0], c[1], c[2], c[3]]))
        .collect()
}

fn run(extra: &[&str], raw: &Path, w: &str, h: &str, depth: &str) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_rdls-denoise"))
        .args(extra)
        .args([raw.to_str().unwrap(), "x.descr", w, h, depth, "1", "0", "3", "1"])
        .output()
        .unwrap()
}

#[test]
fn median_in_place() {
    let raw = tmp("median");
    write(&raw, &[1, 2, 3, 4, 50, 6, 7, 8, 9]);
    let out = run(&["--algo", "median"], &raw, "3", "3", "1");
    assert!(out.status.success());
    assert_eq!(read(&raw)[4], 6);
    assert!(!PathBuf::from(format!("{}.tmp", raw.display())).exists());
    std::fs::remove_file(raw).unwrap();
}

#[test]
fn params_in_both_spellings() {
    let raw = tmp("params");
    write(&raw, &[1, 2, 3, 4, 50, 6, 7, 8, 9]);
    let out = run(&["--algo=median", "--param=rx=0", "--param", "ry=0"], &raw, "3", "3", "1");
    assert!(out.status.success());
    assert_eq!(read(&raw), [1, 2, 3, 4, 50, 6, 7, 8, 9]);
    std::fs::remove_file(raw).unwrap();
}

#[test]
fn errors_use_distinct_exit_codes_and_keep_the_file() {
    let raw = tmp("errors");
    write(&raw, &[1, 2, 3]);
    assert_eq!(run(&["--algo", "median"], &raw, "3", "3", "1").status.code(), Some(1));
    assert_eq!(run(&["--algo", "nope"], &raw, "3", "1", "1").status.code(), Some(2));
    assert_eq!(run(&["--algo", "median"], &raw, "3", "1", "2").status.code(), Some(2));
    assert_eq!(run(&["--param", "rx"], &raw, "3", "1", "1").status.code(), Some(2));
    assert_eq!(run(&["--algo", "median", "--param", "rx=a"], &raw, "3", "1", "1").status.code(), Some(1));
    assert_eq!(read(&raw), [1, 2, 3]);
    std::fs::remove_file(raw).unwrap();
}

#[test]
fn list_names_the_algorithms() {
    let out = Command::new(env!("CARGO_BIN_EXE_rdls-denoise")).arg("--list").output().unwrap();
    let text = String::from_utf8(out.stdout).unwrap();
    for name in ["identity", "zero", "average", "median", "rcrs", "rcrs2", "rcrs3", "tmedian"] {
        assert!(text.contains(name), "{name} missing");
    }
}
