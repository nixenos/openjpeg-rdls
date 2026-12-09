//! Command line of the external denoiser, see ../README.md for the protocol.

use crate::algorithms;
use crate::context::Context;
use crate::rawio;
use std::collections::HashMap;

const USAGE_ERROR: i32 = 2;
const RUN_ERROR: i32 = 1;

const USAGE: &str = "usage: rdls-denoise [--algo NAME] [--param KEY=VALUE]... [-v] \
RAW DESCR WIDTH HEIGHT DEPTH FWD LEVEL STEP_ID [FLAG]\n       rdls-denoise --list";

struct Args {
    algo: String,
    params: HashMap<String, String>,
    verbose: bool,
    list: bool,
    positional: Vec<String>,
}

fn parse(args: &[String]) -> Result<Args, String> {
    let mut a = Args {
        algo: "identity".into(),
        params: HashMap::new(),
        verbose: false,
        list: false,
        positional: Vec::new(),
    };
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        let (opt, inline) = match arg.split_once('=') {
            Some((o, v)) if o.starts_with("--") => (o, Some(v.to_string())),
            _ => (arg.as_str(), None),
        };
        let mut value = |name: &str| {
            inline
                .clone()
                .or_else(|| it.next().cloned())
                .ok_or_else(|| format!("{name} needs a value"))
        };
        match opt {
            "--algo" => a.algo = value("--algo")?,
            "--param" => {
                let v = value("--param")?;
                match v.split_once('=') {
                    Some((k, val)) if !k.is_empty() => {
                        a.params.insert(k.to_string(), val.to_string());
                    }
                    _ => return Err(format!("--param expects KEY=VALUE, got {v:?}")),
                }
            }
            "--list" => a.list = true,
            "-v" | "--verbose" => a.verbose = true,
            _ => a.positional.push(arg.clone()),
        }
    }
    Ok(a)
}

fn number<T: std::str::FromStr>(s: &str, what: &str) -> Result<T, String> {
    s.parse().map_err(|_| format!("{what} must be a number, got {s:?}"))
}

/// Runs the program; returns the process exit code.
pub fn run(args: &[String]) -> i32 {
    let a = match parse(args) {
        Ok(a) => a,
        Err(e) => {
            eprintln!("rdls-denoise: {e}\n{USAGE}");
            return USAGE_ERROR;
        }
    };
    if a.list {
        let mut all = algorithms::registry();
        all.sort_by_key(|d| d.name());
        for d in all {
            println!("{:<10} {}", d.name(), d.about());
        }
        return 0;
    }
    if a.positional.len() < 8 || a.positional.len() > 9 {
        eprintln!("rdls-denoise: expected RAW DESCR WIDTH HEIGHT DEPTH FWD LEVEL STEP_ID [FLAG]\n{USAGE}");
        return USAGE_ERROR;
    }
    let p = &a.positional;
    let setup = || -> Result<(Box<dyn algorithms::Denoiser>, Context), String> {
        let depth: usize = number(&p[4], "DEPTH")?;
        if depth != 1 {
            return Err("only 2D bands are supported (depth must be 1)".into());
        }
        let ctx = Context {
            width: number(&p[2], "WIDTH")?,
            height: number(&p[3], "HEIGHT")?,
            forward: number::<i32>(&p[5], "FWD")? != 0,
            level: number(&p[6], "LEVEL")?,
            step_id: number(&p[7], "STEP_ID")?,
            params: a.params.clone(),
        };
        Ok((algorithms::find(&a.algo)?, ctx))
    };
    let (algo, ctx) = match setup() {
        Ok(v) => v,
        Err(e) => {
            eprintln!("rdls-denoise: {e}");
            return USAGE_ERROR;
        }
    };

    let result = rawio::read_band(&p[0], ctx.width, ctx.height).and_then(|band| {
        let out = algo.apply(&band, &ctx)?;
        if out.len() != band.len() {
            return Err(format!(
                "{} returned {} samples, expected {}",
                a.algo,
                out.len(),
                band.len()
            ));
        }
        rawio::write_band(&p[0], &out)?;
        Ok((band, out))
    });
    match result {
        Ok((band, out)) => {
            if a.verbose {
                let changed = band.iter().zip(&out).filter(|(x, y)| x != y).count();
                eprintln!(
                    "rdls-denoise: {} level {} step {} {}x{}: {}/{} samples changed",
                    a.algo, ctx.level, ctx.step_id, ctx.width, ctx.height, changed, band.len()
                );
            }
            0
        }
        Err(e) => {
            eprintln!("rdls-denoise: {e}");
            RUN_ERROR
        }
    }
}
