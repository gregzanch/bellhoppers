//! Command line front end: `bellhoppers [--3d] [--gpu] [--threads N] <file root>`
//! reads `<root>.env` like `bellhop.exe` / `bellhop3d.exe` and writes `.shd`, `.ray` or `.arr`.

use bellhoppers::{Backend, Environment, RunOptions};
use std::time::Instant;

fn main() {
    let mut three_d = false;
    let mut opts = RunOptions::default();
    let mut root: Option<String> = None;
    let mut quiet = false;
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--3d" | "-3" => three_d = true,
            "--gpu" => opts.backend = Backend::Gpu,
            "--auto" => opts.backend = Backend::Auto,
            "--cpu" => opts.backend = Backend::Cpu,
            "--quiet" | "-q" => quiet = true,
            "--threads" | "-j" => {
                opts.threads = args.next().and_then(|v| v.parse().ok());
            }
            "--help" | "-h" => {
                println!("usage: bellhoppers [--3d] [--gpu | --auto | --cpu] [--threads N] [--quiet] <file root>");
                return;
            }
            _ => root = Some(a),
        }
    }
    let Some(root) = root else {
        eprintln!("usage: bellhoppers [--3d] [--gpu | --auto | --cpu] [--threads N] [--quiet] <file root>");
        std::process::exit(2);
    };
    let root = root.strip_suffix(".env").unwrap_or(&root).to_string();

    let t0 = Instant::now();
    let env = match if three_d { Environment::from_files_3d(&root) } else { Environment::from_files(&root) } {
        Ok(e) => e,
        Err(e) => {
            eprintln!("bellhoppers: {e}");
            std::process::exit(1);
        }
    };
    let t1 = Instant::now();
    let out = match bellhoppers::run(&env, &opts) {
        Ok(o) => o,
        Err(e) => {
            eprintln!("bellhoppers: {e}");
            std::process::exit(1);
        }
    };
    let t2 = Instant::now();
    match bellhoppers::write_output(&root, &env, &out) {
        Ok(p) => {
            if !quiet {
                eprintln!(
                    "bellhoppers: read {:.3} s, run {:.3} s, wrote {}",
                    (t1 - t0).as_secs_f64(),
                    (t2 - t1).as_secs_f64(),
                    p.display()
                );
            }
        }
        Err(e) => {
            eprintln!("bellhoppers: {e}");
            std::process::exit(1);
        }
    }
}
