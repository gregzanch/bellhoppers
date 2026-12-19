//! Runs a selection of the Acoustics Toolbox's own test cases (in `at/tests`) and compares
//! the results with samples of what the Fortran BELLHOP / BELLHOP3D produce for them
//! (`tests/reference`, regenerated with `tests/make_reference.py`).

use bellhoppers::{Environment, Output, RunOptions};
use std::path::{Path, PathBuf};

fn repo() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn numbers(line: &str) -> Vec<f64> {
    line.split_whitespace().map(|t| t.parse::<f64>().expect("number in reference file")).collect()
}

/// Compares one case with its reference; returns a description of every mismatch.
fn check(kind: &str, case: &str, opts: &RunOptions) -> Vec<String> {
    let root = repo();
    let env_root = if kind == "3d" { root.join("at/tests/Bellhop3DTests").join(case) } else { root.join("at/tests").join(case) };
    let reference = std::fs::read_to_string(root.join("tests/reference").join(format!("{kind}_{}.ref", case.replace('/', "_"))))
        .expect("reference file");
    let env = if kind == "3d" { Environment::from_files_3d(&env_root) } else { Environment::from_files(&env_root) };
    let env = match env {
        Ok(e) => e,
        Err(e) => return vec![format!("{case}: cannot read the environment: {e}")],
    };
    let out = match bellhoppers::run(&env, opts) {
        Ok(o) => o,
        Err(e) => return vec![format!("{case}: run failed: {e}")],
    };

    let mut lines = reference.lines();
    let head: Vec<&str> = lines.next().unwrap().split_whitespace().collect();
    let mut bad = Vec::new();
    match (head[0], &out) {
        ("field", Output::Field(f)) => {
            let n: usize = head[1].parse().unwrap();
            let pmax: f64 = head[2].parse().unwrap();
            if f.pressure.len() != n {
                return vec![format!("{case}: field has {} points, reference {n}", f.pressure.len())];
            }
            let mut worst = 0.0f64;
            for l in lines {
                let v = numbers(l);
                let p = f.pressure[v[0] as usize];
                let d = ((p.re as f64 - v[1]).powi(2) + (p.im as f64 - v[2]).powi(2)).sqrt();
                worst = worst.max(d / pmax);
            }
            // the Fortran code sums the field in single precision; the difference to the
            // double precision sums here stays below a few parts in a million of the peak
            if !(worst < 3.0e-5) {
                bad.push(format!("{case}: pressure differs from the reference by {worst:.2e} of the peak"));
            }
        }
        ("rays", Output::Rays(r)) | ("rays", Output::Eigenrays(r)) => {
            let n: usize = head[1].parse().unwrap();
            if r.len() != n {
                return vec![format!("{case}: {} rays, reference {n}", r.len())];
            }
            for l in lines {
                let v = numbers(l);
                let ray = &r[v[0] as usize];
                let last = ray.points[ray.points.len() - 1];
                let ncoord = v.len() - 4;
                let dist = (0..ncoord).map(|k| (last[k] - v[4 + k]).abs()).fold(0.0, f64::max);
                if ray.points.len() != v[1] as usize || ray.num_top_bnc != v[2] as i32 || ray.num_bot_bnc != v[3] as i32 || !(dist < 1.0e-3) {
                    bad.push(format!(
                        "{case}: ray {} has {} points, {}/{} bounces and ends {dist:.2e} m from the reference ({} points, {}/{} bounces)",
                        v[0], ray.points.len(), ray.num_top_bnc, ray.num_bot_bnc, v[1], v[2], v[3]
                    ));
                }
            }
        }
        ("arrivals", Output::Arrivals(a)) => {
            let n: usize = head[1].parse().unwrap();
            if a.arr.len() != n {
                return vec![format!("{case}: {} receivers, reference {n}", a.arr.len())];
            }
            for l in lines {
                let v = numbers(l);
                let list = &a.arr[v[0] as usize];
                if list.len() != v[1] as usize {
                    bad.push(format!("{case}: receiver {} has {} arrivals, reference {}", v[0], list.len(), v[1]));
                    continue;
                }
                if let Some(s) = list.iter().max_by(|x, y| x.a.partial_cmp(&y.a).unwrap()) {
                    if !((s.a as f64 - v[2]).abs() <= 1.0e-4 * v[2].abs()) || !((s.delay.re as f64 - v[3]).abs() < 1.0e-5) {
                        bad.push(format!("{case}: strongest arrival at receiver {} is ({}, {} s), reference ({}, {} s)", v[0], s.a, s.delay.re, v[2], v[3]));
                    }
                }
            }
        }
        (k, _) => bad.push(format!("{case}: the run did not produce the kind of output of the reference ({k})")),
    }
    bad
}

fn cases() -> Vec<(String, String)> {
    let text = std::fs::read_to_string(repo().join("tests/reference/cases.txt")).expect("cases.txt");
    text.lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| {
            let mut it = l.split_whitespace();
            (it.next().unwrap().to_string(), it.next().unwrap().to_string())
        })
        .collect()
}

fn have_toolbox_tests() -> bool {
    Path::new(&repo().join("at/tests/Munk/MunkB_Coh.env")).exists()
}

#[test]
fn matches_fortran_reference() {
    if !have_toolbox_tests() {
        eprintln!("at/tests is not available; skipping");
        return;
    }
    let mut bad = Vec::new();
    for (kind, case) in cases() {
        bad.extend(check(&kind, &case, &RunOptions::default()));
    }
    assert!(bad.is_empty(), "\n{}", bad.join("\n"));
}

/// The result may not depend on the number of worker threads beyond roundoff.
#[test]
fn single_thread_matches_reference() {
    if !have_toolbox_tests() {
        return;
    }
    let opts = RunOptions { threads: Some(1), ..Default::default() };
    let mut bad = Vec::new();
    for (kind, case) in [("2d", "Munk/MunkB_gb"), ("2d", "Munk/MunkB_Arr"), ("3d", "free/freeBhat")] {
        bad.extend(check(kind, case, &opts));
    }
    assert!(bad.is_empty(), "\n{}", bad.join("\n"));
}

/// The GPU backend against the same references (skipped when no adapter is available).
#[cfg(feature = "gpu")]
#[test]
fn gpu_matches_reference() {
    if !have_toolbox_tests() {
        return;
    }
    if bellhoppers::gpu::GpuContext::global().is_err() {
        eprintln!("no GPU adapter; skipping");
        return;
    }
    let gpu = RunOptions { backend: bellhoppers::Backend::Gpu, ..Default::default() };
    // MunkB_Coh uses ray-centered beams, which the GPU path does not cover: Auto falls back to the CPU
    let auto = RunOptions { backend: bellhoppers::Backend::Auto, ..Default::default() };
    let mut bad = Vec::new();
    for (kind, case, opts) in [
        ("2d", "Munk/MunkB_gb", &gpu),
        ("2d", "Munk/MunkB_Inc", &gpu),
        ("2d", "Dickins/DickinsB", &gpu),
        ("2d", "calib/calibB", &gpu),
        ("2d", "halfspace/lower_halfB", &gpu),
        ("2d", "Munk/MunkB_Coh", &auto),
    ] {
        // single precision on the GPU: allow a little more than on the CPU
        for b in check(kind, case, opts) {
            let frac: f64 = b.split("by ").nth(1).and_then(|s| s.split(' ').next()).and_then(|s| s.parse().ok()).unwrap_or(1.0);
            if frac > 1.0e-3 {
                bad.push(b);
            }
        }
    }
    assert!(bad.is_empty(), "\n{}", bad.join("\n"));
}
