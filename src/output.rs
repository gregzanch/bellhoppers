//! Writers for the BELLHOP output files (`.shd`, `.ray`, `.arr`), so that existing tools
//! (the Matlab / Python readers of the Acoustics Toolbox) keep working.

use crate::env::Environment;
use crate::error::Result;
use crate::results::{Arrivals, Field, Output, RayPath};
use std::fs::File;
use std::io::{BufWriter, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

fn root_with_ext(root: &Path, ext: &str) -> PathBuf {
    let mut s = root.as_os_str().to_os_string();
    s.push(ext);
    PathBuf::from(s)
}

/// Writes the output of a run next to `root` with the extension BELLHOP would use
/// (`.ray` for rays and eigenrays, `.arr` for arrivals, `.shd` for a pressure field).
/// Returns the path written.
pub fn write_output(root: impl AsRef<Path>, env: &Environment, out: &Output) -> Result<PathBuf> {
    let root = root.as_ref();
    match out {
        Output::Rays(r) | Output::Eigenrays(r) => {
            let p = root_with_ext(root, ".ray");
            write_ray_file(&p, env, r)?;
            Ok(p)
        }
        Output::Arrivals(a) => {
            let p = root_with_ext(root, ".arr");
            if env.beam.run_type[0] == b'a' {
                write_arrivals_binary(&p, env, a)?;
            } else {
                write_arrivals_ascii(&p, env, a)?;
            }
            Ok(p)
        }
        Output::Field(f) => {
            let p = root_with_ext(root, ".shd");
            write_shd(&p, env, f)?;
            Ok(p)
        }
    }
}

/// Writes a shade file (`RWSHDFile`): direct-access records of `4 * LRecl` bytes holding
/// the header and then one record of complex pressures per receiver depth.
pub fn write_shd(path: &Path, env: &Environment, field: &Field) -> Result<()> {
    let pos = &env.pos;
    let nfreq = env.freq_vec.len();
    let (ntheta, nsx, nsy, nsz, nrz, nrr) = (pos.theta.len(), pos.sx.len(), pos.sy.len(), pos.sz.len(), pos.rz.len(), pos.rr.len());
    let lrecl = [41, 2 * nfreq, 2 * ntheta, 2 * nsx, 2 * nsy, nsz, nrz, 2 * nrr].into_iter().max().unwrap();
    let rec_bytes = 4 * lrecl as u64;

    let mut f = BufWriter::new(File::create(path)?);
    let rec = |f: &mut BufWriter<File>, irec: u64, bytes: &[u8]| -> std::io::Result<()> {
        f.seek(SeekFrom::Start((irec - 1) * rec_bytes))?;
        f.write_all(bytes)
    };

    let mut b = Vec::new();
    b.extend_from_slice(&(lrecl as i32).to_le_bytes());
    let mut title = env.title.clone().into_bytes();
    title.resize(80, b' ');
    b.extend_from_slice(&title[..80]);
    rec(&mut f, 1, &b)?;

    let plot_type: &[u8; 10] = if env.beam.run_type[4] == b'I' { b"irregular " } else { b"rectilin  " };
    rec(&mut f, 2, plot_type)?;

    let mut b = Vec::new();
    for v in [nfreq, ntheta, nsx, nsy, nsz, nrz, nrr] {
        b.extend_from_slice(&(v as i32).to_le_bytes());
    }
    b.extend_from_slice(&env.freq.to_le_bytes());
    b.extend_from_slice(&0.0f64.to_le_bytes()); // atten
    rec(&mut f, 3, &b)?;

    let f64s = |v: &[f64]| -> Vec<u8> { v.iter().flat_map(|x| x.to_le_bytes()).collect() };
    let f32s = |v: &[f32]| -> Vec<u8> { v.iter().flat_map(|x| x.to_le_bytes()).collect() };
    rec(&mut f, 4, &f64s(&env.freq_vec))?;
    rec(&mut f, 5, &f64s(&pos.theta))?;
    rec(&mut f, 6, &f64s(&pos.sx))?;
    rec(&mut f, 7, &f64s(&pos.sy))?;
    rec(&mut f, 8, &f32s(&pos.sz))?;
    rec(&mut f, 9, &f32s(&pos.rz))?;
    rec(&mut f, 10, &f64s(&pos.rr))?;

    // the field: one record per receiver depth, in the order source x, source y, bearing,
    // source depth, receiver depth (for a 2D run that is simply source depth, receiver depth)
    let nrow = field.pressure.len() / field.n_rr.max(1);
    let mut b = Vec::with_capacity(8 * field.n_rr);
    let (fsz, fth, frz) = (field.n_sz.max(1), field.n_theta.max(1), field.n_rz.max(1));
    for row in 0..nrow {
        b.clear();
        for p in &field.pressure[row * field.n_rr..(row + 1) * field.n_rr] {
            b.extend_from_slice(&p.re.to_le_bytes());
            b.extend_from_slice(&p.im.to_le_bytes());
        }
        // row = ( ( isxy * n_sz + isz ) * n_theta + itheta ) * n_rz + iz
        let iz = row % frz;
        let itheta = (row / frz) % fth;
        let isz = (row / (frz * fth)) % fsz;
        let isxy = row / (frz * fth * fsz);
        let irec = ((isxy * fth + itheta) * fsz + isz) * frz + iz;
        rec(&mut f, 11 + irec as u64, &b)?;
    }
    // pad the last record to its full length, as a direct-access file would be
    let end = (10 + nrow as u64) * rec_bytes;
    f.seek(SeekFrom::Start(end - 1))?;
    let pos_now = f.stream_position()?;
    let _ = pos_now;
    f.flush()?;
    let file = f.into_inner().map_err(|e| e.into_error())?;
    if file.metadata()?.len() < end {
        file.set_len(end)?;
    }
    Ok(())
}

/// Writes a ray file in the layout of `OpenOutputFiles` / `WriteRay2D` / `WriteRay3D`.
pub fn write_ray_file(path: &Path, env: &Environment, rays: &[RayPath]) -> Result<()> {
    let mut f = BufWriter::new(File::create(path)?);
    let title: String = env.title.chars().take(70).collect();
    writeln!(f, " '{title}'")?;
    writeln!(f, " {:>24}", fmt_g(env.freq))?;
    writeln!(f, " {:>11} {:>11} {:>11}", env.pos.sx.len(), env.pos.sy.len(), env.pos.sz.len())?;
    writeln!(f, " {:>11} {:>11}", env.angles.alpha.len(), env.angles.beta.len())?;
    writeln!(f, " {:>24}", fmt_g(env.top.depth))?;
    writeln!(f, " {:>24}", fmt_g(env.bot.depth))?;
    writeln!(f, " '{}'", if env.three_d { "xyz" } else { "rz" })?;
    for r in rays {
        // BELLHOP writes the take-off angle in degrees, BELLHOP3D in radians
        let alpha0 = if r.is_3d { r.alpha0.to_radians() } else { r.alpha0 };
        writeln!(f, " {:>24}", fmt_g(alpha0))?;
        writeln!(f, " {:>11} {:>11} {:>11}", r.points.len(), r.num_top_bnc, r.num_bot_bnc)?;
        if r.is_3d {
            for p in &r.points {
                writeln!(f, " {:>24} {:>24} {:>24}", fmt_g(p[0]), fmt_g(p[1]), fmt_g(p[2]))?;
            }
        } else {
            for p in &r.points {
                writeln!(f, " {:>24} {:>24}", fmt_g(p[0]), fmt_g(p[1]))?;
            }
        }
    }
    f.flush()?;
    Ok(())
}

/// A double with full round-trip precision, in a form list-directed input accepts.
fn fmt_g(x: f64) -> String {
    if x == 0.0 {
        return "0.0000000000000000".to_string();
    }
    let ax = x.abs();
    if (0.1..1.0e16).contains(&ax) {
        let digits = (17 - (ax.log10().floor() as i32 + 1)).clamp(0, 17) as usize;
        format!("{x:.digits$}")
    } else {
        format!("{x:.16E}")
    }
}

fn fmt_g32(x: f32) -> String {
    if x == 0.0 {
        return "0.00000000".to_string();
    }
    let ax = x.abs();
    if (0.1..1.0e8).contains(&ax) {
        let digits = (9 - (ax.log10().floor() as i32 + 1)).clamp(0, 9) as usize;
        format!("{x:.digits$}")
    } else {
        format!("{x:.8E}")
    }
}

/// The order in which BELLHOP writes the sources of an arrivals file: source depth
/// outermost, then source x and y. Yields indices into `Arrivals::arr` blocks.
fn source_order(arr: &Arrivals) -> Vec<usize> {
    let mut v = Vec::with_capacity(arr.n_sx * arr.n_sy * arr.n_sz);
    for isz in 0..arr.n_sz {
        for isx in 0..arr.n_sx {
            for isy in 0..arr.n_sy {
                v.push((isx * arr.n_sy + isy) * arr.n_sz + isz);
            }
        }
    }
    v
}

/// Writes an ASCII arrivals file (`WriteArrivalsASCII` / `WriteArrivalsASCII3D`).
pub fn write_arrivals_ascii(path: &Path, env: &Environment, arr: &Arrivals) -> Result<()> {
    let mut f = BufWriter::new(File::create(path)?);
    let pos = &env.pos;
    let join64 = |v: &[f64]| v.iter().map(|x| fmt_g(*x)).collect::<Vec<_>>().join(" ");
    let join32 = |v: &[f32]| v.iter().map(|x| fmt_g32(*x)).collect::<Vec<_>>().join(" ");
    if env.three_d {
        writeln!(f, " '3D'")?;
        writeln!(f, " {}", fmt_g(env.freq))?;
        writeln!(f, " {} {}", pos.sx.len(), join64(&pos.sx))?;
        writeln!(f, " {} {}", pos.sy.len(), join64(&pos.sy))?;
        writeln!(f, " {} {}", pos.sz.len(), join32(&pos.sz))?;
    } else {
        writeln!(f, " '2D'")?;
        writeln!(f, " {}", fmt_g(env.freq))?;
        writeln!(f, " {} {}", pos.sz.len(), join32(&pos.sz))?;
    }
    writeln!(f, " {} {}", pos.rz.len(), join32(&pos.rz))?;
    writeln!(f, " {} {}", pos.rr.len(), join64(&pos.rr))?;
    if env.three_d {
        writeln!(f, " {} {}", pos.theta.len(), join64(&pos.theta))?;
    }

    let per_src = arr.n_theta * arr.n_rz * arr.n_rr;
    for isrc in source_order(arr) {
        let block = &arr.arr[isrc * per_src..(isrc + 1) * per_src];
        writeln!(f, " {}", block.iter().map(|l| l.len()).max().unwrap_or(0))?;
        for list in block {
            writeln!(f, " {}", list.len())?;
            for a in list {
                if env.three_d {
                    writeln!(
                        f,
                        " {} {} {} {} {} {} {} {} {} {}",
                        fmt_g32(a.a),
                        fmt_g32(a.phase),
                        fmt_g32(a.delay.re),
                        fmt_g32(a.delay.im),
                        fmt_g32(a.src_decl_angle),
                        fmt_g32(a.src_azim_angle),
                        fmt_g32(a.rcvr_decl_angle),
                        fmt_g32(a.rcvr_azim_angle),
                        a.n_top_bnc,
                        a.n_bot_bnc
                    )?;
                } else {
                    writeln!(
                        f,
                        " {} {} {} {} {} {} {} {}",
                        fmt_g32(a.a),
                        fmt_g32(a.phase),
                        fmt_g32(a.delay.re),
                        fmt_g32(a.delay.im),
                        fmt_g32(a.src_decl_angle),
                        fmt_g32(a.rcvr_decl_angle),
                        a.n_top_bnc,
                        a.n_bot_bnc
                    )?;
                }
            }
        }
    }
    f.flush()?;
    Ok(())
}

/// Writes a binary arrivals file (`WriteArrivalsBinary` / `WriteArrivalsBinary3D`):
/// Fortran sequential unformatted records, each framed by its 4-byte length.
pub fn write_arrivals_binary(path: &Path, env: &Environment, arr: &Arrivals) -> Result<()> {
    let mut f = BufWriter::new(File::create(path)?);
    let pos = &env.pos;
    fn rec(f: &mut BufWriter<File>, bytes: &[u8]) -> std::io::Result<()> {
        let n = (bytes.len() as u32).to_le_bytes();
        f.write_all(&n)?;
        f.write_all(bytes)?;
        f.write_all(&n)
    }
    let vec64 = |n: usize, v: &[f64]| -> Vec<u8> {
        let mut b = (n as i32).to_le_bytes().to_vec();
        b.extend(v.iter().flat_map(|x| x.to_le_bytes()));
        b
    };
    let vec32 = |n: usize, v: &[f32]| -> Vec<u8> {
        let mut b = (n as i32).to_le_bytes().to_vec();
        b.extend(v.iter().flat_map(|x| x.to_le_bytes()));
        b
    };
    if env.three_d {
        rec(&mut f, b"'3D'")?;
        rec(&mut f, &(env.freq as f32).to_le_bytes())?;
        rec(&mut f, &vec64(pos.sx.len(), &pos.sx))?;
        rec(&mut f, &vec64(pos.sy.len(), &pos.sy))?;
        rec(&mut f, &vec32(pos.sz.len(), &pos.sz))?;
    } else {
        rec(&mut f, b"'2D'")?;
        rec(&mut f, &(env.freq as f32).to_le_bytes())?;
        rec(&mut f, &vec32(pos.sz.len(), &pos.sz))?;
    }
    rec(&mut f, &vec32(pos.rz.len(), &pos.rz))?;
    rec(&mut f, &vec64(pos.rr.len(), &pos.rr))?;
    if env.three_d {
        rec(&mut f, &vec64(pos.theta.len(), &pos.theta))?;
    }

    let per_src = arr.n_theta * arr.n_rz * arr.n_rr;
    for isrc in source_order(arr) {
        let block = &arr.arr[isrc * per_src..(isrc + 1) * per_src];
        let maxn = block.iter().map(|l| l.len()).max().unwrap_or(0) as i32;
        rec(&mut f, &maxn.to_le_bytes())?;
        for list in block {
            rec(&mut f, &(list.len() as i32).to_le_bytes())?;
            for a in list {
                let mut b = Vec::with_capacity(40);
                let mut vals = vec![a.a, a.phase, a.delay.re, a.delay.im, a.src_decl_angle];
                if env.three_d {
                    vals.push(a.src_azim_angle);
                }
                vals.push(a.rcvr_decl_angle);
                if env.three_d {
                    vals.push(a.rcvr_azim_angle);
                }
                vals.push(a.n_top_bnc as f32);
                vals.push(a.n_bot_bnc as f32);
                for v in vals {
                    b.extend_from_slice(&v.to_le_bytes());
                }
                rec(&mut f, &b)?;
            }
        }
    }
    f.flush()?;
    Ok(())
}
