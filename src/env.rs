//! The environment: everything BELLHOP reads from its input files, and the readers.

use crate::atten::{grain_size_to_geoacoustic, AttenParams, BioLayer};
use crate::boundary::Boundary;
use crate::error::{BhError, Result};
use crate::ldio::LdReader;
use crate::math::{equally_spaced, monotonic, sort_f64, spacing, subtab_f32, subtab_f64, C64, PI};
use crate::refcoef::{read_refl_coef, ReflCoef};
use crate::ssp::Ssp;
use std::path::{Path, PathBuf};

/// Acoustic half-space bounding the water column at the top or the bottom (`HSInfo`).
#[derive(Debug, Clone)]
pub struct HalfSpace {
    /// Boundary condition: `V` vacuum, `R` rigid, `A` acousto-elastic half-space,
    /// `G` grain size, `F` reflection coefficient from a file.
    pub bc: u8,
    /// The raw option string of the environment file.
    pub opt: [u8; 6],
    /// Complex compressional and shear speeds.
    pub cp: C64,
    pub cs: C64,
    pub rho: f64,
    /// Depth of the boundary (m).
    pub depth: f64,
    /// Grain-size derived sound speed ratio, density ratio and attenuation.
    pub vr: f64,
    pub rhor: f64,
    pub alpha2_f: f64,
}

impl Default for HalfSpace {
    fn default() -> Self {
        HalfSpace {
            bc: b'V',
            opt: [b' '; 6],
            cp: C64::new(0.0, 0.0),
            cs: C64::new(0.0, 0.0),
            rho: 0.0,
            depth: 0.0,
            vr: 0.0,
            rhor: 0.0,
            alpha2_f: 0.0,
        }
    }
}

/// Source and receiver positions (`Position`). Depths are single precision, as in BELLHOP.
#[derive(Debug, Clone, Default)]
pub struct Positions {
    /// Source x, y coordinates (m); a single 0 in 2D.
    pub sx: Vec<f64>,
    pub sy: Vec<f64>,
    /// Source depths (m).
    pub sz: Vec<f32>,
    /// Receiver ranges (m).
    pub rr: Vec<f64>,
    /// Receiver depths (m).
    pub rz: Vec<f32>,
    /// Receiver bearings (degrees); a single 0 in 2D.
    pub theta: Vec<f64>,
    pub delta_r: f64,
    pub delta_theta: f64,
}

/// Beam take-off angles (`AnglesStructure`), in degrees.
#[derive(Debug, Clone, Default)]
pub struct Angles {
    /// Declination angles (degrees), equally spaced for field calculations.
    pub alpha: Vec<f64>,
    /// Bearing angles (degrees) for the 3D model.
    pub beta: Vec<f64>,
    /// 1-based index of a single beam to trace (0 = trace them all).
    pub i_single_alpha: usize,
    pub i_single_beta: usize,
}

/// Limits of the region in which rays are traced.
#[derive(Debug, Clone, Copy, Default)]
pub struct BeamBox {
    pub r: f64,
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

/// Beam and run parameters (`BeamStructure`).
#[derive(Debug, Clone)]
pub struct Beam {
    /// Number of image beams (Cerveny beams only).
    pub n_image: usize,
    /// Beam window parameter (Cerveny beams only).
    pub i_beam_window: i32,
    /// Step size along the ray (m); 0 selects it automatically.
    pub deltas: f64,
    pub eps_multiplier: f64,
    pub r_loop: f64,
    /// `P` pressure, `V`/`H` vertical/horizontal displacement (Cerveny ray-centered beams).
    pub component: u8,
    /// Beam type: [0] beam kind (`G ^ g B b S C R`), [1] width (`F M W C`),
    /// [2] curvature change at boundaries (`D S Z`), [3] beam shift (`S`).
    pub kind: [u8; 4],
    /// Run type: [0] `R` rays, `E` eigenrays, `A`/`a` arrivals, `C`/`S`/`I` coherent /
    /// semi-coherent / incoherent TL; [1] beam kind; [2] `*` source beam pattern file;
    /// [3] `R` point / `X` line source; [4] `R` rectilinear / `I` irregular receiver grid;
    /// [5] `2` Nx2D / `3` 3D; [6] `S` beam shift.
    pub run_type: [u8; 7],
    pub bx: BeamBox,
}

impl Default for Beam {
    fn default() -> Self {
        Beam {
            n_image: 1,
            i_beam_window: 5,
            deltas: 0.0,
            eps_multiplier: 1.0,
            r_loop: 0.0,
            component: b'P',
            kind: *b"G S ",
            run_type: *b"CG RR2 ",
            bx: BeamBox::default(),
        }
    }
}

/// A complete model set-up.
#[derive(Debug, Clone)]
pub struct Environment {
    pub title: String,
    /// Source frequency (Hz).
    pub freq: f64,
    pub freq_vec: Vec<f64>,
    pub three_d: bool,
    pub atten_unit: [u8; 2],
    pub atten: AttenParams,
    pub ssp: Ssp,
    pub top: HalfSpace,
    pub bot: HalfSpace,
    pub pos: Positions,
    pub angles: Angles,
    pub beam: Beam,
    /// Altimetry and bathymetry.
    pub top_bdry: Boundary,
    pub bot_bdry: Boundary,
    /// Tabulated reflection coefficients (used when the boundary condition is `F`).
    pub r_top: Vec<ReflCoef>,
    pub r_bot: Vec<ReflCoef>,
    /// Source beam pattern: ( angle in degrees, linear amplitude ).
    pub src_bm_pat: Vec<[f64; 2]>,
    /// 3D-only data (bathymetry / altimetry surfaces).
    pub d3: Option<Box<crate::three_d::Env3D>>,
}

/// Shared "last values" of the half-space / SSP line, which list-directed input leaves
/// untouched when a line ends early with `/`.
struct HsLine {
    alpha_r: f64,
    beta_r: f64,
    rho_r: f64,
    alpha_i: f64,
    beta_i: f64,
}

fn root_with_ext(root: &Path, ext: &str) -> PathBuf {
    let mut s = root.as_os_str().to_os_string();
    s.push(ext);
    PathBuf::from(s)
}

fn pad_title(prefix: &str, title: &str) -> String {
    let mut t = String::with_capacity(80);
    t.push_str(prefix);
    t.push_str(title);
    let mut out: String = t.chars().take(80).collect();
    while out.chars().count() < 80 {
        out.push(' ');
    }
    out
}

impl Environment {
    /// Reads `<root>.env` and whichever auxiliary files it asks for (`.ssp`, `.bty`, `.ati`,
    /// `.brc`, `.trc`, `.sbp`) for the 2D model, exactly as BELLHOP does.
    pub fn from_files(root: impl AsRef<Path>) -> Result<Environment> {
        Self::read(root.as_ref(), false)
    }

    /// As [`Environment::from_files`] for the 3D model (BELLHOP3D).
    pub fn from_files_3d(root: impl AsRef<Path>) -> Result<Environment> {
        Self::read(root.as_ref(), true)
    }

    /// Parses the text of an environment file (the same format as a `.env` file) without
    /// touching the file system: boundaries are flat, the source is omnidirectional, and a
    /// range-dependent SSP (`Q` / `H`), bathymetry, altimetry, reflection coefficients or a
    /// source beam pattern have to be attached afterwards with the `set_*` methods.
    /// `three_d` selects the BELLHOP3D flavour of the format.
    pub fn from_env_text(text: &str, three_d: bool) -> Result<Environment> {
        Self::parse(LdReader::from_text("<environment text>", text), None, three_d)
    }

    fn read(root: &Path, three_d: bool) -> Result<Environment> {
        let root = if root.extension().map(|e| e == "env").unwrap_or(false) { root.with_extension("") } else { root.to_path_buf() };
        let env_path = root_with_ext(&root, ".env");
        let rd = LdReader::from_file(&env_path)
            .map_err(|_| BhError::fatal("BELLHOP - READIN", format!("Unable to open the environmental file {}", env_path.display())))?;
        Self::parse(rd, Some(&root), three_d)
    }

    fn parse(mut rd: LdReader, root: Option<&Path>, three_d: bool) -> Result<Environment> {

        let mut title_in = String::new();
        rd.record().string(&mut title_in)?;
        let title = pad_title(if three_d { "BELLHOP3D- " } else { "BELLHOP- " }, &title_in);

        let mut freq = 0.0;
        rd.record().f64(&mut freq)?;

        let mut n_media = 0i64;
        rd.record().i64(&mut n_media)?;
        if n_media != 1 {
            return Err(BhError::fatal(
                "READIN",
                "Only one medium or layer is allowed in BELLHOP; sediment layers must be handled using a reflection coefficient",
            ));
        }

        // *** ReadTopOpt ***
        let mut atten = AttenParams::default();
        let mut top = HalfSpace::default();
        rd.record().chars(&mut top.opt)?;
        let ssp_type = top.opt[0];
        top.bc = top.opt[1];
        let atten_unit = [top.opt[2], top.opt[3]];
        match ssp_type {
            b'N' | b'C' | b'P' | b'S' | b'Q' | b'H' | b'A' => {}
            _ => return Err(BhError::fatal("ReadTopOpt", "Unknown option for SSP approximation")),
        }
        match atten_unit[0] {
            b'N' | b'F' | b'M' | b'W' | b'Q' | b'L' => {}
            _ => return Err(BhError::fatal("ReadTopOpt", "Unknown attenuation units")),
        }
        match atten_unit[1] {
            b'T' | b' ' => {}
            b'F' => {
                let mut rec = rd.record();
                rec.f64(&mut atten.t)?;
                rec.f64(&mut atten.salinity)?;
                rec.f64(&mut atten.ph)?;
                rec.f64(&mut atten.z_bar)?;
            }
            b'B' => {
                let mut n = 0usize;
                rd.record().usize(&mut n)?;
                for _ in 0..n {
                    let mut b = BioLayer::default();
                    let mut rec = rd.record();
                    rec.f64(&mut b.z1)?;
                    rec.f64(&mut b.z2)?;
                    rec.f64(&mut b.f0)?;
                    rec.f64(&mut b.q)?;
                    rec.f64(&mut b.a0)?;
                    drop(rec);
                    atten.bio.push(b);
                }
            }
            _ => return Err(BhError::fatal("ReadTopOpt", "Unknown top option letter in fifth position")),
        }
        match top.opt[5] {
            b'I' | b' ' => {}
            _ => return Err(BhError::fatal("ReadTopOpt", "Unknown top option letter in sixth position")),
        }

        // *** Top BC ***
        let mut line = HsLine { alpha_r: 1500.0, beta_r: 0.0, rho_r: 1.0, alpha_i: 0.0, beta_i: 0.0 };
        top_bot(&mut rd, freq, atten_unit, &mut top, &mut atten, &mut line)?;

        // *** ocean SSP ***
        let mut bot = HalfSpace::default();
        {
            let (mut npts, mut sigma) = (0i64, 0.0);
            let mut rec = rd.record();
            rec.i64(&mut npts)?;
            rec.f64(&mut sigma)?;
            rec.f64(&mut bot.depth)?;
        }

        let mut ssp = if ssp_type == b'A' {
            Ssp::analytic(atten_unit, bot.depth)
        } else {
            let (mut z, mut c, mut rho) = (Vec::new(), Vec::new(), Vec::new());
            const MAX_SSP: usize = 10001;
            loop {
                let mut zi = 0.0;
                {
                    let mut rec = rd.record();
                    rec.f64(&mut zi)?;
                    rec.f64(&mut line.alpha_r)?;
                    rec.f64(&mut line.beta_r)?;
                    rec.f64(&mut line.rho_r)?;
                    rec.f64(&mut line.alpha_i)?;
                    rec.f64(&mut line.beta_i)?;
                }
                c.push(atten.crci(zi, line.alpha_r, line.alpha_i, freq, freq, atten_unit)?);
                rho.push(line.rho_r);
                z.push(zi);
                if z.len() > 1 && zi <= z[z.len() - 2] {
                    return Err(BhError::fatal("ReadSSP", "The depths in the SSP must be monotone increasing"));
                }
                // Did we read the last point?
                if (zi - bot.depth).abs() < 100.0 * f32::EPSILON as f64 {
                    break;
                }
                if z.len() >= MAX_SSP {
                    return Err(BhError::fatal("ReadSSP", "Number of SSP points exceeds limit"));
                }
            }
            Ssp::from_profile(ssp_type, atten_unit, z, c, rho)?
        };

        if let Some(root) = root {
            match ssp_type {
                b'Q' => read_ssp_quad(&root_with_ext(root, ".ssp"), &mut ssp)?,
                b'H' => read_ssp_hex(&root_with_ext(root, ".ssp"), &mut ssp)?,
                _ => {}
            }
        }

        top.depth = ssp.z[0]; // depth of top boundary is taken from first SSP point

        // *** Bottom BC ***
        {
            let mut sigma = 0.0;
            let mut rec = rd.record();
            rec.chars(&mut bot.opt)?;
            rec.f64(&mut sigma)?;
        }
        match bot.opt[1] {
            b'~' | b'*' | b'-' | b'_' | b' ' => {}
            _ => return Err(BhError::fatal("READIN", "Unknown bottom option letter in second position")),
        }
        bot.bc = bot.opt[0];
        top_bot(&mut rd, freq, atten_unit, &mut bot, &mut atten, &mut line)?;

        // *** source and receiver locations ***
        let mut pos = Positions::default();
        if three_d {
            pos.sx = read_vector_f64(&mut rd, "Source   x-coordinates, Sx", true)?;
            pos.sy = read_vector_f64(&mut rd, "Source   y-coordinates, Sy", true)?;
        } else {
            pos.sx = vec![0.0];
            pos.sy = vec![0.0];
        }

        let zmin = top.depth as f32;
        let zmax = bot.depth as f32;
        pos.sz = read_vector_f32(&mut rd, "Source   z-coordinates, Sz")?;
        pos.rz = read_vector_f32(&mut rd, "Receiver z-coordinates, Rz")?;
        for v in pos.sz.iter_mut().chain(pos.rz.iter_mut()) {
            if *v < zmin {
                *v = zmin;
            }
            if *v > zmax {
                *v = zmax;
            }
        }
        if !pos.sz.windows(2).all(|w| w[1] >= w[0]) {
            return Err(BhError::fatal("SzRzRMod", "Source depths are not monotonically increasing"));
        }
        if !pos.rz.windows(2).all(|w| w[1] >= w[0]) {
            return Err(BhError::fatal("SzRzRMod", "Receiver depths are not monotonically increasing"));
        }

        pos.rr = read_vector_f64(&mut rd, "Receiver r-coordinates, Rr", true)?;
        let nrr = pos.rr.len();
        pos.delta_r = if nrr != 1 { (pos.rr[nrr - 1] - pos.rr[0]) / (nrr as f64 - 1.0) } else { 0.0 };
        if !monotonic(&pos.rr) {
            return Err(BhError::fatal("ReadRcvrRanges", "Receiver ranges are not monotonically increasing"));
        }

        if three_d {
            let mut theta = read_vector_f64(&mut rd, "Receiver theta-coordinates, theta", false)?;
            // full 360-degree sweep? remove duplicate angle
            let nt = theta.len();
            if nt > 1 && ((theta[nt - 1] - theta[0]) % 360.0).abs() < 10.0 * f64::EPSILON {
                theta.truncate(nt - 1);
            }
            let nt = theta.len();
            pos.delta_theta = if nt != 1 { theta[nt - 1] - theta[nt - 2] } else { 0.0 };
            if !monotonic(&theta) {
                return Err(BhError::fatal("ReadRcvrBearings", "Receiver bearings are not monotonically increasing"));
            }
            pos.theta = theta;
        } else {
            pos.theta = vec![0.0];
        }

        // *** run type ***
        let mut beam = Beam::default();
        let mut run_type = [b' '; 7];
        rd.record().chars(&mut run_type)?;
        normalize_run_type(&mut run_type, &pos)?;
        beam.run_type = run_type;

        // *** beam angles ***
        let depth = (zmax - zmin) as f64; // water depth (single precision arithmetic in the original)
        let mut angles = Angles::default();
        {
            let mut nalpha = 0usize;
            {
                let mut rec = rd.record();
                rec.usize(&mut nalpha)?;
                if top.opt[5] == b'I' {
                    rec.usize(&mut angles.i_single_alpha)?;
                }
            }
            if nalpha == 0 {
                // automatically estimate Nalpha to use
                if run_type[0] == b'R' {
                    nalpha = 50;
                } else {
                    let c0 = 1500.0;
                    let rmax = pos.rr[nrr - 1];
                    nalpha = ((0.3 * rmax * freq / c0) as i64).max(300) as usize;
                    let d_theta_recommended = (depth / (10.0 * rmax)).atan();
                    nalpha = ((PI / d_theta_recommended) as i64).max(nalpha as i64) as usize;
                }
            }
            let mut alpha = vec![0.0; nalpha.max(3)];
            if nalpha > 2 {
                alpha[2] = -999.9_f32 as f64;
            }
            rd.record().f64_slice(&mut alpha)?;
            subtab_f64(&mut alpha, nalpha);
            sort_f64(&mut alpha[..nalpha]);
            // full 360-degree sweep? remove duplicate beam
            if nalpha > 1 && ((alpha[nalpha - 1] - alpha[0]) % 360.0).abs() < 10.0 * spacing(360.0) {
                nalpha -= 1;
            }
            alpha.truncate(nalpha);
            if nalpha > 1 && alpha[nalpha - 1] == alpha[0] {
                return Err(BhError::fatal("ReadRayElevationAngles", "First and last beam take-off angle are identical"));
            }
            if top.opt[5] == b'I' && (angles.i_single_alpha < 1 || angles.i_single_alpha > nalpha) {
                return Err(BhError::fatal("ReadRayElevationAngles", "Selected beam, iSingle_alpha not in [ 1, Angles%Nalpha ]"));
            }
            angles.alpha = alpha;
        }

        if three_d {
            let mut nbeta = 0usize;
            {
                let mut rec = rd.record();
                rec.usize(&mut nbeta)?;
                if top.opt[5] == b'I' {
                    rec.usize(&mut angles.i_single_beta)?;
                }
            }
            if nbeta == 0 {
                if run_type[0] == b'R' {
                    nbeta = 50;
                } else {
                    nbeta = ((0.1 * pos.rr[nrr - 1] * freq / 1500.0) as i64).max(300) as usize;
                }
            }
            let mut beta = vec![0.0; nbeta.max(3)];
            if nbeta > 2 {
                beta[2] = -999.9_f32 as f64;
            }
            rd.record().f64_slice(&mut beta)?;
            subtab_f64(&mut beta, nbeta);
            sort_f64(&mut beta[..nbeta]);
            if nbeta > 1 && ((beta[nbeta - 1] - beta[0]) % 360.0).abs() < 10.0 * spacing(1.0) {
                nbeta -= 1;
            }
            beta.truncate(nbeta);
            // Nx2D case: beams must lie on receiver radials; replace beta with theta
            if run_type[5] == b'2' && run_type[0] != b'R' {
                beta = pos.theta.clone();
                nbeta = beta.len();
            }
            if nbeta > 1 && beta[nbeta - 1] == beta[0] {
                return Err(BhError::fatal("ReadRayBearingAngles", "First and last beam take-off angle are identical"));
            }
            if top.opt[5] == b'I' && (angles.i_single_beta < 1 || angles.i_single_beta > nbeta) {
                return Err(BhError::fatal("ReadRayBearingAngles", "Selected beam, iSingle_beta not in [ 1, Angles%Nbeta ]"));
            }
            if run_type[5] == b'3' && run_type[0] != b'R' {
                let dbeta = if nbeta != 1 { beta[nbeta - 1] - beta[0] } else { 0.0 };
                if dbeta == 0.0 {
                    return Err(BhError::fatal(
                        "ReadRayBearingAngles",
                        "Field calculations need at least two distinct bearing angles (Dbeta = 0)",
                    ));
                }
            }
            angles.beta = beta;
        } else {
            angles.beta = vec![0.0];
        }

        // Check equal spacing assumed by the field calculations (everything except a ray trace)
        if run_type[0] != b'R' {
            if matches!(run_type[1], b'R' | b'C' | b'g') || (three_d && run_type[1] == b'b' && run_type[5] == b'3') {
                if !equally_spaced(&pos.rr) {
                    return Err(BhError::fatal("READIN", "Receiver ranges must be equally spaced for this beam type"));
                }
            }
            if !equally_spaced(&angles.alpha) {
                return Err(BhError::fatal("READIN", "Beam elevation angles must be equally spaced"));
            }
            if three_d && !equally_spaced(&angles.beta) {
                return Err(BhError::fatal("READIN", "Beam bearing angles must be equally spaced"));
            }
        }

        // *** limits for tracing beams ***
        if three_d {
            let mut rec = rd.record();
            rec.f64(&mut beam.deltas)?;
            rec.f64(&mut beam.bx.x)?;
            rec.f64(&mut beam.bx.y)?;
            rec.f64(&mut beam.bx.z)?;
            beam.bx.x *= 1000.0;
            beam.bx.y *= 1000.0;
            if beam.deltas == 0.0 {
                beam.deltas = (bot.depth - top.depth) / 10.0;
            }
        } else {
            let mut rec = rd.record();
            rec.f64(&mut beam.deltas)?;
            rec.f64(&mut beam.bx.z)?;
            rec.f64(&mut beam.bx.r)?;
            beam.bx.r *= 1000.0;
        }

        // *** beam characteristics ***
        beam.kind[3] = run_type[6]; // selects beam shift option
        if run_type[0] != b'R' {
            beam.kind[0] = run_type[1];
            match beam.kind[0] {
                b'G' | b'g' | b'^' | b'B' | b'b' | b'S' => {}
                b'R' | b'C' => {
                    {
                        let mut t = [b' '; 2];
                        let mut rec = rd.record();
                        rec.chars(&mut t)?;
                        rec.f64(&mut beam.eps_multiplier)?;
                        rec.f64(&mut beam.r_loop)?;
                        beam.kind[1] = t[0];
                        beam.kind[2] = t[1];
                    }
                    match beam.kind[2] {
                        b'D' | b'Z' | b'S' => {}
                        _ => return Err(BhError::fatal("ReadEnvironment", "Unknown curvature condition")),
                    }
                    let (mut nimage, mut iwin) = (beam.n_image as i64, beam.i_beam_window as i64);
                    let mut comp = [beam.component];
                    let mut rec = rd.record();
                    rec.i64(&mut nimage)?;
                    rec.i64(&mut iwin)?;
                    rec.chars(&mut comp)?;
                    beam.n_image = nimage.max(0) as usize;
                    beam.i_beam_window = iwin as i32;
                    beam.component = comp[0];
                }
                _ => return Err(BhError::fatal("ReadEnvironment", "Unknown beam type (second letter of run type)")),
            }
        }

        // *** auxiliary files ***
        let (top_bdry, bot_bdry, d3) = if three_d {
            let d3 = match root {
                Some(root) => crate::three_d::Env3D::read(root, &top, &bot)?,
                None => crate::three_d::Env3D::flat(top.depth, bot.depth),
            };
            (Boundary::flat(top.depth, true), Boundary::flat(bot.depth, false), Some(Box::new(d3)))
        } else {
            let tb = match (top.opt[4], root) {
                (b'~' | b'*', Some(root)) => Boundary::from_file(&root_with_ext(root, ".ati"), true, top.depth)?,
                _ => Boundary::flat(top.depth, true),
            };
            let bb = match (bot.opt[1], root) {
                (b'~' | b'*', Some(root)) => Boundary::from_file(&root_with_ext(root, ".bty"), false, bot.depth)?,
                _ => Boundary::flat(bot.depth, false),
            };
            (tb, bb, None)
        };

        let (mut r_bot, mut r_top, mut src_bm_pat) = (Vec::new(), Vec::new(), omni_pattern());
        if let Some(root) = root {
            if bot.opt[0] == b'F' {
                r_bot = read_refl_coef(&root_with_ext(root, ".brc"), false)?;
            }
            if top.opt[1] == b'F' {
                r_top = read_refl_coef(&root_with_ext(root, ".trc"), true)?;
            }
            if run_type[2] == b'*' {
                src_bm_pat = read_beam_pattern(&root_with_ext(root, ".sbp"))?;
            }
        }

        Ok(Environment {
            title,
            freq,
            freq_vec: vec![freq],
            three_d,
            atten_unit,
            atten,
            ssp,
            top,
            bot,
            pos,
            angles,
            beam,
            top_bdry,
            bot_bdry,
            r_top,
            r_bot,
            src_bm_pat,
            d3,
        })
    }
}

/// `ReadRunType`: fills in the defaults of the run-type string.
pub(crate) fn normalize_run_type(rt: &mut [u8; 7], pos: &Positions) -> Result<()> {
    match rt[0] {
        b'R' | b'E' | b'I' | b'S' | b'C' | b'A' | b'a' => {}
        _ => return Err(BhError::fatal("ReadRunType", "Unknown RunType selected")),
    }
    match rt[1] {
        b'C' | b'R' | b'S' | b'b' | b'B' | b'g' => {}
        _ => rt[1] = b'G',
    }
    match rt[3] {
        b'R' | b'X' => {}
        _ => rt[3] = b'R',
    }
    match rt[4] {
        b'R' => {}
        b'I' => {
            if pos.rz.len() != pos.rr.len() {
                return Err(BhError::fatal("ReadRunType", "Irregular grid option selected with NRz not equal to Nr"));
            }
        }
        _ => rt[4] = b'R',
    }
    match rt[5] {
        b'2' | b'3' => {}
        _ => rt[5] = b'2',
    }
    Ok(())
}

/// `TopBot`: reads the half-space parameters that go with a boundary condition.
fn top_bot(
    rd: &mut LdReader,
    freq: f64,
    atten_unit: [u8; 2],
    hs: &mut HalfSpace,
    atten: &mut AttenParams,
    line: &mut HsLine,
) -> Result<()> {
    match hs.bc {
        b'V' | b'R' | b'A' | b'G' | b'F' | b'W' | b'P' => {}
        _ => return Err(BhError::fatal("TopBot", "Unknown boundary condition type")),
    }
    hs.cp = C64::new(0.0, 0.0);
    hs.cs = C64::new(0.0, 0.0);
    hs.rho = 0.0;
    match hs.bc {
        b'A' => {
            let mut ztemp = 0.0;
            {
                let mut rec = rd.record();
                rec.f64(&mut ztemp)?;
                rec.f64(&mut line.alpha_r)?;
                rec.f64(&mut line.beta_r)?;
                rec.f64(&mut line.rho_r)?;
                rec.f64(&mut line.alpha_i)?;
                rec.f64(&mut line.beta_i)?;
            }
            atten.beta_power_law = 1.0;
            atten.ft = 1000.0;
            hs.cp = atten.crci(ztemp, line.alpha_r, line.alpha_i, freq, freq, atten_unit)?;
            hs.cs = atten.crci(ztemp, line.beta_r, line.beta_i, freq, freq, atten_unit)?;
            hs.rho = line.rho_r;
        }
        b'G' => {
            let (mut ztemp, mut mz) = (0.0, 0.0);
            {
                let mut rec = rd.record();
                rec.f64(&mut ztemp)?;
                rec.f64(&mut mz)?;
            }
            if !(-1.0..=9.0).contains(&mz) {
                return Err(BhError::fatal("TopBot", "Grain size Mz is outside the supported interval of [-1, 9]"));
            }
            let (vr, rho, a2f) = grain_size_to_geoacoustic(mz);
            hs.vr = vr;
            hs.rho = rho;
            hs.alpha2_f = a2f;
            hs.cs = C64::new(0.0, 0.0);
        }
        _ => {}
    }
    Ok(())
}

/// `ReadVector` (double precision flavour); `km` converts the values to metres.
fn read_vector_f64(rd: &mut LdReader, what: &str, km: bool) -> Result<Vec<f64>> {
    let mut n = 0i64;
    rd.record().i64(&mut n)?;
    if n <= 0 {
        return Err(BhError::fatal("ReadVector", format!("Number of {what} must be positive")));
    }
    let n = n as usize;
    let mut x = vec![0.0; n.max(3)];
    x[1] = -999.9_f32 as f64;
    x[2] = -999.9_f32 as f64;
    rd.record().f64_slice(&mut x[..n])?;
    subtab_f64(&mut x, n);
    sort_f64(&mut x[..n]);
    x.truncate(n);
    if km {
        for v in x.iter_mut() {
            *v *= 1000.0;
        }
    }
    Ok(x)
}

/// `ReadVector` (single precision flavour, used for depths).
fn read_vector_f32(rd: &mut LdReader, what: &str) -> Result<Vec<f32>> {
    let mut n = 0i64;
    rd.record().i64(&mut n)?;
    if n <= 0 {
        return Err(BhError::fatal("ReadVector", format!("Number of {what} must be positive")));
    }
    let n = n as usize;
    let mut x = vec![0.0f32; n.max(3)];
    x[1] = -999.9;
    x[2] = -999.9;
    rd.record().f32_slice(&mut x[..n])?;
    subtab_f32(&mut x, n);
    x[..n].sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    x.truncate(n);
    Ok(x)
}

/// Reads the 2D range-dependent sound speed matrix (`.ssp` file of the `Q` option).
fn read_ssp_quad(path: &Path, ssp: &mut Ssp) -> Result<()> {
    let mut rd = LdReader::from_file(path)
        .map_err(|_| BhError::fatal("BELLHOP - ReadTopOpt", format!("Unable to open the SSP file {}", path.display())))?;
    let mut nr = 0usize;
    rd.record().usize(&mut nr)?;
    if nr < 2 {
        return Err(BhError::fatal("sspMod: Quad", "You must have a least two profiles in your 2D SSP field"));
    }
    let mut r = vec![0.0; nr];
    rd.record().f64_slice(&mut r)?;
    for v in r.iter_mut() {
        *v *= 1000.0;
    }
    let mut rows = Vec::with_capacity(ssp.npts);
    for _ in 0..ssp.npts {
        let mut row = vec![0.0; nr];
        rd.record().f64_slice(&mut row)?;
        rows.push(row);
    }
    ssp.set_quad(r, &rows)
}

/// Reads the 3D sound speed matrix (`.ssp` file of the `H` option).
fn read_ssp_hex(path: &Path, ssp: &mut Ssp) -> Result<()> {
    let mut rd = LdReader::from_file(path)
        .map_err(|_| BhError::fatal("BELLHOP - ReadTopOpt", format!("Unable to open the SSP file {}", path.display())))?;
    let read_axis = |rd: &mut LdReader| -> Result<Vec<f64>> {
        let mut n = 0usize;
        rd.record().usize(&mut n)?;
        let mut v = vec![0.0; n];
        rd.record().f64_slice(&mut v)?;
        Ok(v)
    };
    let mut x = read_axis(&mut rd)?;
    let mut y = read_axis(&mut rd)?;
    let z = read_axis(&mut rd)?;
    let (nx, ny, nz) = (x.len(), y.len(), z.len());
    if nx < 2 || ny < 2 || nz < 2 {
        return Err(BhError::fatal(
            "READIN: Hexahedral",
            "You must have a least two points in x, y, z directions in your 3D SSP field",
        ));
    }
    let mut c = vec![0.0; nx * ny * nz];
    for iz in 0..nz {
        for iy in 0..ny {
            let start = nx * (iy + ny * iz);
            rd.record().f64_slice(&mut c[start..start + nx])?;
        }
    }
    for v in x.iter_mut().chain(y.iter_mut()) {
        *v *= 1000.0;
    }
    ssp.set_hex(x, y, z, c)
}

/// An omnidirectional source.
pub fn omni_pattern() -> Vec<[f64; 2]> {
    vec![[-180.0, 1.0], [180.0, 1.0]]
}

/// `ReadPat`: reads a source beam pattern (angle in degrees, level in dB) and converts the
/// level to a linear amplitude.
pub fn read_beam_pattern(path: &Path) -> Result<Vec<[f64; 2]>> {
    let mut rd = LdReader::from_file(path)
        .map_err(|_| BhError::fatal("BELLHOP-ReadPat", format!("Unable to open source beampattern file {}", path.display())))?;
    let mut n = 0usize;
    rd.record().usize(&mut n)?;
    if n < 2 {
        return Err(BhError::fatal("BELLHOP-ReadPat", "Source beam pattern file must have at least 2 points"));
    }
    let mut pat = vec![[0.0; 2]; n];
    for p in pat.iter_mut() {
        let mut rec = rd.record();
        rec.f64(&mut p[0])?;
        rec.f64(&mut p[1])?;
    }
    let ang: Vec<f64> = pat.iter().map(|p| p[0]).collect();
    if !monotonic(&ang) {
        return Err(BhError::fatal("beampattern : ReadPat", "Source beam-pattern angles are not monotonic"));
    }
    for p in pat.iter_mut() {
        p[1] = 10f64.powf(p[1] / 20.0);
    }
    Ok(pat)
}
