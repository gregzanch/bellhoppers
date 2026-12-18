//! Tabulated reflection coefficients (`RefCoef`).

use crate::error::{BhError, Result};
use crate::ldio::LdReader;
use crate::math::DEG_RAD;
use std::path::Path;

/// One row of a reflection coefficient table: angle (degrees), magnitude and phase (radians).
#[derive(Debug, Clone, Copy, Default)]
pub struct ReflCoef {
    pub theta: f64,
    pub r: f64,
    pub phi: f64,
}

/// Reads a `.brc` / `.trc` file (phase given in degrees in the file).
pub fn read_refl_coef(path: &Path, top: bool) -> Result<Vec<ReflCoef>> {
    let mut rd = LdReader::from_file(path).map_err(|_| {
        BhError::fatal(
            "ReadReflectionCoefficient",
            format!("Unable to open {} Reflection Coefficient file {}", if top { "Top" } else { "Bottom" }, path.display()),
        )
    })?;
    let mut n = 0usize;
    rd.record().usize(&mut n)?;
    if n < 2 {
        return Err(BhError::fatal(
            "ReadReflectionCoefficient",
            if top { "NTopPts must be at least 2" } else { "NBotPts must be at least 2" },
        ));
    }
    let mut tab = vec![ReflCoef::default(); n];
    {
        // a single READ with an implied DO: values may be laid out freely over the lines
        let mut rec = rd.record();
        for t in tab.iter_mut() {
            rec.f64(&mut t.theta)?;
            rec.f64(&mut t.r)?;
            rec.f64(&mut t.phi)?;
        }
    }
    for t in tab.iter_mut() {
        t.phi *= DEG_RAD;
    }
    Ok(tab)
}

/// `InterpolateReflectionCoefficient`: linear interpolation of magnitude and phase at
/// `theta` (degrees). Outside the tabulated domain the coefficient is set to zero.
#[inline]
pub fn interpolate_refl_coef(theta: f64, tab: &[ReflCoef]) -> (f64, f64) {
    let n = tab.len();
    let mut ileft = 0usize;
    let mut iright = n - 1;
    if theta < tab[ileft].theta || theta > tab[iright].theta {
        return (0.0, 0.0);
    }
    while ileft != iright - 1 {
        let imid = (ileft + iright + 2) / 2 - 1; // same midpoint as the 1-based original
        if tab[imid].theta > theta {
            iright = imid;
        } else {
            ileft = imid;
        }
    }
    let alpha = (theta - tab[ileft].theta) / (tab[iright].theta - tab[ileft].theta);
    (
        (1.0 - alpha) * tab[ileft].r + alpha * tab[iright].r,
        (1.0 - alpha) * tab[ileft].phi + alpha * tab[iright].phi,
    )
}
