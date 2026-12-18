//! Attenuation conversions (`AttenMod`): user units to a complex sound speed, volume
//! attenuation formulas, and the grain-size to geoacoustic conversion.

use crate::error::{BhError, Result};
use crate::math::{C64, PI};

/// One layer of biological attenuation (Diachok).
#[derive(Debug, Clone, Copy, Default)]
pub struct BioLayer {
    pub z1: f64,
    pub z2: f64,
    pub f0: f64,
    pub q: f64,
    pub a0: f64,
}

/// Parameters that drive the optional volume attenuation laws.
#[derive(Debug, Clone)]
pub struct AttenParams {
    /// Temperature (deg C), salinity (psu), pH and depth (m) for Francois-Garrison.
    pub t: f64,
    pub salinity: f64,
    pub ph: f64,
    pub z_bar: f64,
    pub bio: Vec<BioLayer>,
    pub beta_power_law: f64,
    pub ft: f64,
}

impl Default for AttenParams {
    fn default() -> Self {
        AttenParams { t: 20.0, salinity: 35.0, ph: 8.0, z_bar: 0.0, bio: Vec::new(), beta_power_law: 1.0, ft: 1.0e20 }
    }
}

impl AttenParams {
    /// Francois-Garrison volume attenuation in dB/km for a frequency in kHz.
    pub fn franc_garr(&self, f: f64) -> f64 {
        let (t, s, ph, z_bar) = (self.t, self.salinity, self.ph, self.z_bar);
        let c = 1412.0 + 3.21 * t + 1.19 * s + 0.0167 * z_bar;

        // Boric acid contribution
        let a1 = 8.86 / c * 10f64.powf(0.78 * ph - 5.0);
        let p1 = 1.0;
        let f1 = 2.8 * (s / 35.0).sqrt() * 10f64.powf(4.0 - 1245.0 / (t + 273.0));

        // Magnesium sulfate contribution
        let a2 = 21.44 * s / c * (1.0 + 0.025 * t);
        let p2 = 1.0 - 1.37e-4 * z_bar + 6.2e-9 * z_bar * z_bar;
        let f2 = 8.17 * 10f64.powf(8.0 - 1990.0 / (t + 273.0)) / (1.0 + 0.0018 * (s - 35.0));

        // Viscosity
        let p3 = 1.0 - 3.83e-5 * z_bar + 4.9e-10 * z_bar * z_bar;
        let a3 = if t < 20.0 {
            4.937e-4 - 2.59e-5 * t + 9.11e-7 * t * t - 1.5e-8 * t * t * t
        } else {
            3.964e-4 - 1.146e-5 * t + 1.45e-7 * t * t - 6.5e-10 * t * t * t
        };

        a1 * p1 * (f1 * f * f) / (f1 * f1 + f * f) + a2 * p2 * (f2 * f * f) / (f2 * f2 + f * f) + a3 * p3 * f * f
    }

    /// `CRCI`: converts a real wave speed and an attenuation in user units to a complex
    /// wave speed (with positive imaginary part).
    ///
    /// `atten_unit[0]` selects the unit (`N` nepers/m, `M` dB/m, `m` dB/m power law,
    /// `F` dB/(m kHz), `W` dB/wavelength, `Q` quality factor, `L` loss parameter);
    /// `atten_unit[1]` optionally adds volume attenuation (`T` Thorp, `F` Francois-Garrison,
    /// `B` biological).
    pub fn crci(&self, z: f64, c: f64, alpha: f64, freq: f64, freq0: f64, atten_unit: [u8; 2]) -> Result<C64> {
        let omega = 2.0 * PI * freq;
        let beta = self.beta_power_law;
        let ft = self.ft;

        // Convert to Nepers/m
        let mut alpha_t = 0.0;
        match atten_unit[0] {
            b'N' => alpha_t = alpha,
            b'M' => alpha_t = alpha / 8.6858896,
            b'm' => {
                alpha_t = alpha / 8.6858896;
                if freq < ft {
                    alpha_t *= (freq / freq0).powf(beta);
                } else {
                    alpha_t *= (freq / freq0) * (ft / freq0).powf(beta - 1.0);
                }
            }
            b'F' => alpha_t = alpha * freq / 8685.8896,
            b'W' => {
                if c != 0.0 {
                    alpha_t = alpha * freq / (8.6858896 * c);
                }
            }
            b'Q' => {
                if c * alpha != 0.0 {
                    alpha_t = omega / (2.0 * c * alpha);
                }
            }
            b'L' => {
                if c != 0.0 {
                    alpha_t = alpha * omega / c;
                }
            }
            _ => {}
        }

        // added volume attenuation
        match atten_unit[1] {
            b'T' => {
                let f2 = (freq / 1000.0) * (freq / 1000.0);
                // Updated formula from JKPS Eq. 1.34 (dB/km); note the single precision
                // literals of the original source
                let thorp = 3.3e-3 + (0.11_f32 as f64) * f2 / (1.0 + f2) + 44.0 * f2 / (4100.0 + f2) + 3e-4 * f2;
                alpha_t += thorp / (8685.8896_f32 as f64);
            }
            b'F' => {
                let fg = self.franc_garr(freq / 1000.0);
                alpha_t += fg / (8685.8896_f32 as f64);
            }
            b'B' => {
                for b in &self.bio {
                    if z >= b.z1 && z <= b.z2 {
                        let a = b.a0 / ((1.0 - b.f0 * b.f0 / (freq * freq)).powi(2) + 1.0 / (b.q * b.q));
                        alpha_t += a / (8685.8896_f32 as f64);
                    }
                }
            }
            _ => {}
        }

        // Convert Nepers/m to equivalent imaginary sound speed
        alpha_t = alpha_t * c * c / omega;
        if alpha_t > c {
            return Err(BhError::fatal(
                "AttenMod : CRCI ",
                "The complex sound speed has an imaginary part > real part",
            ));
        }
        Ok(C64::new(c, alpha_t))
    }
}

/// `GrainSize_to_Geoacoustic` (UW-APL handbook): returns `( vr, rhor, alpha2_f )`,
/// the sound speed ratio, density ratio and attenuation for a grain size `mz` (phi units).
pub fn grain_size_to_geoacoustic(mz: f64) -> (f64, f64, f64) {
    // The Fortran source writes these coefficients as single precision literals.
    let s = |x: f32| x as f64;
    let (vr, rhor);
    if (-1.0..1.0).contains(&mz) {
        vr = s(0.002709) * mz * mz - s(0.056452) * mz + s(1.2778);
        rhor = s(0.007797) * mz * mz - s(0.17057) * mz + s(2.3139);
    } else if (1.0..s(5.3)).contains(&mz) {
        vr = s(-0.0014881) * mz.powi(3) + s(0.0213937) * mz * mz - s(0.1382798) * mz + s(1.3425);
        rhor = s(-0.0165406) * mz.powi(3) + s(0.2290201) * mz * mz - s(1.1069031) * mz + s(3.0455);
    } else {
        vr = s(-0.0024324) * mz + s(1.0019);
        rhor = s(-0.0012973) * mz + s(1.1565);
    }

    let alpha2_f = if (-1.0..0.0).contains(&mz) {
        s(0.4556)
    } else if (0.0..s(2.6)).contains(&mz) {
        s(0.4556) + s(0.0245) * mz
    } else if (s(2.6)..4.5).contains(&mz) {
        s(0.1978) + s(0.1245) * mz
    } else if (4.5..6.0).contains(&mz) {
        s(8.0399) - s(2.5228) * mz + s(0.20098) * mz * mz
    } else if (6.0..9.5).contains(&mz) {
        s(0.9431) - s(0.2041) * mz + s(0.0117) * mz * mz
    } else {
        s(0.0601)
    };
    (vr, rhor, alpha2_f)
}
