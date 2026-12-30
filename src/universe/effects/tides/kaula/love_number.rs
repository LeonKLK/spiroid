use crate::constants::{GAS_CONSTANT, GRAVITATIONAL, PI, SECONDS_IN_DAY, SOLAR_LUMINOSITY};
use crate::universe::effects::tides::kaula::Mpq;
use crate::universe::particles::{ParticleT, Planet};
use sci_file::DataStore;

use serde::{Deserialize, Serialize};
use std::path::PathBuf;

use anyhow::{Result, bail};
use num_complex::{Complex, c64};

#[derive(Serialize, Deserialize, PartialEq, Debug, Default, Clone)]
pub enum ParticleComposition {
    #[default]
    None,
    Solid {
        solid_file: PathBuf,
        #[serde(skip)]
        solid_k2: DataStore<Complex<f64>>,
    },
    Liquid {
        liquid_file: PathBuf,
        #[serde(skip)]
        liquid_k2: DataStore<Complex<f64>>,
    },
    Composite {
        solid_file: PathBuf,
        #[serde(skip)]
        solid_k2: DataStore<Complex<f64>>,
        liquid_file: PathBuf,
        #[serde(skip)]
        liquid_k2: DataStore<Complex<f64>>,
    },
    // Convective envelope of a star, dissipating through the dynamical tide (inertial waves).
    // The love number spectrum is precomputed at the reference stellar spin `spin_spec`
    // and rescaled to the current stellar spin when it is fetched (see `compute_k2`).
    StarConvectiveEnvelope {
        spectrum_file: PathBuf,
        // Stellar spin at which the spectrum was computed (rad.s-1).
        // Read from the spectrum file itself (see `SpectrumFile`), not from the config.
        #[serde(skip)]
        spin_spec: f64,
        #[serde(skip)]
        spectrum_k2: DataStore<Complex<f64>>,
    },
    // Same as `StarConvectiveEnvelope`, but with a 2D spectrum (tidal frequency, stellar age),
    // each age with its own reference spin (see `SpectrumFile2D` and
    // `LoveNumber::stellar_spectrum_k2_at_age`).
    StarConvectiveEnvelopeEvolving {
        spectrum_file: PathBuf,
        // After loading: x = tidal frequency / stellar spin (dimensionless), y = stellar age (s),
        // data = (Re(k2), Im(k2) / spin_spec^2 of that age).
        #[serde(skip)]
        spectrum_k2: DataStore<Complex<f64>>,
    },
}

/// On-disk format of the tidal spectrum of the stellar dynamical tide
/// (`ParticleComposition::StarConvectiveEnvelope`).
///
/// Unlike the planetary solid/liquid files, which are a bare `DataStore`, a stellar
/// spectrum is only meaningful together with the stellar spin `spin_spec` it was
/// computed at: `compute_k2` rescales the tabulated love number from `spin_spec`
/// to the current stellar spin (frequency axis by `spin_spec / star_spin`,
/// Im(k2) by `(star_spin / spin_spec)^2`). Storing the spin inside the file means the
/// two can never be mismatched in a config.
///
/// The stored `x_vals` are dimensionless tidal frequencies (omega / `spin_spec`); they are
/// converted to rad.s-1 at the reference spin when loaded (see the load sites in main.rs).
///
/// This struct exists only at load time: its fields are moved into the
/// `StarConvectiveEnvelope` variant and the wrapper is dropped, so it has no cost
/// during the integration.
#[derive(Serialize, Deserialize, PartialEq, Debug, Default, Clone)]
pub struct SpectrumFile {
    /// Stellar spin at which the spectrum was computed (rad.s-1).
    pub spin_spec: f64,
    /// Complex l=m=2 love number k2 as a function of the tidal frequency.
    pub spectrum: DataStore<Complex<f64>>,
}

/// On-disk format of the tidal spectrum of the stellar dynamical tide that evolves with
/// the stellar age (`ParticleComposition::StarConvectiveEnvelopeEvolving`).
///
/// It follows the 2D love number files of the planetary tide (`Interpolate2D` with
/// `x_vals` = time in years and `y_vals` = tidal frequency), with two differences:
/// - `y_vals` are dimensionless tidal frequencies (omega / spin of the star), on one
///   grid shared by all ages;
/// - every age has its own reference spin: `spin_spec[i]` is the stellar spin (rad.s-1)
///   at which the spectrum of age `x_vals[i]` was computed.
///
/// `data` holds the complex love number k2, age by age (all frequencies of the first age,
/// then of the second, ...).
#[derive(Serialize, Deserialize, PartialEq, Debug, Default, Clone)]
pub struct SpectrumFile2D {
    /// Stellar spins at which the spectra were computed (rad.s-1), one per age.
    pub spin_spec: Vec<f64>,
    /// Complex l=m=2 love number k2 as a function of the stellar age and the tidal frequency.
    pub spectrum: DataStore<Complex<f64>>,
}

// Real and imaginary love numbers calculated each timestep.
#[derive(Serialize, Deserialize, PartialEq, Debug, Clone)]
pub(crate) struct LoveNumber {
    // Cache
    #[serde(skip)]
    #[serde(default = "love_number_k2_default")]
    k2: [Complex<f64>; 57],
}

fn love_number_k2_default() -> [Complex<f64>; 57] {
    [Complex::from(0.0); 57]
}

impl Default for LoveNumber {
    fn default() -> Self {
        Self {
            k2: love_number_k2_default(),
        }
    }
}

impl LoveNumber {
    /// Fetches the k2 love number from the cache for index of tuple (m, p, q).
    pub(crate) fn k2(&self, m: usize, p: usize, q: usize) -> Complex<f64> {
        // The cached data is stored in a 1D array, so the 3D coordinates are mapped to the 1D index.
        let index = Self::get_index(m, p, q);
        self.k2[index]
    }

    #[allow(clippy::cast_possible_truncation)]
    #[allow(clippy::cast_sign_loss)]
    fn get_index(m: usize, p: usize, q: usize) -> usize {
        // Truncation not applicable since the values are in [0..3).
        let pq_fac = Self::pq_fac(p as u8, q as u8);
        // Sign loss not applicable since the values are in [0..18]
        // Convert pq_fac from -9..=9 to 0..18
        let pq_fac = (pq_fac + 9) as usize;

        // Convert from 2d index of q_fac, m to 1d index (19 is number of possible q_fac values)
        pq_fac + m * 19
    }

    /// Sets the real and imaginary love number into the cache for index of tuple (m, p, q).
    fn set_k2(&mut self, m: u8, p: u8, q: u8, k2: Complex<f64>) {
        let index = Self::get_index(m.into(), p.into(), q.into());
        self.k2[index] = k2;
    }

    /// Clear the cache for the tidal frequencies in the range to be populated.
    fn clear_cache(&mut self, mpq: Mpq) {
        for q in mpq.q_min..mpq.q_max {
            for p in mpq.p_min..mpq.p_max {
                for m in mpq.m_min..mpq.m_max {
                    self.set_k2(m, p, q, c64(0.0, 0.0));
                }
            }
        }
    }

    fn pq_fac(p: u8, q: u8) -> i32 {
        let p = i32::from(p);
        // Convert q from 0..=14 to -7..=7
        let q = i32::from(q) - 7;

        2 - 2 * p + q
    }

    #[allow(clippy::cast_possible_truncation)]
    // sigma_2mpq = (2 - 2p + q) n - m Omega, with n the orbital mean motion and
    // Omega the spin of the tidally deformed body.
    fn tidal_excitation_frequency_mode_sigma_2mpq(
        tidal_deformed_body: &impl ParticleT,
        orbit: &Planet,
        m: u8,
        p: u8,
        q: u8,
    ) -> f64 {
        let pq_fac = f64!(Self::pq_fac(p, q));
        let m = f64!(m);
        pq_fac * orbit.mean_motion() - m * tidal_deformed_body.spin()
    }

    /// Recomputes all the love number values.
    // Called at each time step to cache love numbers for that iteration, to prevent duplicate calculations.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn refresh_cache(
        &mut self,
        time: f64,
        tidal_deformed_body: &impl ParticleT,
        tidal_perturber: &impl ParticleT,
        orbit: &Planet,
        particle_type: &ParticleComposition,
        thermal_tide_model: &ThermalTideAtmosphereModel,
        mpq: Mpq,
    ) -> Result<()> {
        let mut k2;
        self.clear_cache(mpq);
        // This internal cache acts as an allocation free hash table, where the index (key) is derived from (q_fac, m) and value is the k2
        // for the associated tidal frequency.
        // If the array value is zero, the cache is assumed to not been filled. Tidal frequency of zero is not calculated,
        // so the (possible) false cache miss is insignificant.
        // There are only 19 possible q_fac values (-9..=9) for each m value (0..=2), which means
        // only 57 calculations are done instead of the full 135 (q = 15 * p = 3 * m = 3) iterations of the loop.
        for q in mpq.q_min..mpq.q_max {
            for p in mpq.p_min..mpq.p_max {
                for m in mpq.m_min..mpq.m_max {
                    // Use the value in the cache if it exists.
                    k2 = self.k2(m.into(), p.into(), q.into());
                    if k2 == c64(0.0, 0.0) {
                        // Cache miss, compute k2
                        let w_2lmpq = Self::tidal_excitation_frequency_mode_sigma_2mpq(
                            tidal_deformed_body,
                            orbit,
                            m,
                            p,
                            q,
                        );
                        k2 = Self::compute_k2(
                            time,
                            w_2lmpq,
                            tidal_deformed_body,
                            tidal_perturber,
                            orbit,
                            particle_type,
                            thermal_tide_model,
                        )?;
                        // Add to cache
                        self.set_k2(m, p, q, k2);
                    }
                }
            }
        }
        Ok(())
    }

    // Select the love number calculation based on the composition of the tidally deformed body.
    fn compute_k2(
        time: f64,
        tidal_frequency: f64,
        tidal_deformed_body: &impl ParticleT,
        tidal_perturber: &impl ParticleT,
        orbit: &Planet,
        particle_type: &ParticleComposition,
        thermal_tide_model: &ThermalTideAtmosphereModel,
    ) -> Result<Complex<f64>> {
        // Depending on inteprolation table, a 1D (tidal_frequency) or 2D (tidal_frequency, time) interpolator is used.
        let k2 = match particle_type {
            ParticleComposition::None => unreachable!(),
            // Pure solid planet
            ParticleComposition::Solid { solid_k2, .. } => {
                solid_k2.fetch_2d(abs!(tidal_frequency), time)?
            }
            // Pure liquid planet
            ParticleComposition::Liquid { liquid_k2, .. } => {
                liquid_k2.fetch_2d(abs!(tidal_frequency), time)?
            }
            // Composite planet
            ParticleComposition::Composite {
                solid_k2,
                liquid_k2,
                ..
            } => {
                solid_k2.fetch_2d(abs!(tidal_frequency), time)?
                    + liquid_k2.fetch_2d(abs!(tidal_frequency), time)?
            }
            // Stellar convective envelope, with the spectrum precomputed at the reference spin `spin_spec`.
            // The tidally deformed body of the stellar tide is the star,
            // so the spin of the deformed body is the stellar spin. This requires the
            // caller to pass the star as `tidal_deformed_body` (see `Kaula::refresh`).
            ParticleComposition::StarConvectiveEnvelope {
                spin_spec,
                spectrum_k2,
                ..
            } => {
                return Self::stellar_spectrum_k2(
                    tidal_frequency,
                    tidal_deformed_body.spin(),
                    *spin_spec,
                    spectrum_k2,
                );
            }
            // Stellar convective envelope with a spectrum that evolves with the stellar age.
            ParticleComposition::StarConvectiveEnvelopeEvolving { spectrum_k2, .. } => {
                return Self::stellar_spectrum_k2_at_age(
                    time,
                    tidal_frequency,
                    tidal_deformed_body.spin(),
                    spectrum_k2,
                );
            }
        };

        // Real part of love number is always negative.
        // Imaginary part of love number is sign dependent on the freqency.
        let tidal_deformed_body_k2 = c64(-k2.re, tidal_frequency.signum() * k2.im);
        let atmosphere_k2 = thermal_tide_model.imaginary_atmosphere(
            tidal_frequency,
            tidal_deformed_body,
            tidal_perturber,
            orbit,
        );

        Ok(tidal_deformed_body_k2 + atmosphere_k2)
    }

    // Love number of the stellar convective envelope from ONE spectrum precomputed at the
    // reference spin `spin_spec`, rescaled to the current stellar spin `star_spin`.
    fn stellar_spectrum_k2(
        tidal_frequency: f64,
        star_spin: f64,
        spin_spec: f64,
        spectrum_k2: &DataStore<Complex<f64>>,
    ) -> Result<Complex<f64>> {
        // Frequency part of the rescaling: the reference spectrum is evaluated at
        // the tidal frequency rescaled by (spin_spec / star_spin), so that the
        // features of the inertial waves (resonances, the |sigma| <= 2 * spin
        // propagation window) stay at a fixed sigma / spin.
        let omega_bar = tidal_frequency * (spin_spec / star_spin);
        // The spectrum of inertial waves is not antisymmetric in the tidal frequency
        // (prograde and retrograde forcing differ), so the table covers both signs
        // and is fetched at the SIGNED frequency: no abs, no signum reconstruction.
        let k2 = match spectrum_k2 {
            DataStore::Interpolate1D(interpolator) => {
                // Outside the tabulated frequency range the edge value is used.
                let x_vals = interpolator.x_vals();
                interpolator.interpolate(omega_bar.clamp(x_vals[0], x_vals[x_vals.len() - 1]))?
            }
            _ => spectrum_k2.fetch_1d(omega_bar)?,
        };
        // Amplitude part of the rescaling, applied to the dissipative part only:
        // the real part is the hydrostatic love number and does not depend on the spin.
        let rescale = (star_spin / spin_spec).powi(2);
        Ok(c64(-k2.re, k2.im * rescale))
    }

    // Love number of the stellar convective envelope from a 2D spectrum (tidal frequency,
    // stellar age), each age precomputed at its own reference spin.
    // The table is prepared in `Kaula::load_spectrum_file`: x = sigma / spin (dimensionless),
    // y = age (s), data = (Re(k2), Im(k2) / spin_spec^2). The bilinear interpolation is then
    // the same as evaluating the spectrum of each of the two bracketing ages on its own
    // (same sigma / spin, own amplitude rescaling (star_spin / spin_spec)^2, as in
    // `stellar_spectrum_k2`) and interpolating the two values linearly in age.
    // Outside the tabulated frequencies and ages the edge values are used.
    fn stellar_spectrum_k2_at_age(
        time: f64,
        tidal_frequency: f64,
        star_spin: f64,
        spectrum_k2: &DataStore<Complex<f64>>,
    ) -> Result<Complex<f64>> {
        let DataStore::Interpolate2D(interpolator) = spectrum_k2 else {
            bail!("StarConvectiveEnvelopeEvolving needs an `Interpolate2D` spectrum.");
        };
        let (x_vals, ages) = (interpolator.x_vals(), interpolator.y_vals());
        let k2 = interpolator.interpolate(
            (tidal_frequency / star_spin).clamp(x_vals[0], x_vals[x_vals.len() - 1]),
            time.clamp(ages[0], ages[ages.len() - 1]),
        )?;
        Ok(c64(-k2.re, k2.im * star_spin.powi(2)))
    }
}

#[derive(Serialize, Deserialize, PartialEq, Debug, Clone, Default)]
pub enum ThermalTideAtmosphereModel {
    #[default]
    Disabled,
    Analytic,
    Auclair {
        surface_temperature: f64,
        radiative_frequency: f64, // [omega] Radiative thermal frequency of the atmosphere (s^-1).
    },
    AuclairScaling {
        surface_pressure: f64, // Surface pressure (Pa)
    },
    Leconte {
        thermal_tide_amplitude: f64, // [q_0] Amplitude of the atmospheric quadrupole (Pa)
        radiative_frequency: f64, // [omega] Radiative thermal frequency of the atmosphere (s^-1).
    },
}

impl ThermalTideAtmosphereModel {
    fn imaginary_atmosphere(
        &self,
        tidal_frequency: f64,
        tidal_deformed_body: &impl ParticleT,
        tidal_perturber: &impl ParticleT,
        orbit: &Planet,
    ) -> f64 {
        match self {
            ThermalTideAtmosphereModel::Disabled => 0.0,
            ThermalTideAtmosphereModel::Analytic => Self::imaginary_atmosphere_analytic(
                tidal_frequency,
                tidal_perturber,
                tidal_deformed_body,
                orbit,
            ),
            ThermalTideAtmosphereModel::Auclair {
                surface_temperature,
                radiative_frequency,
            } => Self::imaginary_atmosphere_auclair(
                *surface_temperature,
                *radiative_frequency,
                tidal_frequency,
                tidal_perturber,
                tidal_deformed_body,
                orbit,
            ),
            ThermalTideAtmosphereModel::AuclairScaling { surface_pressure } => {
                Self::imaginary_atmosphere_auclair_scaling(
                    *surface_pressure,
                    tidal_frequency,
                    tidal_perturber,
                    tidal_deformed_body,
                    orbit,
                )
            }
            ThermalTideAtmosphereModel::Leconte {
                thermal_tide_amplitude,
                radiative_frequency,
            } => Self::imaginary_atmosphere_leconte(
                *thermal_tide_amplitude,
                *radiative_frequency,
                tidal_frequency,
                tidal_perturber,
                tidal_deformed_body,
                orbit,
            ),
        }
    }

    // Auclair-desrotour 2017a Eq. 173
    // Values of physical parameter table 1
    fn imaginary_atmosphere_analytic(
        tidal_frequency: f64,
        tidal_perturber: &impl ParticleT,
        tidal_deformed_body: &impl ParticleT,
        orbit: &Planet,
    ) -> f64 {
        // Related to the first adiabatic exponent of the gas.
        let kappa = 0.286;
        let surface_temperature = 737.;
        // Radiative thermal frequency of the atmosphere (s^-1).
        let omega = 2_f64 * 3.77e-7;
        // Effective fraction of power absorbed by the atmosphere.
        let epsilon = 0.04;
        // Shape factor defined on the spatial distribution of tidal heat sources.
        let alpha = 0.2;

        let ra = 191.; // Specific gas constant
        // Imaginary part of the thermal Love number.
        // Auclair-Desrotour 2017b Eq. 5 + 6
        -(epsilon * alpha * tidal_perturber.luminosity() * orbit.semi_major_axis() * kappa)
            / (5.
                * tidal_perturber.mass()
                * ra
                * surface_temperature
                * tidal_deformed_body.radius())
            * tidal_frequency
            / (tidal_frequency.powi(2) + omega.powi(2))
    }

    // Thermal Love number
    // Auclair-Desrotour et al. (2017b) based on Equation 5 and 6
    fn imaginary_atmosphere_auclair(
        surface_temperature: f64,
        omega: f64,
        tidal_frequency: f64,
        tidal_perturber: &impl ParticleT,
        tidal_deformed_body: &impl ParticleT,
        orbit: &Planet,
    ) -> f64 {
        // Related to the first adiabatic exponent of the gas.
        let kappa = 0.286;
        // Effective fraction of power absorbed by the atmosphere.
        let epsilon = 0.04;
        // Shape factor defined on the spatial distribution of tidal heat sources.
        let alpha = 0.14;

        // Efficiency of dynamical (viscous) coupling between atmospheric layers
        let beta = 1.0;
        // Mean molar mass of the atmosphere
        let m_a = 43.45e-3;

        // Specific gas constant.
        let r_a = GAS_CONSTANT / m_a;
        let factor = -(4.0 / 32.0)
            * kappa
            * beta
            * alpha
            * epsilon
            * tidal_perturber.luminosity()
            * orbit.semi_major_axis()
            / (r_a * surface_temperature * tidal_perturber.mass() * tidal_deformed_body.radius());
        // Rescaled Radiative frequency
        let w_0 = omega * (tidal_perturber.luminosity() / SOLAR_LUMINOSITY).powf(0.75);
        // Maxwell-like frequency dependence
        let q_a = tidal_frequency / (tidal_frequency.powi(2) + w_0.powi(2));

        factor * q_a
    }

    // Thermal tide scaling model
    // Auclair-Desrotour et al. (2019) Sec. 5.3
    fn imaginary_atmosphere_auclair_scaling(
        surface_pressure: f64,
        tidal_frequency: f64,
        tidal_perturber: &impl ParticleT,
        tidal_deformed_body: &impl ParticleT,
        orbit: &Planet,
    ) -> f64 {
        // Avoid division by zero NaN.
        if tidal_frequency == 0. {
            0.
        } else {
            // scaling model for the atmospheric love number, Eq. 49
            let a1 = 0.734;
            let a2 = -1.;
            let b1 = 0.171;
            let b2 = -0.031;
            let btrans = -0.02;
            let d1 = 0.01;
            let d2 = 0.023;
            let chi1 = -0.277;
            let chi2 = 0.29;
            // Convert from Pa to Bar
            let surface_pressure_bar = surface_pressure / 100_000.;
            // Scaled thermal time scale and amplitude (using scaling formulation with fixed sma a = a_venus) Eq. 44 and 45
            // Scaled pressure Eq. 44
            let q_0 = 10_f64.powf(0.48 * log10!(surface_pressure_bar) + 2.87);
            // Scaled time-scale Eq. 45
            let tau_0 = 10.0_f64.powf(0.3 * log10!(surface_pressure_bar) + 0.038);

            // Scaled frequency Eq. 46
            let sigma = tidal_frequency * SECONDS_IN_DAY;
            let chi = log10!(abs!(tau_0 * sigma));
            // Activation funtions Eq. 48
            let f1 = 1.0 / (1.0 + ((chi - chi1) / d1).exp());
            let f2 = 1.0 / (1.0 + (-(chi - chi2) / d2).exp());

            // Parametrized function Eq. 24 and 47
            let f_par = (a1 * chi + b1) * f1 + (a2 * chi + b2) * f2 + btrans * (1.0 - f1 - f2);

            // Imaginary part of the spherical harmonic of surface pressure variations Eq. 46
            let imaginary_delta_pressure_2 = q_0 * 10.0_f64.powf(f_par) * tidal_frequency.signum();

            // Imaginary tidal love number associated with conversion factor derived from Leconte et al. 2015
            Self::imaginary_tidal_love_number_leconte(
                imaginary_delta_pressure_2,
                tidal_perturber,
                tidal_deformed_body,
                orbit,
            )
        }
    }

    // Imaginary part of the thermal Love number defined as Leconte et al. (2015)
    fn imaginary_atmosphere_leconte(
        thermal_tide_amplitude: f64,
        radiative_frequency: f64,
        tidal_frequency: f64,
        tidal_perturber: &impl ParticleT,
        tidal_deformed_body: &impl ParticleT,
        orbit: &Planet,
    ) -> f64 {
        let tmp = tidal_frequency / radiative_frequency;
        // Maxwell-like frequency dependence
        let q_a = thermal_tide_amplitude * (tmp / (1.0 + tmp.powi(2)));

        Self::imaginary_tidal_love_number_leconte(q_a, tidal_perturber, tidal_deformed_body, orbit)
    }

    // Imaginary part of the thermal Love number defined as Leconte et al. (2015)
    fn imaginary_tidal_love_number_leconte(
        frequency_dependence: f64,
        tidal_perturber: &impl ParticleT,
        tidal_deformed_body: &impl ParticleT,
        orbit: &Planet,
    ) -> f64 {
        -sqrt!(32.0 * PI / 15.0) * (orbit.semi_major_axis().powi(3) * tidal_deformed_body.radius())
            / (GRAVITATIONAL * tidal_perturber.mass() * tidal_deformed_body.mass())
            * frequency_dependence
    }
}

#[cfg(test)]
pub mod tests;

// References:
// Auclair-Desrotour 2017a https://doi.org/10.1051/0004-6361/201628252
// Auclair-Desrotour 2017b https://doi.org/10.1051/0004-6361/201628701
// Auclair-Desrotour et al. 2019 https://doi.org/10.1051/0004-6361/201834685
// Leconte et al. 2015 https://doi.org/10.48550/arXiv.1502.01952
