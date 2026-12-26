use super::*;
use postcard;
use pretty_assertions::assert_eq;
use sci_file::{DataStore, OutputWriter, read_csv_rows_from_file, read_json_from_file};
use simulation::Integrator;
use simulation::simulation::InputConfig;
use std::path::Path;

fn test_simulation(simulation: impl AsRef<Path>) -> Universe {
    let mut simulation = initialise_test_simulation(simulation);

    // Initial values for the integrator.
    let y = simulation.system.integration_quantities();
    simulation
        .integrator
        .initialise(simulation.initial_time, simulation.final_time, &[y]);

    // Run the full integration.
    let _ = simulation
        .integrator
        .integrate(&mut simulation.system)
        .unwrap();

    simulation.system
}

// Reads a config and initialises its universe (data files, caches), without integrating.
pub(crate) fn initialise_test_simulation(
    simulation: impl AsRef<Path>,
) -> InputConfig<Universe, UniverseIntegral> {
    // Parse the config file.
    let mut simulation: InputConfig<Universe, UniverseIntegral> =
        read_json_from_file(&simulation).unwrap();
    // Load stellar evolution data from file.
    if let ParticleType::Star(star) = &mut simulation.system.central_body.kind {
        // Load stellar evolution data from file if stellar evolution is enabled.
        if let Some(star_file) = star.evolution_file() {
            // Maps every row of the csv file into a `StarCsv`.
            let mut stellar_data = read_csv_rows_from_file::<StarCsv>(star_file).unwrap();
            // Configure the stellar evolution interpolator.
            StarCsv::initialise(&mut stellar_data);
            let star_ages = StarCsv::ages(&stellar_data);
            star.initialise_evolution(&star_ages, &stellar_data)
                .unwrap();
        }
    }

    // Load love number data from file(s) if kaula tides are enabled.
    if let Some(kaula) = simulation.system.orbiting_body.tides.kaula_get_mut() {
        if kaula.interpolation_mode() {
            // Solid planet
            if let Some((solid_file, solid_k2)) = kaula.solid_file() {
                *solid_k2 = read_json_from_file(solid_file).unwrap();
                if let DataStore::Interpolate2D(interpolator_2d) = solid_k2 {
                    // Transpose the interpolator from (x:years, y:tidal_frequency) to (x:tidal_frequency, y:years)
                    interpolator_2d.transpose();
                    // Convert the time dimension of the 2D interpolation from years to seconds.
                    interpolator_2d
                        .y_vals_mut()
                        .iter_mut()
                        .for_each(|year| *year *= SECONDS_IN_YEAR);
                }
                solid_k2.dimension_check().unwrap();
            }
            // Liquid planet
            if let Some((liquid_file, liquid_k2)) = kaula.liquid_file() {
                *liquid_k2 = read_json_from_file(liquid_file).unwrap();
                if let DataStore::Interpolate2D(interpolator_2d) = liquid_k2 {
                    // Convert the time dimension of the 2D interpolation from years to seconds.
                    interpolator_2d
                        .y_vals_mut()
                        .iter_mut()
                        .for_each(|year| *year *= SECONDS_IN_YEAR);
                }
                liquid_k2.dimension_check().unwrap();
            }
            // Stellar convective envelope (dynamical tide of the star)
            if let Some((spectrum_file, spin_spec, spectrum_k2)) = kaula.spectrum_file() {
                let file: SpectrumFile = read_json_from_file(spectrum_file).unwrap();
                *spin_spec = file.spin_spec;
                *spectrum_k2 = file.spectrum;
                if let DataStore::Interpolate1D(interpolator) = spectrum_k2 {
                    // The file stores dimensionless tidal frequencies (omega / spin_spec);
                    // convert to rad.s-1 at the reference spin, as expected by `compute_k2`.
                    interpolator
                        .x_vals_mut()
                        .iter_mut()
                        .for_each(|x| *x *= file.spin_spec);
                }
                spectrum_k2.dimension_check().unwrap();
            }
        }
        if let ParticleType::Star(star) = &simulation.system.central_body.kind
            && let ParticleType::Planet(planet) = &simulation.system.orbiting_body.kind
        {
            kaula
                .initialise_cache(simulation.initial_time, star, planet, planet)
                .unwrap();
        }
    }

    // Load the love number spectrum if kaula tides are enabled on the star (stellar tide).
    if let Some(kaula) = simulation.system.central_body.tides.kaula_get_mut() {
        kaula.load_spectrum_file().unwrap();
        if let ParticleType::Star(star) = &simulation.system.central_body.kind
            && let ParticleType::Planet(planet) = &simulation.system.orbiting_body.kind
        {
            // Star is the tidally deformed body, planet the perturber and the orbit.
            kaula
                .initialise_cache(simulation.initial_time, planet, star, planet)
                .unwrap();
        }
    }

    // Initialise the universe (star, planet, etc).
    simulation
        .system
        .initialise(simulation.initial_time)
        .unwrap();

    simulation
}

fn compare_or_create(path: impl AsRef<Path> + std::fmt::Display, result: &Universe) {
    match read_json_from_file::<Universe>(&path) {
        Ok(expected) => {
            // Saved file exists, compare the results.
            // We roundtrip our `Universe` through serde before comparison
            // to reset fields that are not serialized (serde skip_serializing)
            // (i.e. interpolation data read from file, internal buffers).
            let tmp = serde_json::to_string(&result).unwrap();
            let result: Universe = serde_json::from_str(&tmp).unwrap();
            assert_eq!(expected, result);
        }
        Err(err) => {
            match err {
                sci_file::Error::FileIo(_) => {
                    // Saved file does not exist save the results.
                    let mut writer = OutputWriter::new(&path).unwrap();
                    writer.write(&result).unwrap();
                    panic!("comparison file `{path}` did not exist, so it was created");
                }
                _ => {
                    dbg!(&err);
                    panic!(
                        "the comparison file `{path}` is corrupt or has invalid structure. if it contains 'null' values, the value was probably NaN or inifinity"
                    );
                }
            }
        }
    }
}

#[test]
fn serde_roundtrip() {
    let (config, _) = make_testcase_paths("all_effects");

    let config: InputConfig<Universe, UniverseIntegral> = read_json_from_file(&config).unwrap();
    let universe = config.system;

    let tmp = serde_json::to_string(&universe).unwrap();
    let serde_universe: Universe = serde_json::from_str(&tmp).unwrap();

    assert_eq!(universe, serde_universe)
}

#[test]
fn postcard_roundtrip() {
    let (config, _) = make_testcase_paths("all_effects");

    let config: InputConfig<Universe, UniverseIntegral> = read_json_from_file(&config).unwrap();
    let universe = config.system;

    let tmp = postcard::to_stdvec(&universe).unwrap();
    let postcard_universe: Universe = postcard::from_bytes(&tmp).unwrap();

    assert_eq!(universe, postcard_universe)
}

#[test]
fn postcard_vs_serde() {
    let (config, _) = make_testcase_paths("all_effects");

    let universe = test_simulation(config);

    let tmp = serde_json::to_string(&universe).unwrap();
    let serde_universe: Universe = serde_json::from_str(&tmp).unwrap();

    let tmp = postcard::to_stdvec(&universe).unwrap();
    let postcard_universe: Universe = postcard::from_bytes(&tmp).unwrap();

    assert_eq!(serde_universe, postcard_universe)
}

fn make_testcase_paths(testcase: &str) -> (String, String) {
    let config = format!("examples/{}.conf", testcase);
    let expected = format!("examples/{}_{}.json", testcase, "expected");
    (config, expected)
}

#[test]
fn example_no_effects_starevol() {
    let (config, expected) = make_testcase_paths("no_effects_starevol");
    let result = test_simulation(&config);
    compare_or_create(&expected, &result);
}

#[test]
fn example_star_equilibrium_tides() {
    let (config, expected) = make_testcase_paths("star_equilibrium_tides");
    let result = test_simulation(&config);
    compare_or_create(&expected, &result);
}

#[test]
fn example_magnetic() {
    let (config, expected) = make_testcase_paths("magnetic");
    let result = test_simulation(&config);
    compare_or_create(&expected, &result);
}

#[test]
fn example_magnetic_tides() {
    let (config, expected) = make_testcase_paths("magnetic_tides");
    let result = test_simulation(&config);
    compare_or_create(&expected, &result);
}

#[test]
fn example_planet_kaula_solid_tides_1d_interpolation() {
    let (config, expected) = make_testcase_paths("planet_kaula_solid_tides_1d_interpolation");
    let result = test_simulation(&config);
    compare_or_create(&expected, &result);
}

#[test]
fn example_planet_kaula_solid_tides_2d_interpolation() {
    let (config, expected) = make_testcase_paths("planet_kaula_solid_tides_2d_interpolation");
    let result = test_simulation(&config);
    compare_or_create(&expected, &result);
}

// Planetary tide with the constant time lag model (planet = deformed body), coplanar.
// Jupiter at 0.05 AU, e = 0.1, pseudo-synchronous spin, star without tides.
#[test]
fn example_planet_constant_time_lag_tides() {
    let (config, expected) = make_testcase_paths("planet_constant_time_lag_tides");
    let result = test_simulation(&config);
    compare_or_create(&expected, &result);
}

// Stellar dynamical tide with the kaula model (star = deformed body), coplanar.
// 1 Msun star, P_rot = 1.2 d at 5 Myr (the spin of the spectrum), 5 Mearth planet at 0.03 AU.
#[test]
fn example_star_kaula_tides() {
    let (config, expected) = make_testcase_paths("star_kaula_tides");
    let result = test_simulation(&config);
    compare_or_create(&expected, &result);
}

#[test]
fn example_all_effects() {
    let (config, expected) = make_testcase_paths("all_effects");
    let result = test_simulation(&config);
    compare_or_create(&expected, &result);
}

#[test]
fn example_mesa() {
    let (config, expected) = make_testcase_paths("mesa");
    let result = test_simulation(&config);
    compare_or_create(&expected, &result);
}

#[test]
fn example_zahn() {
    let (config, expected) = make_testcase_paths("star_zahn_tides_mesa");
    let result = test_simulation(&config);
    compare_or_create(&expected, &result);
}

#[test]
fn example_mercury_general_relativity_precession() {
    let (config, expected) = make_testcase_paths("mercury_general_relativity_precession");
    let result = test_simulation(&config);
    compare_or_create(&expected, &result);
}
