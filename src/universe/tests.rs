// Tests setup
pub static TEST_TIME: f64 = 3.15576e17;
// 9 Gyr: inside the 2026 STAREVOL solar track, which ends at 9.67 Gyr (before TEST_TIME).
pub static TEST_TIME_MODE_FROMFILE: f64 = 2.840184e17;
pub static TEST_DISK_LIFETIME: f64 = 78325963200000.;
pub static DISK_IS_DISSIPATED: bool = !(TEST_TIME < TEST_DISK_LIFETIME);

// Guard for integrator states outside the bound orbit (e >= 1).
// Example: stellar Kaula tide, 5 Mearth planet at 0.03 AU, disk already dissipated.
#[cfg(test)]
mod eccentricity_above_one {
    use crate::System;
    use crate::tests::initialise_test_simulation;
    use crate::universe::UniverseIntegral;

    // A TRIAL state with e^2 >= 1 must not abort the run with NaN derivatives: the planet
    // derivatives are not evaluated (all zero), the star derivatives stay finite, and the
    // planet is not destroyed (the next valid state is evaluated normally).
    #[test]
    fn trial_state_is_skipped_without_nan() {
        let mut simulation = initialise_test_simulation("examples/star_kaula_tides.conf");
        let time = simulation.initial_time;
        let valid = simulation.system.integration_quantities();
        let mut dy = [UniverseIntegral::default()];

        // Valid state with a small eccentricity: the tide acts on the orbit.
        let mut eccentric = valid;
        eccentric.orbiting_body.eccentricity = 0.01;
        simulation.system.derive(time, &[eccentric], &mut dy).unwrap();
        assert!(dy[0].orbiting_body.semi_major_axis != 0.0);
        assert!(dy[0].orbiting_body.eccentricity != 0.0);
        let star_derivative = dy[0].central_body;

        for eccentricity_squared in [1.0, 1.2, 320.0_f64.powi(2), f64::NAN] {
            let mut trial = valid;
            trial.orbiting_body.eccentricity = eccentricity_squared;
            simulation.system.derive(time, &[trial], &mut dy).unwrap();
            assert!(!dy[0].denormal_check());
            assert_eq!(dy[0].orbiting_body.semi_major_axis, 0.0);
            assert_eq!(dy[0].orbiting_body.eccentricity, 0.0);
            assert_eq!(dy[0].orbiting_body.pericentre_omega, 0.0);
            assert!(dy[0].central_body.convective_zone_angular_momentum.is_finite());
        }

        // Back on the valid state: same derivatives as before the invalid trial states.
        simulation.system.derive(time, &[eccentric], &mut dy).unwrap();
        assert!(dy[0].orbiting_body.semi_major_axis != 0.0);
        assert!(dy[0].orbiting_body.eccentricity != 0.0);
        assert_eq!(dy[0].central_body, star_derivative);
    }

    // An ACCEPTED state with e^2 >= 1 is refused with an error (never kept silently).
    #[test]
    fn accepted_state_is_refused() {
        let mut simulation = initialise_test_simulation("examples/star_kaula_tides.conf");
        let time = simulation.initial_time;
        let valid = simulation.system.integration_quantities();
        assert!(System::update(&mut simulation.system, time, &[valid]).is_ok());

        for eccentricity_squared in [1.0, 1.2, f64::NAN] {
            let mut accepted = valid;
            accepted.orbiting_body.eccentricity = eccentricity_squared;
            let error = System::update(&mut simulation.system, time, &[accepted]).unwrap_err();
            assert!(error.to_string().contains("eccentricity >= 1"));
        }
    }
}
