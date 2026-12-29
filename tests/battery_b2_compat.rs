//! Battery B2: incumbent compatibility fixtures (values in
//! `tests/fixtures/README.md`, recorded from the published
//! `pythagorean-hodographs` 0.5.4).
//!
//! Semantics (PREREG B2): *membership* — our spatial Hermite
//! SolutionSet for the fixture data must contain a branch whose
//! point/derivative/speed agree with the incumbent's recorded
//! outputs at t ∈ {0, ¼, ½, ¾, 1} to 2×10⁻⁵. The incumbent returns
//! one branch chosen by its own rule; a correct superset API must
//! contain that curve.

use pythagorean_hodograph::{PhCurve, SpatialPhQuintic, Vec3};

// (t, point, derivative, speed) — incumbent 0.5.4's own outputs.
const FIXTURE: [(f64, [f64; 3], [f64; 3], f64); 5] = [
    (0.0, [0.0, 0.0, 0.0], [0.2, 1.0, 0.0], 1.0198039),
    (
        0.25,
        [0.1559847, 0.2628178, 0.0075965],
        [1.0157017, 1.0040039, 0.0616756],
        1.4295027,
    ),
    (
        0.5,
        [0.4738024, 0.4571468, 0.0372616],
        [1.4304296, 0.4763272, 0.1922487],
        1.5198604,
    ),
    (
        0.75,
        [0.8145429, 0.4764723, 0.1077602],
        [1.1728866, -0.3388770, 0.3631061],
        1.2737136,
    ),
    (1.0, [1.0, 0.3, 0.2], [0.2, -1.0, 0.3], 1.0630145),
];

const TOL: f64 = 2e-5;

fn dist3(a: Vec3<f64>, b: [f64; 3]) -> f64 {
    ((a.x - b[0]).powi(2) + (a.y - b[1]).powi(2) + (a.z - b[2]).powi(2)).sqrt()
}

#[test]
fn b2_incumbent_curve_is_in_our_solution_set() {
    let set = SpatialPhQuintic::hermite_c1(
        Vec3::new(0.0, 0.0, 0.0),
        Vec3::new(0.2, 1.0, 0.0),
        Vec3::new(1.0, 0.3, 0.2),
        Vec3::new(0.2, -1.0, 0.3),
    )
    .unwrap();
    assert_eq!(set.len(), 4);
    let mut found = false;
    for sol in set.iter() {
        let c = &sol.curve;
        let ok = FIXTURE.iter().all(|(t, p, d, s)| {
            dist3(c.point(*t), *p) <= TOL
                && dist3(c.deriv(*t), *d) <= TOL
                && (c.speed(*t) - s).abs() <= TOL
        });
        if ok {
            found = true;
        }
    }
    assert!(
        found,
        "no branch of our SolutionSet matches the incumbent's curve"
    );
}

#[cfg(feature = "compat")]
mod compat_api {
    use glam::f32::Vec3;
    use pythagorean_hodograph::compat::{Curve3, Frame, QuinticPHCurve, Spline};

    /// The compat layer serves the incumbent's call patterns
    /// (Spline::hermite with a private-constructor segment type) and
    /// interpolates the same data.
    #[test]
    fn compat_surface_works() {
        let spline = Spline::<QuinticPHCurve>::hermite(&[
            (Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.2, 1.0, 0.0)),
            (Vec3::new(1.0, 0.3, 0.2), Vec3::new(0.2, -1.0, 0.3)),
        ]);
        assert_eq!(spline.segments.len(), 1);
        let p = spline.p(0.0);
        assert!(p.distance(Vec3::ZERO) < 1e-6);
        let p = spline.p(1.0);
        assert!(p.distance(Vec3::new(1.0, 0.3, 0.2)) < 1e-6);
        let q = spline.quat_unnormalized(0.5);
        assert!(q.length() > 0.0);
        let f = spline.frame(0.5);
        assert!((f.translation - glam::f32::Vec3A::from(spline.p(0.5))).length() < 1e-6);
        // arc_length in the compat layer vanishes at 0 (the
        // incumbent's does not — fixtures README records the defect).
        assert_eq!(spline.arc_length(0.0), 0.0);
    }
}
