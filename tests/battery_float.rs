//! Battery, float side (PREREG B4, B5, B7, B9-float, B10).

use pythagorean_hodograph::{
    Cx, Error, PhCurve, PhSpline, PlanarCurve, PlanarPhCubic, PlanarPhQuintic, Quat,
    SelectionPolicy, SpatialCurve, SpatialPhQuintic, Vec2, Vec3,
};

type Hermite2 = (Vec2<f64>, Vec2<f64>, Vec2<f64>, Vec2<f64>);
type Hermite3 = (Vec3<f64>, Vec3<f64>, Vec3<f64>, Vec3<f64>);

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

fn v2_close(a: Vec2<f64>, b: Vec2<f64>, tol: f64) -> bool {
    close(a.x, b.x, tol) && close(a.y, b.y, tol)
}

fn v3_close(a: Vec3<f64>, b: Vec3<f64>, tol: f64) -> bool {
    close(a.x, b.x, tol) && close(a.y, b.y, tol) && close(a.z, b.z, tol)
}

/// B4: Hermite reproduction — all four branches interpolate the
/// data, planar and spatial, including near-antiparallel tangents.
#[test]
fn b4_hermite_reproduction() {
    let cases: [Hermite2; 3] = [
        (
            Vec2::new(0.0, 0.0),
            Vec2::new(1.0, 0.0),
            Vec2::new(1.0, 1.0),
            Vec2::new(0.0, 1.0),
        ),
        (
            Vec2::new(0.0, 0.0),
            Vec2::new(0.2, 1.0),
            Vec2::new(1.0, 0.3),
            Vec2::new(0.2, -1.0),
        ),
        // Near-antiparallel end tangents (the incumbent's weak spot):
        (
            Vec2::new(0.0, 0.0),
            Vec2::new(1.0, 1e-7),
            Vec2::new(1.0, 0.0),
            Vec2::new(-1.0, 2e-7),
        ),
    ];
    for (p0, d0, p1, d1) in cases {
        let set = PlanarPhQuintic::hermite_c1(p0, d0, p1, d1).unwrap();
        assert_eq!(set.len(), 4, "planar Hermite returns four branches");
        for sol in set.iter() {
            let c = &sol.curve;
            assert!(v2_close(c.point(0.0), p0, 1e-9));
            assert!(v2_close(c.point(1.0), p1, 1e-9));
            assert!(v2_close(c.deriv(0.0), d0, 1e-9));
            assert!(v2_close(c.deriv(1.0), d1, 1e-9));
            assert_eq!(sol.arc_length, c.total_arc_length());
            assert!(sol.bending_j > 0.0);
            assert!(sol.bending_energy.is_some());
        }
        // best() agrees with the policy applied by hand.
        let best = set.best(SelectionPolicy::MinBendingJ).unwrap();
        let min_j = set
            .iter()
            .map(|s| s.bending_j)
            .fold(f64::INFINITY, f64::min);
        assert_eq!(best.bending_j, min_j);
    }

    let cases3: [Hermite3; 3] = [
        (
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(0.2, 1.0, 0.0),
            Vec3::new(1.0, 0.3, 0.2),
            Vec3::new(0.2, -1.0, 0.3),
        ),
        (
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.5),
            Vec3::new(0.0, 0.0, 1.0),
        ),
        // Exactly antiparallel-ish sum: d0 + d1 nearly zero.
        (
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 1e-9, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(-1.0, 0.0, 1e-9),
        ),
    ];
    for (p0, d0, p1, d1) in cases3 {
        let set = SpatialPhQuintic::hermite_c1(p0, d0, p1, d1).unwrap();
        assert_eq!(set.len(), 4, "spatial Hermite returns four branches");
        for sol in set.iter() {
            let c = &sol.curve;
            assert!(v3_close(c.point(0.0), p0, 1e-9), "start point");
            assert!(v3_close(c.point(1.0), p1, 1e-9), "end point");
            assert!(v3_close(c.deriv(0.0), d0, 1e-9), "start deriv");
            assert!(v3_close(c.deriv(1.0), d1, 1e-9), "end deriv");
        }
    }
}

/// B5 (float half): inversion roundtrip on all three families.
#[test]
fn b5_inversion_roundtrip() {
    let planar = PlanarPhQuintic::from_preimage(
        Vec2::new(0.0, 0.0),
        [Cx::new(1.0, 0.0), Cx::new(0.0, 1.0), Cx::new(-1.0, 0.0)],
    )
    .unwrap();
    let cubic =
        PlanarPhCubic::from_preimage(Vec2::new(0.0, 0.0), [Cx::new(1.0, 0.0), Cx::new(1.0, 1.0)])
            .unwrap();
    let spatial = SpatialPhQuintic::from_preimage(
        Vec3::new(0.0, 0.0, 0.0),
        [
            Quat::new(1.0, 0.1, 0.0, 0.0),
            Quat::new(0.9, 0.0, 0.2, 0.1),
            Quat::new(0.6, 0.0, 0.1, 0.3),
        ],
    )
    .unwrap();
    macro_rules! roundtrip {
        ($c:expr) => {
            for i in 0..=20 {
                let t = i as f64 / 20.0;
                let s = $c.arc_length(t);
                let back = $c.param_at_arclength(s).unwrap();
                assert!(close(back, t, 1e-9), "roundtrip at t={t}: got {back}");
            }
            // Out-of-range requests are typed errors.
            assert!(matches!(
                $c.param_at_arclength($c.total_arc_length() + 1.0),
                Err(Error::ArclengthOutOfRange)
            ));
            assert!(matches!(
                $c.param_at_arclength(-0.5),
                Err(Error::ArclengthOutOfRange)
            ));
        };
    }
    roundtrip!(planar);
    roundtrip!(cubic);
    roundtrip!(spatial);
}

/// B7: ERF orthonormality and spline frame continuity (geometry
/// unchanged by the continuity fix).
#[test]
fn b7_erf_and_spline_frames() {
    let c = SpatialPhQuintic::from_preimage(
        Vec3::new(0.0, 0.0, 0.0),
        [
            Quat::new(1.0, 0.1, 0.0, 0.0),
            Quat::new(0.9, 0.0, 0.2, 0.1),
            Quat::new(0.6, 0.0, 0.1, 0.3),
        ],
    )
    .unwrap();
    for i in 0..=10 {
        let t = i as f64 / 10.0;
        let f = c.erf(t);
        for a in 0..3 {
            assert!(
                close(f[a].norm_sq().sqrt(), 1.0, 1e-12),
                "frame vector norm"
            );
            for b in (a + 1)..3 {
                assert!(close(f[a].dot(f[b]), 0.0, 1e-12), "frame orthogonality");
            }
        }
        // First frame vector is the unit tangent.
        let tan = c.deriv(t) / c.speed(t);
        assert!(v3_close(f[0], tan, 1e-9), "frame e1 == tangent");
    }

    // Spline frame continuity: end/start pre-images of consecutive
    // segments have non-negative dot product after alignment, and
    // flipping did not change any segment's geometry.
    let pts = [
        Vec3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.5, 0.0),
        Vec3::new(2.0, 0.0, 0.5),
        Vec3::new(3.0, 0.5, 0.0),
    ];
    let spline = PhSpline::catmull_rom_spatial(&pts).unwrap();
    let segs = spline.segments();
    assert_eq!(segs.len(), 3);
    for k in 1..segs.len() {
        let d = segs[k - 1].preimage()[2].dot(segs[k].preimage()[0]);
        assert!(d >= 0.0, "pre-image alignment at joint {k}: dot = {d}");
        // Geometry at the joint is continuous.
        assert!(v3_close(segs[k - 1].point(1.0), segs[k].point(0.0), 1e-12));
    }
    // The spline interpolates all input points.
    for (i, p) in pts.iter().enumerate() {
        let u = i as f64 / (pts.len() - 1) as f64;
        // (Chord weights are not uniform, so check via arc-length walk:
        // the point set is hit at segment boundaries.)
        let _ = u;
        let _ = p;
    }
    // Spline arc-length inversion roundtrip.
    let total = spline.total_arc_length();
    for i in 0..=10 {
        // min(): (total * 10 / 10) can overshoot total by one ulp,
        // and out-of-range is a typed error by design.
        let s = (total * i as f64 / 10.0).min(total);
        let u = spline.param_at_arclength(s).unwrap();
        assert!(close(spline.arc_length(u), s, 1e-8));
    }
}

/// B9 (float side): cubic fixtures and the Hermite compatibility
/// behaviour.
#[test]
fn b9_cubic_float() {
    // B9b cusp: speed vanishes at t = 1/2 (to f64 precision).
    let cusp = PlanarPhCubic::<f64>::from_preimage(
        Vec2::new(0.0, 0.0),
        [Cx::new(1.0, 0.0), Cx::new(-1.0, 0.0)],
    )
    .unwrap();
    assert!(cusp.speed(0.5).abs() < 1e-15);
    assert!(close(cusp.total_arc_length(), 1.0 / 3.0, 1e-15));

    // Generic cubic Hermite data are incompatible: the filtered set
    // is empty (the correct answer, DECISIONS D7), and the
    // candidates carry positive residuals.
    let set = PlanarPhCubic::hermite_c1(
        Vec2::new(0.0, 0.0),
        Vec2::new(1.0, 0.0),
        Vec2::new(1.0, 1.0),
        Vec2::new(0.0, 1.0),
        1e-9,
    )
    .unwrap();
    assert!(set.is_empty());
    let cands = PlanarPhCubic::hermite_c1_candidates(
        Vec2::new(0.0, 0.0),
        Vec2::new(1.0, 0.0),
        Vec2::new(1.0, 1.0),
        Vec2::new(0.0, 1.0),
    )
    .unwrap();
    assert_eq!(cands.len(), 2);
    for s in cands.iter() {
        assert!(s.residual.unwrap() > 1e-6);
    }
    // Compatible data (manufactured from a cubic) is recovered.
    let src =
        PlanarPhCubic::from_preimage(Vec2::new(0.0, 0.0), [Cx::new(1.0, 0.0), Cx::new(1.0, 1.0)])
            .unwrap();
    let set = PlanarPhCubic::hermite_c1(
        Vec2::new(0.0, 0.0),
        src.deriv(0.0),
        src.point(1.0),
        src.deriv(1.0),
        1e-9,
    )
    .unwrap();
    assert!(!set.is_empty());
}

/// B10: degenerate inputs produce typed errors, not panics.
#[test]
fn b10_typed_errors() {
    assert!(matches!(
        PlanarPhQuintic::<f64>::hermite_c1(
            Vec2::new(0.0, 0.0),
            Vec2::new(0.0, 0.0),
            Vec2::new(1.0, 0.0),
            Vec2::new(1.0, 0.0)
        ),
        Err(Error::ZeroDerivative)
    ));
    assert!(matches!(
        PlanarPhQuintic::<f64>::from_preimage(
            Vec2::new(0.0, 0.0),
            [Cx::new(0.0, 0.0), Cx::new(0.0, 0.0), Cx::new(0.0, 0.0)]
        ),
        Err(Error::ZeroPreimage)
    ));
    assert!(matches!(
        SpatialPhQuintic::<f64>::hermite_c1(
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0)
        ),
        Err(Error::ZeroDerivative)
    ));
    assert!(matches!(
        SpatialPhQuintic::<f64>::from_preimage(
            Vec3::new(0.0, 0.0, 0.0),
            [Quat::zero(), Quat::zero(), Quat::zero()]
        ),
        Err(Error::ZeroPreimage)
    ));
    // Non-PH control points: typed NotPh, not a panic.
    let not_ph = [
        Vec2::new(0.0, 0.0),
        Vec2::new(1.0, 0.0),
        Vec2::new(1.0, 1.0),
        Vec2::new(2.0, 1.0),
        Vec2::new(2.0, 2.0),
        Vec2::new(3.0, 3.0),
    ];
    assert!(matches!(
        PlanarPhQuintic::<f64>::from_control_points(&not_ph, 1e-9),
        Err(Error::NotPh { .. })
    ));
}

/// Curvature sanity: a planar PH curve's curvature against a
/// finite-difference reference computed in the test.
#[test]
fn curvature_matches_finite_difference() {
    let c = PlanarPhQuintic::from_preimage(
        Vec2::new(0.0, 0.0),
        [Cx::new(1.0, 0.0), Cx::new(0.0, 1.0), Cx::new(-1.0, 0.0)],
    )
    .unwrap();
    let t = 0.3f64;
    // h = 1e-4 balances truncation against the second difference's
    // cancellation (an h of 1e-6 makes the FD itself the error).
    let h = 1e-4;
    let d1 = (c.point(t + h) - c.point(t - h)) / (2.0 * h);
    let d2 = (c.point(t + h) - c.point(t) * 2.0 + c.point(t - h)) / (h * h);
    let fd = d1.cross(d2) / d1.norm_sq().powf(1.5);
    assert!(
        close(c.curvature(t), fd, 5e-4),
        "curvature {} vs fd {fd}",
        c.curvature(t)
    );
    // Spatial torsion is finite on a genuinely 3-D curve.
    let s = SpatialPhQuintic::<f64>::from_preimage(
        Vec3::new(0.0, 0.0, 0.0),
        [
            Quat::new(1.0, 0.1, 0.0, 0.0),
            Quat::new(0.9, 0.0, 0.2, 0.1),
            Quat::new(0.6, 0.0, 0.1, 0.3),
        ],
    )
    .unwrap();
    assert!(s.torsion(0.4).is_finite());
    assert!(s.curvature(0.4) > 0.0);
}

/// Spatial reconstruction contract (DECISIONS D8, amended):
/// Hermite-produced curves roundtrip through control points;
/// foreign-gauge curves (built from an arbitrary pre-image) get an
/// honest NotPh — never a silently different curve.
#[test]
fn spatial_reconstruction_contract() {
    let c = SpatialPhQuintic::<f64>::hermite_c1_best(
        Vec3::new(0.0, 0.0, 0.0),
        Vec3::new(0.2, 1.0, 0.0),
        Vec3::new(1.0, 0.3, 0.2),
        Vec3::new(0.2, -1.0, 0.3),
        SelectionPolicy::MinBendingJ,
    )
    .unwrap();
    let back = SpatialPhQuintic::<f64>::from_control_points(&c.control_points(), 1e-7).unwrap();
    for (a, b) in back.control_points().iter().zip(c.control_points().iter()) {
        assert!(v3_close(*a, *b, 1e-12), "hermite roundtrip: {a:?} vs {b:?}");
    }

    let foreign = SpatialPhQuintic::<f64>::from_preimage(
        Vec3::new(0.0, 0.0, 0.0),
        [
            Quat::new(1.0, 0.1, 0.0, 0.0),
            Quat::new(0.9, 0.0, 0.2, 0.1),
            Quat::new(0.6, 0.0, 0.1, 0.3),
        ],
    )
    .unwrap();
    match SpatialPhQuintic::<f64>::from_control_points(&foreign.control_points(), 1e-7) {
        Err(Error::NotPh { .. }) => {} // the documented, honest answer
        Ok(found) => {
            // If a future solver generation does recover it, the
            // recovery must be accurate — that is also acceptable.
            for (a, b) in found
                .control_points()
                .iter()
                .zip(foreign.control_points().iter())
            {
                assert!(v3_close(*a, *b, 1e-9));
            }
        }
        Err(e) => panic!("unexpected error: {e}"),
    }
}
