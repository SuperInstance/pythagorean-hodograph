//! Named repro tests for the outside-build findings filed against
//! `pythagorean-hodograph` 0.2.0 (ob-05, exact-geometry-cad).
//!
//! - **F5** — the public predicate (`PhVerdict::rational_speed()`) and
//!   the only reconstruction route (`from_control_points_exact`) told
//!   a CAD user opposite stories: the half-scaled PH cubic verified
//!   as PH with a rational speed, while the reconstruction refused
//!   with `NoPreimage`. The 0.2.1 predicate
//!   `exact::has_rational_preimage` makes the difference explicit.
//! - **F6** — the README described 0.1 (wrong version pin, "no
//!   offsets yet"). The claims the refreshed README makes are
//!   checked here where they are testable: planar offsets exist and
//!   are exact rational Bézier curves, and the exact verifier's
//!   degree scope is cubic and quintic.

#![cfg(feature = "exact")]

use pythagorean_hodograph::exact::{has_rational_preimage, verify_ph_planar, PhVerdict};
use pythagorean_hodograph::{
    Cx, Error, Field, PhCurve, PlanarPhCubic, PlanarPhQuintic, Rational, RationalBezier2, Vec2,
};

fn r(n: i64, d: i64) -> Rational {
    Rational::from_ratio(n, d)
}

/// The ob-05 F5 cubic fixture: pre-image `w = [1, i]`, control points
/// `(0,0), (1/3,0), (1/3,1/3), (0,1/3)`, arc length `2/3`.
fn cubic_ctrl() -> [Vec2<Rational>; 4] {
    [
        Vec2::new(r(0, 1), r(0, 1)),
        Vec2::new(r(1, 3), r(0, 1)),
        Vec2::new(r(1, 3), r(1, 3)),
        Vec2::new(r(0, 1), r(1, 3)),
    ]
}

/// The ob-05 F5 quintic fixture: pre-image `w = [1, i, -1]`, arc
/// length `7/15` (battery B1).
fn quintic_ctrl() -> [Vec2<Rational>; 6] {
    PlanarPhQuintic::from_preimage(
        Vec2::new(r(0, 1), r(0, 1)),
        [
            Cx::new(r(1, 1), r(0, 1)),
            Cx::new(r(0, 1), r(1, 1)),
            Cx::new(r(-1, 1), r(0, 1)),
        ],
    )
    .unwrap()
    .control_points()
}

/// Uniformly scale control points by `k` (a uniform scaling keeps a
/// PH curve PH; only the *pre-image* question changes).
fn scaled<const N: usize>(ctrl: &[Vec2<Rational>; N], k: &Rational) -> [Vec2<Rational>; N] {
    core::array::from_fn(|i| {
        Vec2::new(ctrl[i].x.clone() * k.clone(), ctrl[i].y.clone() * k.clone())
    })
}

/// The cubic of the fixture, as a curve object.
fn cubic_curve() -> PlanarPhCubic<Rational> {
    PlanarPhCubic::from_preimage(
        Vec2::new(r(0, 1), r(0, 1)),
        [Cx::new(r(1, 1), r(0, 1)), Cx::new(r(0, 1), r(1, 1))],
    )
    .unwrap()
}

/// F5: the half-scaled cubic is PH with a rational speed, and has no
/// pre-image in ℚ(i) — the predicate says so, and the reconstruction
/// agrees.
#[test]
fn f5_half_scaled_cubic_has_rational_speed_but_no_rational_preimage() {
    let ctrl = scaled(&cubic_ctrl(), &r(1, 2));

    // The verifier: still PH, with scale 1 (rational speed).
    let verdict = verify_ph_planar(&ctrl).unwrap();
    match &verdict {
        PhVerdict::Ph { scale, .. } => assert_eq!(*scale, r(1, 1)),
        _ => panic!("the half-scaled cubic is still a PH curve"),
    }
    assert!(verdict.rational_speed());

    // The reconstruction: refuses — the gap F5 is about.
    assert_eq!(
        PlanarPhCubic::from_control_points_exact(&ctrl).unwrap_err(),
        Error::NoPreimage
    );

    // The 0.2.1 predicate: the truth, without constructing anything.
    assert!(!has_rational_preimage(&ctrl).unwrap());
}

/// F5, quintic side: the same gap for the quintic fixture scaled by
/// `1/2` (its leading hodograph coefficient becomes `1/2`).
#[test]
fn f5_half_scaled_quintic_has_rational_speed_but_no_rational_preimage() {
    let ctrl = scaled(&quintic_ctrl(), &r(1, 2));

    let verdict = verify_ph_planar(&ctrl).unwrap();
    match &verdict {
        PhVerdict::Ph { scale, .. } => assert_eq!(*scale, r(1, 1)),
        _ => panic!("the half-scaled quintic is still a PH curve"),
    }
    assert!(verdict.rational_speed());

    assert_eq!(
        PlanarPhQuintic::from_control_points_exact(&ctrl).unwrap_err(),
        Error::NoPreimage
    );
    assert!(!has_rational_preimage(&ctrl).unwrap());
}

/// F5: the predicate agrees with the reconstruction on the curves
/// that *do* have a rational pre-image.
#[test]
fn f5_preimage_predicate_agrees_with_the_reconstruction() {
    let cubic = cubic_ctrl();
    assert!(has_rational_preimage(&cubic).unwrap());
    let c = PlanarPhCubic::from_control_points_exact(&cubic).unwrap();
    assert_eq!(&c.control_points(), &cubic);
    assert_eq!(c.total_arc_length(), r(2, 3));

    let quintic = quintic_ctrl();
    assert!(has_rational_preimage(&quintic).unwrap());
    let q = PlanarPhQuintic::from_control_points_exact(&quintic).unwrap();
    assert_eq!(&q.control_points(), &quintic);
    assert_eq!(q.total_arc_length(), r(7, 15));
}

/// F5: the offset of the half-scaled curve is rational all the same.
/// The offset `r + d·perp(r′)/σ` is invariant under a uniform
/// scaling of `r` (both `r′` and `σ` scale alike), so the offset
/// of the half-scaled curve at distance 1 is the half-scaled offset
/// of the original curve at distance 2 — a rational Bézier curve.
/// Checked against the defining conditions: perpendicular to the
/// tangent, and at the stated distance.
#[test]
fn f5_offset_of_the_half_scaled_cubic_is_rational() {
    let c = cubic_curve();
    let half = r(1, 2);

    // The original curve's offset at distance 2 …
    let off = c.offset(r(2, 1));
    // … with its Euclidean control points halved (weights are the
    // speed's Bernstein coefficients and stay put): that is the
    // half-scaled curve's offset at distance 1.
    let off_half = RationalBezier2::from_homogeneous(
        off.homogeneous_points()
            .iter()
            .map(|q| Vec2::new(q.x.clone() * half.clone(), q.y.clone() * half.clone()))
            .collect(),
        off.weights().to_vec(),
    )
    .unwrap();

    for (num, den) in [(0, 1), (1, 4), (1, 2), (3, 4), (1, 1)] {
        let t = r(num, den);
        let p = c.point(t.clone());
        let d = c.deriv(t.clone());
        let curve_pt = Vec2::new(p.x.clone() * half.clone(), p.y.clone() * half.clone());

        // The original offset, at distance 2.
        let o = off.point(t.clone());
        let dx = o.x.clone() - p.x.clone();
        let dy = o.y.clone() - p.y.clone();
        assert_eq!(dx.clone() * d.x.clone() + dy.clone() * d.y.clone(), r(0, 1));
        assert_eq!(dx.clone() * dx.clone() + dy.clone() * dy.clone(), r(4, 1));

        // The half-scaled curve's offset, at distance 1.
        let o = off_half.point(t.clone());
        let dx = o.x.clone() - curve_pt.x.clone();
        let dy = o.y.clone() - curve_pt.y.clone();
        assert_eq!(dx.clone() * d.x.clone() + dy.clone() * d.y.clone(), r(0, 1));
        assert_eq!(dx.clone() * dx.clone() + dy.clone() * dy.clone(), r(1, 1));
    }
}

/// F6: the README's 0.2 claims, where they are testable — planar
/// offsets exist and are exact rational Bézier curves, and the exact
/// verifier takes cubic or quintic control points only.
#[test]
fn f6_readme_claims_offsets_exist_and_the_verifier_scope_is_degree_3_and_5() {
    // Planar offsets exist (0.2) and are exact over ℚ.
    let c = cubic_curve();
    let off = c.offset(r(1, 1));
    assert_eq!(off.degree(), 5); // the cubic's offset is a degree-5 rational Bézier
    assert!(off.weights().iter().all(|w| !w.is_zero()));

    // The verifier's scope: degree 3 and 5 only.
    let quadratic = [
        Vec2::new(r(0, 1), r(0, 1)),
        Vec2::new(r(1, 1), r(0, 1)),
        Vec2::new(r(1, 1), r(1, 1)),
    ];
    assert!(matches!(
        verify_ph_planar(&quadratic),
        Err(Error::Unsupported { .. })
    ));
    let quartic = [
        Vec2::new(r(0, 1), r(0, 1)),
        Vec2::new(r(1, 3), r(0, 1)),
        Vec2::new(r(2, 3), r(1, 3)),
        Vec2::new(r(1, 3), r(1, 1)),
        Vec2::new(r(0, 1), r(1, 1)),
    ];
    assert!(matches!(
        verify_ph_planar(&quartic),
        Err(Error::Unsupported { .. })
    ));
}
