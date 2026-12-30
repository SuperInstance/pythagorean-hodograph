//! Acceptance suite, core (default features). Spec: design doc §3–§4, §6.
//! LOCKED: do not edit. If a test here looks wrong, stop and report it.

mod common;

use common::vectors::*;
use common::*;
use pythagorean_hodograph::*;

// ---------------------------------------------------------------- §4.1

#[test]
fn a01_inversion_meets_epsilon_contract_f64() {
    for cv in PLANAR_CURVES {
        let c = planar_from_w(cv.w);
        let total = c.total_arc_length();
        assert!(rel_close(total, cv.length, 1e-13), "{}: length", cv.name);
        for i in 0..=200 {
            let s = total * (i as f64) / 200.0;
            let t = c.param_at_arclength(s).unwrap();
            assert!((0.0..=1.0).contains(&t));
            assert!(
                (c.arc_length(t) - s).abs() <= 16.0 * f64::EPSILON * total,
                "{}: s={s} residual {}",
                cv.name,
                c.arc_length(t) - s
            );
        }
    }
}

#[test]
fn a02_inversion_meets_epsilon_contract_f32() {
    let c = PlanarPhQuintic::<f32>::from_preimage(
        Vec2::new(0.0, 0.0),
        [Cx::new(1.0, 0.0), Cx::new(0.0, 1.0), Cx::new(-1.0, 0.0)],
    )
    .unwrap();
    let total = c.total_arc_length();
    for i in 0..=100 {
        let s = total * (i as f32) / 100.0;
        let t = c.param_at_arclength(s).unwrap();
        assert!(
            (c.arc_length(t) - s).abs() <= 16.0 * f32::EPSILON * total,
            "s={s}"
        );
    }
}

#[test]
fn a03_warm_start_is_hint_independent() {
    for cv in PLANAR_CURVES {
        let c = planar_from_w(cv.w);
        let total = c.total_arc_length();
        for i in 1..50 {
            let s = total * (i as f64) / 50.0;
            let t0 = c.param_at_arclength(s).unwrap();
            for hint in [0.0, 0.13, 0.5, 0.97, 1.0, -3.0, 7.0] {
                let t = c.param_at_arclength_from(s, hint).unwrap();
                assert!((c.arc_length(t) - s).abs() <= 16.0 * f64::EPSILON * total);
                assert!((t - t0).abs() <= 1e-9, "{}: hint {hint}", cv.name);
            }
        }
        assert!(matches!(
            c.param_at_arclength_from(-1e-3, 0.5),
            Err(Error::ArclengthOutOfRange)
        ));
        assert!(matches!(
            c.param_at_arclength_from(total * 1.001, 0.5),
            Err(Error::ArclengthOutOfRange)
        ));
    }
}

// ---------------------------------------------------------------- §3.1 canonical branches

fn hermite_set(h: &HermiteCase) -> SolutionSet<PlanarPhQuintic<f64>> {
    PlanarPhQuintic::hermite_c1(v2(h.p0), v2(h.d0), v2(h.p1), v2(h.d1)).unwrap()
}

#[test]
fn a04_hermite_branches_match_reference_labels() {
    for (ci, h) in HERMITE.iter().enumerate() {
        let set = hermite_set(h);
        assert_eq!(set.len(), 4);
        assert!(!set.truncated());
        let scale = 1.0 + h.p1[0].abs().max(h.p1[1].abs()) + h.d0[0].abs().max(h.d0[1].abs());
        for (k, sol) in set.iter().enumerate() {
            assert_eq!(sol.branch as usize, k, "case {ci}: branches in label order");
            let want = &h.branches[k];
            let got = sol.curve.control_points();
            for (i, got_i) in got.iter().enumerate() {
                assert!(
                    dist2(got_i, &v2(want.ctrl[i])) <= 1e-10 * scale,
                    "case {ci} branch {k} control point {i}: {:?} vs {:?}",
                    got_i,
                    want.ctrl[i]
                );
            }
            let ar = sol
                .abs_rotation
                .expect("planar float branches carry abs_rotation");
            assert!(
                rel_close(ar, want.abs_rotation, 1e-9),
                "case {ci} branch {k}: R_abs {ar} vs {}",
                want.abs_rotation
            );
            assert!(
                rel_close(sol.bending_j, want.bending_j, 1e-9),
                "case {ci} branch {k}: J"
            );
            assert!(sol.bending_energy.is_some());
        }
    }
}

#[test]
fn a05_hermite_labels_are_similarity_invariant() {
    // Rotating, scaling and translating the data maps branch k to branch k.
    let mut rng = Rng(0x5eed_1229);
    for h in HERMITE.iter().take(7) {
        let base = hermite_set(h);
        for _ in 0..12 {
            let ang = rng.range(0.0, core::f64::consts::TAU);
            let sc = rng.range(0.2, 5.0);
            let (c, s) = (ang.cos() * sc, ang.sin() * sc);
            let tr = [rng.range(-3.0, 3.0), rng.range(-3.0, 3.0)];
            let m = |v: [f64; 2]| [c * v[0] - s * v[1], s * v[0] + c * v[1]];
            let mp = |v: [f64; 2]| {
                let r = m(v);
                [r[0] + tr[0], r[1] + tr[1]]
            };
            let set =
                PlanarPhQuintic::hermite_c1(v2(mp(h.p0)), v2(m(h.d0)), v2(mp(h.p1)), v2(m(h.d1)))
                    .unwrap();
            for (a, b) in base.iter().zip(set.iter()) {
                assert_eq!(a.branch, b.branch);
                let pa = a.curve.control_points();
                let pb = b.curve.control_points();
                for i in 0..6 {
                    let want = v2(mp([pa[i].x, pa[i].y]));
                    assert!(
                        dist2(&want, &pb[i]) <= 1e-9 * sc * 10.0,
                        "branch {} not invariant",
                        a.branch
                    );
                }
                assert!(rel_close(
                    a.abs_rotation.unwrap(),
                    b.abs_rotation.unwrap(),
                    1e-9
                ));
            }
        }
    }
}

#[test]
fn a06_branch_zero_is_good_in_domain_d() {
    for (i, d) in DOMAIN_D.iter().enumerate() {
        let set = PlanarPhQuintic::hermite_c1(v2(d.0), v2(d.1), v2(d.2), v2(d.3)).unwrap();
        let best = set.best(SelectionPolicy::MinAbsoluteRotation).unwrap();
        assert_eq!(best.branch, 0, "domain-D case {i}");
    }
}

#[test]
fn a07_default_policy_is_min_absolute_rotation() {
    assert_eq!(
        SelectionPolicy::default(),
        SelectionPolicy::MinAbsoluteRotation
    );
    for h in HERMITE {
        let set = hermite_set(h);
        let best = set.best(SelectionPolicy::MinAbsoluteRotation).unwrap();
        let min = set
            .iter()
            .map(|s| s.abs_rotation.unwrap())
            .fold(f64::INFINITY, f64::min);
        assert_eq!(best.abs_rotation.unwrap(), min);
        let via = PlanarPhQuintic::hermite_c1_best(
            v2(h.p0),
            v2(h.d0),
            v2(h.p1),
            v2(h.d1),
            SelectionPolicy::default(),
        )
        .unwrap();
        assert_eq!(via.control_points(), best.curve.control_points());
    }
    // Splines use the default policy.
    let pts = [
        Vec2::new(0.0, 0.0),
        Vec2::new(1.0, 0.8),
        Vec2::new(2.2, -0.3),
        Vec2::new(3.0, 0.5),
    ];
    let sp = PhSpline::catmull_rom_planar(&pts).unwrap();
    let seg1 = PlanarPhQuintic::hermite_c1_best(
        pts[1],
        (pts[2] - pts[0]) / 2.0,
        pts[2],
        (pts[3] - pts[1]) / 2.0,
        SelectionPolicy::default(),
    )
    .unwrap();
    assert_eq!(sp.segments()[1].control_points(), seg1.control_points());
}

// ---------------------------------------------------------------- §3.2 closed forms

#[test]
fn a08_absolute_rotation_closed_form() {
    for cv in PLANAR_CURVES {
        let c = planar_from_w(cv.w);
        let ar = c.absolute_rotation();
        assert!(
            rel_close(ar, cv.abs_rotation, 1e-11),
            "{}: {ar} vs {}",
            cv.name,
            cv.abs_rotation
        );
    }
    // w = (1, i, -1): the tangent turns exactly once.
    let c1 = planar_from_w([[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0]]);
    assert!((c1.absolute_rotation() - 1.0).abs() < 1e-14);
    // A straight segment (w constant) does not turn.
    let line = planar_from_w([[1.0, 0.5], [1.0, 0.5], [1.0, 0.5]]);
    assert_eq!(line.absolute_rotation(), 0.0);
    // A real root of w is a stationary point, not a cusp: finite, and
    // here zero (w = 1 - 2t, a straight segment with σ(1/2) = 0).
    let stat = planar_from_w([[1.0, 0.0], [0.0, 0.0], [-1.0, 0.0]]);
    let r = stat.absolute_rotation();
    assert!(r.is_finite() && r.abs() < 1e-14, "{r}");
    // Cubic.
    let cub = PlanarPhCubic::<f64>::from_preimage(
        Vec2::new(0.0, 0.0),
        [Cx::new(1.0, 0.0), Cx::new(1.0, 1.0)],
    )
    .unwrap();
    // arg w goes from 0 to π/4 monotonically: θ turns by π/2 = 1/4 turn.
    assert!((cub.absolute_rotation() - 0.25).abs() < 1e-14);
}

#[test]
fn a09_inflections_and_curvature_extrema() {
    for cv in PLANAR_CURVES {
        let c = planar_from_w(cv.w);
        let inf = c.inflections();
        assert_eq!(
            inf.len(),
            cv.inflections.len(),
            "{}: inflection count",
            cv.name
        );
        for (a, b) in inf.iter().zip(cv.inflections) {
            assert!((a - b).abs() < 1e-9, "{}: inflection {a} vs {b}", cv.name);
            assert!(c.curvature(*a).abs() < 1e-6 * (1.0 + c.curvature(0.0).abs()));
        }
        let ext = c.curvature_extrema();
        assert_eq!(
            ext.len(),
            cv.curvature_extrema.len(),
            "{}: extrema count",
            cv.name
        );
        for (a, b) in ext.iter().zip(cv.curvature_extrema) {
            assert!((a - b).abs() < 1e-8, "{}: extremum {a} vs {b}", cv.name);
            // κ really is stationary there (central difference).
            let h = 1e-5;
            let dk = (c.curvature(a + h) - c.curvature(a - h)) / (2.0 * h);
            assert!(
                dk.abs() < 1e-4 * (1.0 + c.curvature(*a).abs()),
                "{}: dκ = {dk}",
                cv.name
            );
        }
    }
}

#[test]
fn a10_planar_cubic_is_regular() {
    // 0.1 documented planar PH cubics as cuspidal; they are regular.
    let c = PlanarPhCubic::<f64>::from_preimage(
        Vec2::new(0.0, 0.0),
        [Cx::new(1.0, 0.0), Cx::new(1.0, 1.0)],
    )
    .unwrap();
    for i in 0..=100 {
        assert!(c.speed(i as f64 / 100.0) >= 1.0 - 1e-12);
    }
}

// ---------------------------------------------------------------- §5 offsets (float)

#[test]
fn a11_offsets_are_at_distance_d_float() {
    for cv in PLANAR_CURVES {
        let c = planar_from_w(cv.w);
        for d in [0.05, -0.2, 1.5] {
            let off = c.offset(d);
            assert_eq!(off.degree(), 9);
            for i in 0..=40 {
                let t = i as f64 / 40.0;
                let p = off.point(t);
                let q = c.point(t);
                let dd = dist2(&p, &q);
                assert!(
                    (dd - d.abs()).abs() <= 1e-11 * (1.0 + cv.length),
                    "{}: |r_d - r| = {dd}",
                    cv.name
                );
                // Left of travel for d > 0: cross(r', p - q) has the sign of d.
                let r1 = c.deriv(t);
                let side = r1.x * (p.y - q.y) - r1.y * (p.x - q.x);
                assert!(side * d > 0.0);
                assert!(rel_close(off.weight_at(t), c.speed(t), 1e-12));
            }
        }
    }
    let cub = PlanarPhCubic::<f64>::from_preimage(
        Vec2::new(0.0, 0.0),
        [Cx::new(1.0, 0.0), Cx::new(1.0, 1.0)],
    )
    .unwrap();
    assert_eq!(cub.offset(0.3).degree(), 5);
}

// ---------------------------------------------------------------- §6 spatial

fn spatial_points() -> [Vec3<f64>; 5] {
    [
        Vec3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.5, 0.2),
        Vec3::new(2.0, -0.3, 0.9),
        Vec3::new(3.0, 0.4, 0.1),
        Vec3::new(4.0, 1.0, -0.5),
    ]
}

#[test]
fn a12_spline_frames_are_continuous_and_segments_unchanged() {
    // 0.1 aligned pre-image signs only; the normal frame still twisted
    // by up to 3.7° at joints. 0.2 aligns the gauge.
    let pts = spatial_points();
    let sp = PhSpline::catmull_rom_spatial(&pts).unwrap();
    let segs = sp.segments();
    for k in 1..segs.len() {
        let a = segs[k - 1].erf(1.0);
        let b = segs[k].erf(0.0);
        for j in 0..3 {
            let d = a[j] - b[j];
            assert!(d.norm_sq().sqrt() < 1e-12, "joint {k}, frame vector {j}");
        }
    }
    // Geometry is exactly the Hermite segments' geometry.
    for (k, seg) in segs.iter().enumerate() {
        let d0 = if k == 0 {
            pts[1] - pts[0]
        } else {
            (pts[k + 1] - pts[k - 1]) / 2.0
        };
        let d1 = if k + 2 == pts.len() {
            pts[k + 1] - pts[k]
        } else {
            (pts[k + 2] - pts[k]) / 2.0
        };
        let raw = SpatialPhQuintic::hermite_c1_best(
            pts[k],
            d0,
            pts[k + 1],
            d1,
            SelectionPolicy::default(),
        )
        .unwrap();
        for (p, q) in seg.control_points().iter().zip(raw.control_points().iter()) {
            assert!(
                (*p - *q).norm_sq().sqrt() < 1e-12,
                "segment {k} geometry changed"
            );
        }
    }
}

#[test]
fn a13_gauge_rotation_float() {
    let a = [
        Quat::new(1.0, 0.0, 0.0, 0.0),
        Quat::new(0.8, 0.2, 0.1, 0.0),
        Quat::new(0.5, 0.0, 0.3, 0.2),
    ];
    let c = SpatialPhQuintic::<f64>::from_preimage(Vec3::new(0.0, 0.0, 0.0), a).unwrap();
    let phi: f64 = 0.7;
    let g = c.gauge_rotated(phi.cos(), phi.sin()).unwrap();
    for (p, q) in g.control_points().iter().zip(c.control_points().iter()) {
        assert!((*p - *q).norm_sq().sqrt() < 1e-14);
    }
    let (c2, s2) = ((2.0 * phi).cos(), (2.0 * phi).sin());
    for t in [0.0, 0.3, 1.0] {
        let e = c.erf(t);
        let f = g.erf(t);
        let want2 = e[1] * c2 + e[2] * s2;
        let want3 = e[2] * c2 - e[1] * s2;
        assert!((f[0] - e[0]).norm_sq().sqrt() < 1e-13);
        assert!((f[1] - want2).norm_sq().sqrt() < 1e-13);
        assert!((f[2] - want3).norm_sq().sqrt() < 1e-13);
    }
    assert!(matches!(
        c.gauge_rotated(0.6, 0.9),
        Err(Error::InvalidInput { .. })
    ));
}

#[test]
fn a14_spatial_absolute_rotation_and_metadata() {
    let set = SpatialPhQuintic::hermite_c1(
        Vec3::new(0.0, 0.0, 0.0),
        Vec3::new(0.2, 1.0, 0.0),
        Vec3::new(1.0, 0.3, 0.2),
        Vec3::new(0.2, -1.0, 0.3),
    )
    .unwrap();
    for sol in set.iter() {
        let ar = sol
            .abs_rotation
            .expect("spatial float branches carry abs_rotation");
        // Independent check: fine trapezoid on |r' x r''| / σ².
        let n = 20000;
        let mut acc = 0.0;
        for i in 0..=n {
            let t = i as f64 / n as f64;
            let w = if i == 0 || i == n { 0.5 } else { 1.0 };
            let num = sol
                .curve
                .deriv(t)
                .cross(sol.curve.deriv2(t))
                .norm_sq()
                .sqrt();
            let sg = sol.curve.speed(t);
            acc += w * num / (sg * sg);
        }
        let quad = acc / n as f64 / core::f64::consts::TAU;
        assert!(rel_close(ar, quad, 1e-6), "{ar} vs {quad}");
        assert!(rel_close(sol.curve.absolute_rotation(), ar, 1e-12));
    }
}

// ---------------------------------------------------------------- §2 error surface

#[test]
fn a15_error_variants_exist_and_display() {
    let es = [
        Error::NoPreimage,
        Error::ZeroSpeed,
        Error::InvalidInput { what: "x" },
        Error::Infeasible { what: "y" },
    ];
    for e in es {
        let s = format!("{e}");
        assert!(!s.is_empty());
    }
}
