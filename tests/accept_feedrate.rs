//! Acceptance suite: feedrate planning and interpolation (feature
//! `feedrate`). Spec: design doc §9–§10.
//! Every constraint is re-checked here from the curve's own derivatives,
//! independently of the planner's report.
//! LOCKED: do not edit. If a test here looks wrong, stop and report it.
#![cfg(feature = "feedrate")]

mod common;

use common::vectors::*;
use common::*;
use pythagorean_hodograph::feedrate::*;
use pythagorean_hodograph::*;

const MARGIN: f64 = 2e-3;

/// T and K = dT/ds at parameter t, from r′, r″ and σ only:
/// K = (σ² r″ − (r′·r″) r′) / σ⁴.
fn tk_planar(c: &PlanarPhQuintic<f64>, t: f64) -> ([f64; 2], [f64; 2]) {
    let d1 = c.deriv(t);
    let d2 = c.deriv2(t);
    let sg = c.speed(t);
    let dot = d1.x * d2.x + d1.y * d2.y;
    let s4 = sg * sg * sg * sg;
    (
        [d1.x / sg, d1.y / sg],
        [
            (sg * sg * d2.x - dot * d1.x) / s4,
            (sg * sg * d2.y - dot * d1.y) / s4,
        ],
    )
}

fn tk_spatial(c: &SpatialPhQuintic<f64>, t: f64) -> ([f64; 3], [f64; 3]) {
    let d1 = c.deriv(t);
    let d2 = c.deriv2(t);
    let sg = c.speed(t);
    let dot = d1.x * d2.x + d1.y * d2.y + d1.z * d2.z;
    let s4 = sg * sg * sg * sg;
    (
        [d1.x / sg, d1.y / sg, d1.z / sg],
        [
            (sg * sg * d2.x - dot * d1.x) / s4,
            (sg * sg * d2.y - dot * d1.y) / s4,
            (sg * sg * d2.z - dot * d1.z) / s4,
        ],
    )
}

fn check_state<const D: usize>(
    lim: &Limits<D>,
    st: &PathState,
    tk: ([f64; D], [f64; D]),
    ctx: &str,
) {
    let (tt, kk) = tk;
    assert!(st.speed >= -1e-12, "{ctx}: negative speed");
    assert!(
        st.speed <= lim.feed * (1.0 + MARGIN),
        "{ctx}: speed {} > feed",
        st.speed
    );
    if let Some(at) = lim.tangential_accel {
        assert!(
            st.accel.abs() <= at * (1.0 + MARGIN),
            "{ctx}: |s̈| {} > {at}",
            st.accel
        );
    }
    for j in 0..D {
        let v = tt[j] * st.speed;
        let a = tt[j] * st.accel + kk[j] * st.speed * st.speed;
        assert!(
            v.abs() <= lim.axis_velocity[j] * (1.0 + MARGIN),
            "{ctx}: axis {j} velocity {v}"
        );
        assert!(
            a.abs() <= lim.axis_accel[j] * (1.0 + MARGIN),
            "{ctx}: axis {j} accel {a}"
        );
    }
}

fn check_profile_planar(c: &PlanarPhQuintic<f64>, lim: &Limits<2>, prof: &Profile, ctx: &str) {
    let total = c.total_arc_length();
    assert!(rel_close(prof.length(), total, 1e-12), "{ctx}: length");
    let m = 3000;
    let mut last_s = -1.0;
    for k in 0..=m {
        let t = prof.duration() * k as f64 / m as f64;
        let st = prof.state_at(t);
        assert!(st.s >= last_s - 1e-12 * total, "{ctx}: s not monotone");
        last_s = st.s;
        let xi = c.param_at_arclength(st.s.clamp(0.0, total)).unwrap();
        check_state(lim, &st, tk_planar(c, xi), &format!("{ctx} t={t}"));
    }
    let r = prof.report();
    assert!(r.worst_velocity_ratio <= 1.0 + PlanOptions::default().tolerance);
    assert!(r.worst_accel_ratio <= 1.0 + PlanOptions::default().tolerance);
    assert_eq!(r.intervals, prof.grid().len() - 1);
    assert_eq!(prof.bindings().len(), r.intervals);
    assert_eq!(prof.accels().len(), r.intervals);
    assert_eq!(prof.squared_speeds().len(), r.intervals + 1);
}

fn line(len: f64, angle: f64) -> PlanarPhQuintic<f64> {
    // w constant c with c² = len·e^{i·angle}: r′ ≡ c², a straight segment.
    let m = len.sqrt();
    let c = [m * (angle / 2.0).cos(), m * (angle / 2.0).sin()];
    planar_from_w([c, c, c])
}

// ---------------------------------------------------------------- §9.1

#[test]
fn f01_limits_and_options_validation() {
    assert!(Limits::<2>::new(100.0, [50.0, 50.0], [500.0, 500.0])
        .validate()
        .is_ok());
    assert!(Limits::<2>::three_phase(100.0, 1000.0).validate().is_ok());
    let bad = [
        Limits::<2>::new(0.0, [50.0, 50.0], [500.0, 500.0]),
        Limits::<2>::new(f64::NAN, [50.0, 50.0], [500.0, 500.0]),
        Limits::<2>::new(f64::INFINITY, [50.0, 50.0], [500.0, 500.0]),
        Limits::<2>::new(100.0, [-1.0, 50.0], [500.0, 500.0]),
        Limits::<2>::new(100.0, [50.0, 50.0], [500.0, f64::NAN]),
        Limits::<2>::new(100.0, [50.0, 50.0], [500.0, f64::INFINITY]), // unbounded accel, no tangential
        Limits::<2>::three_phase(100.0, 0.0),
    ];
    for (i, l) in bad.iter().enumerate() {
        assert!(
            matches!(l.validate(), Err(Error::InvalidInput { .. })),
            "case {i}"
        );
    }
    // Unbounded axis accel is fine when a tangential limit bounds s̈.
    assert!(
        Limits::<2>::new(100.0, [50.0, 50.0], [500.0, f64::INFINITY])
            .with_tangential_accel(800.0)
            .validate()
            .is_ok()
    );

    let c = planar_from_w(PLANAR_CURVES[1].w);
    let lim = Limits::new(150.0, [120.0, 120.0], [2000.0, 1500.0]);
    for o in [
        PlanOptions {
            tolerance: 0.0,
            ..Default::default()
        },
        PlanOptions {
            verify_subsamples: 0,
            ..Default::default()
        },
        PlanOptions {
            min_intervals: 0,
            ..Default::default()
        },
        PlanOptions {
            start_speed: -1.0,
            ..Default::default()
        },
        PlanOptions {
            end_speed: f64::NAN,
            ..Default::default()
        },
    ] {
        assert!(
            matches!(Profile::plan(&c, &lim, &o), Err(Error::InvalidInput { .. })),
            "{o:?}"
        );
    }
    assert!(matches!(
        Profile::plan(
            &c,
            &lim,
            &PlanOptions {
                start_speed: 500.0,
                ..Default::default()
            }
        ),
        Err(Error::Infeasible { .. })
    ));
    // σ vanishes at ξ = 1/2.
    let stat = planar_from_w([[1.0, 0.0], [0.0, 0.0], [-1.0, 0.0]]);
    assert!(matches!(
        Profile::plan(&stat, &lim, &PlanOptions::default()),
        Err(Error::ZeroSpeed)
    ));
    assert!(matches!(
        Profile::constant(0.0, 1.0),
        Err(Error::InvalidInput { .. })
    ));
    let prof = Profile::plan(&c, &lim, &PlanOptions::default()).unwrap();
    assert!(matches!(
        Interpolator::new(&c, &prof, 0.0),
        Err(Error::InvalidInput { .. })
    ));
    let other = planar_from_w(PLANAR_CURVES[0].w);
    assert!(matches!(
        Interpolator::new(&other, &prof, 1e-3),
        Err(Error::InvalidInput { .. })
    ));
}

// ---------------------------------------------------------------- §9.5 analytic cases

#[test]
fn f02_three_phase_on_a_curve() {
    let c = planar_from_w(PLANAR_CURVES[1].w);
    let (f, a) = (100.0, 1000.0);
    let lim = Limits::three_phase(f, a);
    let prof = Profile::plan(&c, &lim, &PlanOptions::default()).unwrap();
    let l = c.total_arc_length();
    let exact = l / f + f / a;
    assert!(
        prof.duration() >= exact * (1.0 - 1e-9),
        "{} < {exact}",
        prof.duration()
    );
    assert!(
        prof.duration() <= exact * (1.0 + 1e-3),
        "{} vs {exact}",
        prof.duration()
    );
    check_profile_planar(&c, &lim, &prof, "three-phase");
    let st = prof.state_at(0.05);
    assert!(
        (st.accel - a).abs() <= 1e-9 * a,
        "accelerating at the limit: {}",
        st.accel
    );
    let mid = prof.state_at(0.5 * prof.duration());
    assert!(
        (mid.speed - f).abs() <= 1e-9 * f,
        "cruise at feed: {}",
        mid.speed
    );
    let end = prof.state_at(prof.duration() - 0.05);
    assert!(
        (end.accel + a).abs() <= 1e-9 * a,
        "decelerating at the limit: {}",
        end.accel
    );
    let b = prof.bindings();
    assert_eq!(b[0], Binding::TangentialAccel);
    assert_eq!(b[b.len() / 2], Binding::Feed);
    assert_eq!(*b.last().unwrap(), Binding::Downstream);
    let st0 = prof.state_at(0.0);
    assert_eq!((st0.s, st0.speed), (0.0, 0.0));
    let st1 = prof.state_at(prof.duration());
    assert!(rel_close(st1.s, l, 1e-12) && st1.speed.abs() < 1e-9);
}

#[test]
fn f03_triangle_when_feed_is_unreachable() {
    let c = line(2.0, 0.3);
    let lim = Limits::three_phase(100.0, 1000.0);
    let prof = Profile::plan(&c, &lim, &PlanOptions::default()).unwrap();
    let exact = 2.0 * (2.0f64 / 1000.0).sqrt();
    // A discrete profile cannot beat the continuous optimum; grid
    // alignment may cost a little.
    assert!(
        prof.duration() >= exact * (1.0 - 1e-9),
        "{} < {exact}",
        prof.duration()
    );
    assert!(
        prof.duration() <= exact * (1.0 + 1e-3),
        "{} vs {exact}",
        prof.duration()
    );
    let peak = (0..=200)
        .map(|k| prof.state_at(prof.duration() * k as f64 / 200.0).speed)
        .fold(0.0, f64::max);
    assert!(
        peak <= (1000.0f64 * 2.0).sqrt() * (1.0 + 1e-9)
            && peak >= (1000.0f64 * 2.0).sqrt() * (1.0 - 2e-3),
        "{peak}"
    );
}

#[test]
fn f04_axis_limits_on_a_diagonal_line() {
    // 45°: each axis carries v/√2, so the axis limits bind before the feed.
    let c = line(10.0, core::f64::consts::FRAC_PI_4);
    let lim = Limits::new(100.0, [60.0, 60.0], [1000.0, 1000.0]);
    let prof = Profile::plan(&c, &lim, &PlanOptions::default()).unwrap();
    let vc = 60.0 * 2f64.sqrt();
    let ae = 1000.0 * 2f64.sqrt();
    let exact = 10.0 / vc + vc / ae;
    assert!(
        prof.duration() >= exact * (1.0 - 1e-9),
        "{} < {exact}",
        prof.duration()
    );
    assert!(
        prof.duration() <= exact * (1.0 + 1e-3),
        "{} vs {exact}",
        prof.duration()
    );
    check_profile_planar(&c, &lim, &prof, "diagonal");
    let b = prof.bindings();
    assert!(
        matches!(b[0], Binding::AxisAccel(0) | Binding::AxisAccel(1)),
        "{:?}",
        b[0]
    );
    assert!(
        matches!(
            b[b.len() / 2],
            Binding::AxisVelocity(0) | Binding::AxisVelocity(1)
        ),
        "{:?}",
        b[b.len() / 2]
    );
    assert_eq!(*b.last().unwrap(), Binding::Downstream);
}

// ---------------------------------------------------------------- §9.3 reference curves

#[test]
fn f05_near_time_optimal_on_reference_curves() {
    for fc in FEED_PLANAR {
        let c = planar_from_w(fc.w);
        let lim = Limits {
            feed: fc.feed,
            tangential_accel: fc.tangential_accel,
            axis_velocity: fc.axis_velocity,
            axis_accel: fc.axis_accel,
        };
        let prof = Profile::plan(&c, &lim, &PlanOptions::default()).unwrap();
        let t = prof.duration();
        assert!(
            t >= fc.t_ref * (1.0 - 3e-3),
            "{}: {t} faster than possible ({})",
            fc.name,
            fc.t_ref
        );
        assert!(
            t <= fc.t_ref * (1.0 + 1e-2),
            "{}: {t} more than 1% slower than {}",
            fc.name,
            fc.t_ref
        );
        check_profile_planar(&c, &lim, &prof, fc.name);
    }
}

#[test]
fn f06_spatial_reference_curve() {
    for fc in FEED_SPATIAL {
        let a = fc.a.map(|q| Quat::new(q[0], q[1], q[2], q[3]));
        let c = SpatialPhQuintic::<f64>::from_preimage(Vec3::new(0.0, 0.0, 0.0), a).unwrap();
        let lim = Limits {
            feed: fc.feed,
            tangential_accel: fc.tangential_accel,
            axis_velocity: fc.axis_velocity,
            axis_accel: fc.axis_accel,
        };
        let prof = Profile::plan(&c, &lim, &PlanOptions::default()).unwrap();
        let t = prof.duration();
        assert!(
            t >= fc.t_ref * (1.0 - 3e-3) && t <= fc.t_ref * (1.0 + 1e-2),
            "{}: {t} vs {}",
            fc.name,
            fc.t_ref
        );
        let total = c.total_arc_length();
        for k in 0..=2000 {
            let st = prof.state_at(t * k as f64 / 2000.0);
            let xi = c.param_at_arclength(st.s.clamp(0.0, total)).unwrap();
            check_state(&lim, &st, tk_spatial(&c, xi), fc.name);
        }
    }
}

#[test]
fn f07_start_and_end_speeds() {
    let c = planar_from_w(PLANAR_CURVES[1].w);
    let lim = Limits::new(150.0, [120.0, 120.0], [2000.0, 1500.0]);
    let o = PlanOptions {
        start_speed: 50.0,
        end_speed: 30.0,
        ..Default::default()
    };
    let prof = Profile::plan(&c, &lim, &o).unwrap();
    assert!(rel_close(prof.state_at(0.0).speed, 50.0, 1e-12));
    assert!(rel_close(prof.state_at(prof.duration()).speed, 30.0, 1e-9));
    assert!(rel_close(prof.speed_at_arclength(0.0), 50.0, 1e-12));
    check_profile_planar(&c, &lim, &prof, "start/end speeds");
    let base = Profile::plan(&c, &lim, &PlanOptions::default()).unwrap();
    assert!(prof.duration() < base.duration());
}

#[test]
fn f08_planning_is_deterministic() {
    let c = planar_from_w(PLANAR_CURVES[2].w);
    let lim = Limits::new(150.0, [120.0, 120.0], [2000.0, 1500.0]);
    let a = Profile::plan(&c, &lim, &PlanOptions::default()).unwrap();
    let b = Profile::plan(&c, &lim, &PlanOptions::default()).unwrap();
    assert_eq!(a, b);
    assert_eq!(a.duration().to_bits(), b.duration().to_bits());
}

// ---------------------------------------------------------------- §10 interpolation

#[test]
fn f09_constant_feed_interpolation_does_not_drift() {
    // The near-cusp branch (σ ranges over 400:1): fixed-step Taylor and
    // fixed-iteration Newton interpolators drift by millimetres here.
    let c = planar_from_w(PLANAR_CURVES[2].w);
    let l = c.total_arc_length();
    let (v, dt) = (200.0, 1e-3);
    let prof = Profile::constant(l, v).unwrap();
    assert!(rel_close(prof.duration(), l / v, 1e-15));
    let it = Interpolator::new(&c, &prof, dt).unwrap();
    let n = (l / (v * dt)).ceil() as u64;
    assert_eq!(it.sample_count(), n + 1);
    let mut count = 0u64;
    for smp in it {
        let k = smp.index;
        assert_eq!(k, count);
        count += 1;
        let want_s = if k < n { k as f64 * v * dt } else { l };
        assert!(
            (smp.s - want_s).abs() <= 1e-12 * l,
            "k={k}: s={} want {want_s}",
            smp.s
        );
        assert_eq!(smp.location.segment, 0);
        let s_of_xi = c.arc_length(smp.location.param);
        assert!(
            (s_of_xi - smp.s).abs() <= 1e-10 * l,
            "k={k}: drift {}",
            s_of_xi - smp.s
        );
        let p = c.point(smp.location.param);
        assert!((p.x - smp.point[0]).abs() < 1e-12 * l && (p.y - smp.point[1]).abs() < 1e-12 * l);
    }
    assert_eq!(count, n + 1);
}

#[test]
fn f10_interpolator_matches_profile_and_geometry() {
    let c = planar_from_w(PLANAR_CURVES[1].w);
    let lim = Limits::new(150.0, [120.0, 120.0], [2000.0, 1500.0]);
    let prof = Profile::plan(&c, &lim, &PlanOptions::default()).unwrap();
    let dt = 5e-4;
    let mut last_t = -1.0;
    for smp in Interpolator::new(&c, &prof, dt).unwrap() {
        let t = (smp.index as f64 * dt).min(prof.duration());
        assert_eq!(smp.t, t);
        assert!(smp.t > last_t);
        last_t = smp.t;
        let st = prof.state_at(t);
        assert!(
            rel_close(smp.s, st.s, 1e-12)
                && rel_close(smp.speed, st.speed, 1e-12)
                && rel_close(smp.accel, st.accel, 1e-12)
        );
        let (tt, kk) = tk_planar(&c, smp.location.param);
        for j in 0..2 {
            let vel = tt[j] * smp.speed;
            let acc = tt[j] * smp.accel + kk[j] * smp.speed * smp.speed;
            assert!((smp.velocity[j] - vel).abs() <= 1e-9 * (1.0 + vel.abs()));
            assert!((smp.acceleration[j] - acc).abs() <= 1e-7 * (1.0 + acc.abs()));
        }
    }
    assert_eq!(last_t, prof.duration());
}

// ---------------------------------------------------------------- §9.2 piecewise paths

#[test]
fn f11_spline_path_respects_limits_across_joints() {
    let pts = [
        Vec2::new(0.0, 0.0),
        Vec2::new(30.0, 20.0),
        Vec2::new(60.0, -10.0),
        Vec2::new(90.0, 15.0),
        Vec2::new(120.0, 0.0),
    ];
    let sp = PhSpline::catmull_rom_planar(&pts).unwrap();
    let lim = Limits::new(150.0, [120.0, 120.0], [2000.0, 1500.0]);
    let prof = Profile::plan(&sp, &lim, &PlanOptions::default()).unwrap();
    let total = sp.total_arc_length();
    assert!(rel_close(prof.length(), total, 1e-12));
    let joints = FeedPath::<2>::joints(&sp);
    assert_eq!(joints.len(), 3);
    for j in &joints {
        assert!(
            prof.grid().iter().any(|g| (g - j.s).abs() <= 1e-12 * total),
            "joint {} is a grid knot",
            j.s
        );
    }
    for k in 0..=3000 {
        let st = prof.state_at(prof.duration() * k as f64 / 3000.0);
        let loc = FeedPath::<2>::locate(&sp, st.s, None);
        let seg = &sp.segments()[loc.segment];
        assert!((FeedPath::<2>::arc_length_at(&sp, loc) - st.s).abs() <= 1e-10 * total);
        check_state(&lim, &st, tk_planar(seg, loc.param), "spline");
    }
}

#[test]
fn f12_corner_forces_a_stop() {
    let a = PlanarPhQuintic::hermite_c1_best(
        Vec2::new(0.0, 0.0),
        Vec2::new(10.0, 0.0),
        Vec2::new(10.0, 0.0),
        Vec2::new(10.0, 0.0),
        SelectionPolicy::default(),
    )
    .unwrap();
    let b = PlanarPhQuintic::hermite_c1_best(
        Vec2::new(10.0, 0.0),
        Vec2::new(0.0, 10.0),
        Vec2::new(10.0, 10.0),
        Vec2::new(0.0, 10.0),
        SelectionPolicy::default(),
    )
    .unwrap();
    let la = a.total_arc_length();
    let sp = PhSpline::from_segments(vec![a, b], vec![1.0, 1.0]).unwrap();
    let lim = Limits::new(100.0, [80.0, 80.0], [1000.0, 1000.0]);
    let prof = Profile::plan(&sp, &lim, &PlanOptions::default()).unwrap();
    assert!(
        prof.speed_at_arclength(la) <= 1e-9,
        "speed at the 90° corner: {}",
        prof.speed_at_arclength(la)
    );
    let k = prof
        .grid()
        .iter()
        .position(|g| (g - la).abs() <= 1e-12 * la)
        .expect("corner is a knot");
    assert_eq!(prof.bindings()[k - 1], Binding::Stop);
    // Without the corner (C¹ joint) the speed through the joint is not zero.
    let pts = [
        Vec2::new(0.0, 0.0),
        Vec2::new(10.0, 0.0),
        Vec2::new(20.0, 3.0),
    ];
    let smooth = PhSpline::catmull_rom_planar(&pts).unwrap();
    let p2 = Profile::plan(&smooth, &lim, &PlanOptions::default()).unwrap();
    let js = FeedPath::<2>::joints(&smooth)[0].s;
    assert!(p2.speed_at_arclength(js) > 1.0);
}
