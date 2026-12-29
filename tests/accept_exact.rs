//! Acceptance suite, exact backend (feature `exact`). Spec: §5, §7.
//! LOCKED: do not edit. If a test here looks wrong, stop and report it.
#![cfg(feature = "exact")]

mod common;

use common::vectors::*;
use pythagorean_hodograph::exact::*;
use pythagorean_hodograph::*;

fn q(s: &str) -> Rational {
    s.parse::<Rational>().unwrap_or_else(|e| panic!("{s}: {e}"))
}

fn ctrl2(v: &[(&str, &str)]) -> Vec<Vec2<Rational>> {
    v.iter().map(|(x, y)| Vec2::new(q(x), q(y))).collect()
}

/// ‖r′‖² in the power basis, recomputed here without the crate's
/// verification code (independent certificate check).
fn speed_sq_planar(ctrl: &[Vec2<Rational>]) -> RatPoly {
    let n = ctrl.len() - 1;
    let mut acc = RatPoly::zero();
    for comp in 0..2 {
        // Bernstein coefficients of the component of r′.
        let b: Vec<Rational> = (0..n)
            .map(|i| {
                let d = ctrl[i + 1].clone() - ctrl[i].clone();
                (if comp == 0 { d.x } else { d.y }) * Rational::from_i64(n as i64)
            })
            .collect();
        let p = bern_to_power(&b);
        acc = acc + p.clone() * p;
    }
    acc
}

fn binom(n: usize, k: usize) -> i64 {
    let mut r: i64 = 1;
    for i in 0..k {
        r = r * (n - i) as i64 / (i + 1) as i64;
    }
    r
}

fn bern_to_power(b: &[Rational]) -> RatPoly {
    let n = b.len() - 1;
    let mut out = vec![Rational::zero(); n + 1];
    for (i, bi) in b.iter().enumerate() {
        for j in 0..=(n - i) {
            let mut term = bi.clone() * Rational::from_i64(binom(n, i) * binom(n - i, j));
            if j % 2 == 1 {
                term = -term;
            }
            out[i + j] = out[i + j].clone() + term;
        }
    }
    RatPoly::new(out)
}

// ---------------------------------------------------------------- §7.4 verification

#[test]
fn e01_verify_planar_reference_verdicts() {
    for v in VERIFY_PLANAR {
        let ctrl = ctrl2(v.ctrl);
        let verdict = verify_ph_planar(&ctrl).unwrap();
        match (&verdict, v.ph) {
            (PhVerdict::Ph { scale, sigma }, true) => {
                assert_eq!(*scale, q(v.scale), "{}: scale", v.name);
                let want: Vec<Rational> = v.sigma.iter().map(|s| q(s)).collect();
                assert_eq!(sigma.coeffs(), &want[..], "{}: sigma", v.name);
                // Certificate: scale·σ² == ‖r′‖², checked independently.
                let lhs = RatPoly::new(
                    (sigma.clone() * sigma.clone())
                        .coeffs()
                        .iter()
                        .map(|c| c.clone() * scale.clone())
                        .collect(),
                );
                assert_eq!(lhs, speed_sq_planar(&ctrl), "{}: certificate", v.name);
                assert_eq!(
                    verdict.rational_speed(),
                    *scale == Rational::one(),
                    "{}",
                    v.name
                );
            }
            (PhVerdict::NotPh, false) => assert!(!verdict.rational_speed()),
            _ => panic!("{}: got {:?}, expected ph = {}", v.name, verdict, v.ph),
        }
    }
}

#[test]
fn e02_segment_1_1_is_ph_with_irrational_speed() {
    // 0.1 returned NotPh here.
    let ctrl = ctrl2(&[("0", "0"), ("1/3", "1/3"), ("2/3", "2/3"), ("1", "1")]);
    match verify_ph_planar(&ctrl).unwrap() {
        PhVerdict::Ph { scale, sigma } => {
            assert_eq!(scale, Rational::from_i64(2));
            assert_eq!(sigma.coeffs(), &[Rational::one()][..]);
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn e03_verify_spatial_reference_verdicts() {
    for v in VERIFY_SPATIAL {
        let ctrl: Vec<Vec3<Rational>> = v
            .ctrl
            .iter()
            .map(|(x, y, z)| Vec3::new(q(x), q(y), q(z)))
            .collect();
        let verdict = verify_ph_spatial(&ctrl).unwrap();
        match (&verdict, v.ph) {
            (PhVerdict::Ph { scale, .. }, true) => assert_eq!(*scale, q(v.scale), "{}", v.name),
            (PhVerdict::NotPh, false) => {}
            _ => panic!("{}: got {:?}", v.name, verdict),
        }
    }
}

#[test]
fn e04_budget_is_an_error_never_a_verdict() {
    let small = ctrl2(BUDGET_SMALL);
    assert!(matches!(
        verify_ph_planar(&small).unwrap(),
        PhVerdict::Ph { .. }
    ));
    assert!(matches!(
        verify_ph_planar_with(&small, ExactBudget { max_coeff_bits: 64 }),
        Err(Error::BudgetExceeded { .. })
    ));
    // ~2250-bit coefficients: 0.1 said NotPh. Over the default budget
    // it must be an error; with room, the true verdict.
    let large = ctrl2(BUDGET_LARGE);
    assert!(matches!(
        verify_ph_planar(&large),
        Err(Error::BudgetExceeded { .. })
    ));
    assert!(matches!(
        verify_ph_planar_with(
            &large,
            ExactBudget {
                max_coeff_bits: 1 << 20
            }
        )
        .unwrap(),
        PhVerdict::Ph { .. }
    ));
    assert_eq!(ExactBudget::default().max_coeff_bits, 8192);
}

#[test]
fn e05_poly_sqrt_and_poly_sqrt_real() {
    let b = ExactBudget::default();
    // (t + 1/2)^2 * 9 = 9t² + 9t + 9/4
    let p = RatPoly::new(vec![q("9/4"), q("9"), q("9")]);
    assert_eq!(
        poly_sqrt(&p, b).unwrap().unwrap().coeffs(),
        &[q("3/2"), q("3")][..]
    );
    let (scale, s) = poly_sqrt_real(&p, b).unwrap().unwrap();
    assert_eq!(scale, Rational::one());
    assert_eq!(s.coeffs(), &[q("3/2"), q("3")][..]);
    // 2(t+1)^2: a real square, not a rational one.
    let p2 = RatPoly::new(vec![q("2"), q("4"), q("2")]);
    assert_eq!(poly_sqrt(&p2, b).unwrap(), None);
    let (scale2, s2) = poly_sqrt_real(&p2, b).unwrap().unwrap();
    assert_eq!(scale2, q("2"));
    assert_eq!(s2.coeffs(), &[q("1"), q("1")][..]);
    // -(t^2): negative leading coefficient, not a real square.
    let p3 = RatPoly::new(vec![q("0"), q("0"), q("-1")]);
    assert_eq!(poly_sqrt_real(&p3, b).unwrap(), None);
    // t^3: odd degree.
    let p4 = RatPoly::new(vec![q("0"), q("0"), q("0"), q("1")]);
    assert_eq!(poly_sqrt_real(&p4, b).unwrap(), None);
    // Zero polynomial.
    assert_eq!(
        poly_sqrt_real(&RatPoly::zero(), b).unwrap(),
        Some((Rational::one(), RatPoly::zero()))
    );
}

#[test]
fn e06_from_control_points_exact_error_kinds() {
    for v in VERIFY_PLANAR.iter().filter(|v| v.ctrl.len() == 6) {
        let c = ctrl2(v.ctrl);
        let arr: [Vec2<Rational>; 6] = core::array::from_fn(|i| c[i].clone());
        let r = PlanarPhQuintic::<Rational>::from_control_points_exact(&arr);
        match (v.ph, v.rational_preimage) {
            (true, true) => {
                let curve = r.unwrap_or_else(|e| panic!("{}: {e}", v.name));
                assert_eq!(
                    &curve.control_points()[..],
                    &c[..],
                    "{}: round trip",
                    v.name
                );
            }
            (true, false) => assert!(
                matches!(r, Err(Error::NoPreimage)),
                "{}: {:?}",
                v.name,
                r.err()
            ),
            (false, _) => assert!(
                matches!(r, Err(Error::NotPh { .. })),
                "{}: {:?}",
                v.name,
                r.err()
            ),
        }
    }
    let line = ctrl2(&[("0", "0"), ("1/3", "1/3"), ("2/3", "2/3"), ("1", "1")]);
    let arr: [Vec2<Rational>; 4] = core::array::from_fn(|i| line[i].clone());
    assert!(matches!(
        PlanarPhCubic::<Rational>::from_control_points_exact(&arr),
        Err(Error::NoPreimage)
    ));
}

// ---------------------------------------------------------------- §7.1–7.3 Rational

#[test]
fn e07_rational_parsing_and_accessors() {
    let cases = [
        ("42", "42", "1"),
        ("-6/8", "-3", "4"),
        ("+3/4", "3", "4"),
        ("1.25", "5", "4"),
        ("-0.001", "-1", "1000"),
        (".5", "1", "2"),
        ("2.", "2", "1"),
        ("1.5e-2", "3", "200"),
        ("3E4", "30000", "1"),
        ("0/7", "0", "1"),
        ("-0", "0", "1"),
        (
            "123456789012345678901234567890/10",
            "12345678901234567890123456789",
            "1",
        ),
    ];
    for (s, n, d) in cases {
        let r = q(s);
        assert_eq!(r.numerator_string(), n, "{s}");
        assert_eq!(r.denominator_string(), d, "{s}");
        assert_eq!(q(&format!("{r}")), r, "{s}: Display round trip");
    }
    for bad in [
        "", "1/0", "1/-2", "1.2/3", "inf", "nan", "1 /2", " 1", "1e", "--1", "0x10", "1/2/3", ".",
    ] {
        assert!(bad.parse::<Rational>().is_err(), "{bad:?} must not parse");
    }
    assert_eq!(Rational::from_i128(-(1i128 << 100)).numerator_bits(), 101);
    assert_eq!(Rational::from_ratio_i128(6, -4).unwrap(), q("-3/2"));
    assert!(Rational::from_ratio_i128(1, 0).is_none());
    assert_eq!(Rational::from(7i32), q("7"));
    assert_eq!(Rational::from(-7i64), q("-7"));
    let r = q("-3/4");
    assert_eq!(
        (
            r.numerator_bits(),
            r.denominator_bits(),
            r.coefficient_bits()
        ),
        (2, 3, 3)
    );
    assert_eq!(r.signum(), -1);
    assert!(!r.is_integer());
    assert!(q("9/4").is_square() && !q("2").is_square());
}

#[test]
fn e08_to_f64_is_correctly_rounded() {
    for (n, d, bits) in TO_F64 {
        let r = q(&format!("{n}/{d}"));
        let got = r.to_f64();
        assert_eq!(
            got.to_bits(),
            *bits,
            "{n}/{d}: got {got:e}, want {:e}",
            f64::from_bits(*bits)
        );
    }
}

#[cfg(feature = "serde")]
#[test]
fn e09_serde_goes_through_the_parser() {
    let r = q("-3/4");
    assert_eq!(serde_json::to_string(&r).unwrap(), "\"-3/4\"");
    assert_eq!(serde_json::to_string(&q("5")).unwrap(), "\"5\"");
    let back: Rational = serde_json::from_str("\"4/6\"").unwrap();
    assert_eq!(back, q("2/3"));
    assert_eq!(back.denominator_string(), "3");
    assert!(serde_json::from_str::<Rational>("\"1/0\"").is_err());
    assert!(serde_json::from_str::<Rational>("{\"num\":2,\"den\":4}").is_err());
}

// ---------------------------------------------------------------- §5 offsets (exact)

#[test]
fn e10_offsets_are_exact() {
    let r = |s: &str| q(s);
    let w = [
        Cx::new(r("4/5"), r("3/10")),
        Cx::new(r("-2/5"), r("11/10")),
        Cx::new(r("6/5"), r("-1/5")),
    ];
    let c = PlanarPhQuintic::<Rational>::from_preimage(Vec2::new(r("1/2"), r("-1")), w).unwrap();
    let d = r("1/3");
    let off = c.offset(d.clone());
    assert_eq!(off.degree(), 9);
    for t in ["0", "1/4", "1/2", "2/3", "1"] {
        let t = r(t);
        let p = off.point(t.clone());
        let base = c.point(t.clone());
        let diff = p.clone() - base.clone();
        assert_eq!(
            diff.clone().norm_sq(),
            d.clone() * d.clone(),
            "|r_d - r|² = d² exactly"
        );
        let sig = c.speed(t.clone());
        let want = base + c.deriv(t.clone()).perp() * (d.clone() / sig.clone());
        assert_eq!(p, want, "r_d = r + d·perp(r′)/σ exactly");
        assert_eq!(off.weight_at(t), sig);
    }
    let cub = PlanarPhCubic::<Rational>::from_preimage(
        Vec2::new(r("0"), r("0")),
        [Cx::new(r("1"), r("0")), Cx::new(r("1"), r("1"))],
    )
    .unwrap();
    let o3 = cub.offset(r("-2/7"));
    assert_eq!(o3.degree(), 5);
    let t = r("3/5");
    let diff = o3.point(t.clone()) - cub.point(t);
    assert_eq!(diff.norm_sq(), r("4/49"));
}

// ---------------------------------------------------------------- §6.1 gauge (exact)

#[test]
fn e11_gauge_rotation_is_exact_on_pythagorean_triples() {
    let r = |s: &str| q(s);
    let a = [
        Quat::new(r("1"), r("0"), r("0"), r("0")),
        Quat::new(r("4/5"), r("1/5"), r("1/10"), r("0")),
        Quat::new(r("1/2"), r("0"), r("3/10"), r("1/5")),
    ];
    let c =
        SpatialPhQuintic::<Rational>::from_preimage(Vec3::new(r("0"), r("0"), r("0")), a).unwrap();
    let (cs, sn) = (r("3/5"), r("4/5"));
    let g = c.gauge_rotated(cs.clone(), sn.clone()).unwrap();
    assert_eq!(g.control_points(), c.control_points());
    let c2 = cs.clone() * cs.clone() - sn.clone() * sn.clone();
    let s2 = r("2") * cs * sn;
    for t in ["0", "1/3", "1"] {
        let e = c.erf_unnormalized(r(t));
        let f = g.erf_unnormalized(r(t));
        assert_eq!(f[0], e[0]);
        assert_eq!(f[1], e[1].clone() * c2.clone() + e[2].clone() * s2.clone());
        assert_eq!(f[2], e[2].clone() * c2.clone() - e[1].clone() * s2.clone());
    }
    assert!(matches!(
        c.gauge_rotated(r("1/2"), r("1/2")),
        Err(Error::InvalidInput { .. })
    ));
}
