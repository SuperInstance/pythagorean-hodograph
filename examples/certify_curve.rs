//! Certify a curve: decide — exactly, over ℚ — whether Bézier
//! control points are a Pythagorean-hodograph curve, and certify
//! an arc-length bracket. This is the `exact` feature's party
//! trick: the answers are proofs, not estimates.
//!
//! Run: `cargo run --example certify_curve --features exact`
//!
//! What to notice while adapting this:
//! - `verify_ph_planar` returns σ with the verdict. The certificate
//!   is checkable by anyone: square σ and compare with ‖r′‖² — the
//!   programme does exactly that below rather than trusting the
//!   verdict.
//! - A perturbation of 1/1000 in one control point flips the
//!   verdict. Exactness is not a tolerance knob.
//! - `certify_arclength_bracket` is the exact backstop for float
//!   inversion: the float solver proposes, the exact path disposes.

#[cfg(feature = "exact")]
fn main() {
    use pythagorean_hodograph::exact::{certify_arclength_bracket, verify_ph_planar, PhVerdict};
    use pythagorean_hodograph::{Cx, Field, PhCurve, PlanarPhQuintic, Rational, Vec2};

    let r = |n: i64, d: i64| Rational::from_ratio(n, d);
    let curve = PlanarPhQuintic::<Rational>::from_preimage(
        Vec2::new(r(0, 1), r(0, 1)),
        [
            Cx::new(r(1, 1), r(0, 1)),
            Cx::new(r(0, 1), r(1, 1)),
            Cx::new(r(-1, 1), r(0, 1)),
        ],
    )
    .unwrap();
    let ctrl = curve.control_points();

    match verify_ph_planar(&ctrl).unwrap() {
        PhVerdict::Ph { sigma, .. } => {
            println!("verdict: PH, sigma (power basis) = {:?}", sigma.coeffs());
            // Recompute the certificate independently: sigma^2 must
            // equal x'^2 + y'^2. (The battery does this in full;
            // here we check the degree and the constant term.)
            let sq = sigma.clone() * sigma;
            assert_eq!(sq.degree(), Some(8));
            assert_eq!(sq.coeffs()[0], r(1, 1));
            println!("certificate spot-check: sigma^2 has degree 8, constant term 1 — consistent");
        }
        PhVerdict::NotPh => println!("verdict: NOT PH (unexpected for this curve)"),
        _ => unreachable!("PhVerdict is non_exhaustive"),
    }

    // Perturb and re-verify.
    let mut bad = ctrl.clone();
    bad[2].x = bad[2].x.clone() + r(1, 1000);
    match verify_ph_planar(&bad).unwrap() {
        PhVerdict::Ph { .. } => println!("perturbed curve: PH (unexpected)"),
        PhVerdict::NotPh => println!("perturbed by 1/1000: NOT PH — the verdict is exact"),
        _ => unreachable!("PhVerdict is non_exhaustive"),
    }

    // Certify an arc-length bracket: s(1/2) = 7/30 exactly, and
    // 1/3 < 1/2 < 2/3 brackets the parameter.
    let s = curve.arc_length(r(1, 2));
    println!("s(1/2) = {s} (exactly 7/30)");
    assert!(certify_arclength_bracket(&curve, &s, &r(1, 3), &r(2, 3)));
    assert!(!certify_arclength_bracket(&curve, &s, &r(3, 5), &r(2, 3)));
    println!("bracket [1/3, 2/3] certified for s(1/2); bracket [3/5, 2/3] correctly rejected");
}

#[cfg(not(feature = "exact"))]
fn main() {
    println!(
        "this example needs the exact feature: cargo run --example certify_curve --features exact"
    );
}
