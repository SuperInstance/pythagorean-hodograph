//! Arc-length inversion: given a distance along a curve, find the
//! parameter — with the error measured, not asserted.
//!
//! Run: `cargo run --example arclength_inversion`
//!
//! What to notice while adapting this:
//! - Arc length here is the integral of a *polynomial* (σ), so the
//!   only approximation in the whole pipeline is the root-find.
//! - The solver is Newton with a bisection bracket: it cannot leave
//!   [0, 1] and cannot diverge; the printed residuals show the
//!   achieved accuracy.
//! - With the `exact` feature, a float answer can be *certified*
//!   after the fact — see `certify_curve`.

use pythagorean_hodograph::{Cx, PhCurve, PlanarPhQuintic, Vec2};

fn main() {
    let curve = PlanarPhQuintic::<f64>::from_preimage(
        Vec2::new(0.0, 0.0),
        [Cx::new(1.0, 0.0), Cx::new(0.0, 1.0), Cx::new(-1.0, 0.0)],
    )
    .unwrap();
    let total = curve.total_arc_length();
    println!(
        "total arc length: {total:.15} (exactly 7/15 = {:.15})",
        7.0 / 15.0
    );

    for i in 0..=8 {
        let s = total * i as f64 / 8.0;
        let t = curve.param_at_arclength(s).unwrap();
        let residual = (curve.arc_length(t) - s).abs();
        println!("s = {s:.6} -> t = {t:.12} (residual {residual:.2e})");
    }

    // Out-of-range requests are typed errors, never clamped silently.
    match curve.param_at_arclength(total + 1.0) {
        Err(e) => println!("past-the-end request -> error: {e}"),
        Ok(_) => println!("unexpected success"),
    }
}
