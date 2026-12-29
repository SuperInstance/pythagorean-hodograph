//! Hermite a toolpath: build a spatial PH spline from
//! position/derivative data and emit evenly spaced stations along
//! it — the shape of a CNC / motion-planning job.
//!
//! Run: `cargo run --example hermite_toolpath`
//!
//! What to notice while adapting this:
//! - `hermite_spatial` picks, per segment, the branch chosen by the
//!   selection policy, and aligns pre-image signs across joints so
//!   the Euler–Rodrigues frame does not flip (DECISIONS D5).
//! - Stations come from `param_at_arclength`, the spline's exact
//!   polynomial arc length inverted numerically — stations are
//!   evenly spaced in *space*, not in parameter.

use pythagorean_hodograph::{PhSpline, SelectionPolicy, Vec3};

fn main() {
    // A toolpath as (position, derivative) pairs — e.g. entry,
    // apex and exit of a cut, with the tool's direction and speed
    // at each.
    let data = [
        (Vec3::new(0.0, 0.0, 0.0), Vec3::new(2.0, 0.0, 0.0)),
        (Vec3::new(1.0, 1.0, 0.5), Vec3::new(0.0, 2.0, 0.0)),
        (Vec3::new(2.0, 0.0, 1.0), Vec3::new(2.0, 0.0, 0.0)),
        (Vec3::new(3.0, -1.0, 0.5), Vec3::new(0.0, -2.0, 0.0)),
    ];
    let spline = PhSpline::hermite_spatial(&data, SelectionPolicy::MinBendingJ)
        .expect("Hermite data with nonzero derivatives always has branches");

    let total = spline.total_arc_length();
    println!("segments: {}", spline.segments().len());
    println!("total arc length: {total:.4}");

    // Ten evenly spaced stations along the path.
    let stations = 10;
    for i in 0..=stations {
        let s = total * i as f64 / stations as f64;
        let u = spline
            .param_at_arclength(s)
            .expect("s is in range by construction");
        let p = spline.point(u);
        println!(
            "s = {s:7.4}  u = {u:.4}  point = ({:7.4}, {:7.4}, {:7.4})",
            p.x, p.y, p.z
        );
    }
}
