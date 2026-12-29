//! Cold-agent task: a planar PH spline through four waypoints,
//! its total route length, and the point at 60% of the arc length.
//!
//! Built following `examples/march_route.rs` (the route pattern)
//! and the `AGENTS.md` decision tree entry "Many points, one path"
//! -> `PhSpline::catmull_rom_planar`.
//!
//! Run: `cargo run --all-features --example cold_agent_task`
//!
//! Provenance: written by a zero-shot agent given only this repo's
//! documentation, as the cold-agent read-through test; the gaps it
//! reported are filed in `docs/COLD-AGENT-TEST.md`.

use pythagorean_hodograph::{PhSpline, Vec2};

fn main() {
    // Waypoints in metres.
    let waypoints = [
        Vec2::new(0.0, 0.0),
        Vec2::new(300.0, 80.0),
        Vec2::new(650.0, 40.0),
        Vec2::new(1000.0, 200.0),
    ];
    let route = PhSpline::catmull_rom_planar(&waypoints).unwrap();

    // Total route length (exact polynomial arc length of the spline).
    let total = route.total_arc_length();
    println!("total route length: {total:.4} m");

    // Point at 60% of the route's arc length: convert the fraction
    // to an absolute arc length, invert it to a parameter, evaluate.
    let s = 0.6 * total;
    let u = route.param_at_arclength(s).unwrap();
    let p = route.point(u);
    println!(
        "point at 60% of arc length (s = {s:.4} m): ({:.4}, {:.4})",
        p.x, p.y
    );
}
