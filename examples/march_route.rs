//! March route: the crate's first external consumer pattern —
//! pacing a column along a route (the Gettysburg simulation's
//! march pacing is the dogfood target named in the README roadmap).
//!
//! A route is a planar PH spline through waypoints; the pacing
//! questions are all arc-length questions: where is the head of
//! the column at time t, where is the tail, when does the tail
//! clear a waypoint. PH arc length being polynomial is what makes
//! them cheap and exact.
//!
//! Run: `cargo run --example march_route`
//!
//! What to notice while adapting this:
//! - Waypoints are in metres on the ground; the spline is
//!   chord-weighted, so `u` is roughly proportional to distance —
//!   but the pacing below never relies on that: everything goes
//!   through `arc_length` / `param_at_arclength`.
//! - A column has length; head and tail are two inversions of the
//!   same spline at s and s − column_length.

use pythagorean_hodograph::{PhSpline, Vec2};

fn main() {
    // A route across a battlefield: waypoints in metres.
    let waypoints = [
        Vec2::new(0.0, 0.0),
        Vec2::new(400.0, 120.0),
        Vec2::new(800.0, 60.0),
        Vec2::new(1150.0, 300.0),
        Vec2::new(1500.0, 260.0),
    ];
    let route = PhSpline::catmull_rom_planar(&waypoints).unwrap();
    let total = route.total_arc_length();
    println!(
        "route length: {total:.1} m over {} segments",
        route.segments().len()
    );

    // March at 1.2 m/s (a loaded infantry pace). Column length
    // 180 m. Report head/tail positions every 5 minutes.
    let pace = 1.2f64;
    let column = 180.0f64;
    let mut minute = 0.0f64;
    loop {
        let head_s = (pace * minute * 60.0).min(total);
        let tail_s = (head_s - column).max(0.0);
        let head = route.point(route.param_at_arclength(head_s).unwrap());
        let tail = route.point(route.param_at_arclength(tail_s).unwrap());
        println!(
            "t = {minute:5.0} min: head at ({:7.1}, {:6.1})  tail at ({:7.1}, {:6.1})",
            head.x, head.y, tail.x, tail.y
        );
        if head_s >= total {
            break;
        }
        minute += 5.0;
    }
    println!(
        "head arrives at {:.1} min; tail clears at {:.1} min",
        total / pace / 60.0,
        (total + column) / pace / 60.0
    );
}
