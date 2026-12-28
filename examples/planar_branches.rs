//! All four branches: planar Hermite interpolation returns the
//! complete SolutionSet, and this programme prints what a caller
//! is choosing among — the metadata is the point.
//!
//! Run: `cargo run --example planar_branches`
//!
//! What to notice while adapting this:
//! - Branch indices are stable: index = 2·(sign of w₂) + (root), so
//!   a branch means the same thing across runs and versions.
//! - `bending_j` (∫|r″|²) is exact-selection metadata; the classical
//!   bending energy is reported too (quadrature) — see DECISIONS D2
//!   for why selection defaults to J.
//! - `hermite_c1_best` is the one-line form when you do want the
//!   classical single answer.

use pythagorean_hodograph::{PlanarPhQuintic, SelectionPolicy, Vec2};

fn main() {
    let p0 = Vec2::new(0.0, 0.0);
    let d0 = Vec2::new(0.2, 1.0);
    let p1 = Vec2::new(1.0, 0.3);
    let d1 = Vec2::new(0.2, -1.0);

    let set = PlanarPhQuintic::hermite_c1(p0, d0, p1, d1).unwrap();
    println!("{} branches for the same Hermite data:", set.len());
    for sol in set.iter() {
        println!(
            "  branch {}: length = {:.6}, J = {:.4}, E ≈ {:.4}",
            sol.branch,
            sol.arc_length,
            sol.bending_j,
            sol.bending_energy.unwrap_or(f64::NAN),
        );
    }
    for policy in [
        SelectionPolicy::MinBendingJ,
        SelectionPolicy::MinBendingEnergy,
        SelectionPolicy::MinArcLength,
        SelectionPolicy::MaxArcLength,
    ] {
        let best = set.best(policy).unwrap();
        println!("{policy:?} picks branch {}", best.branch);
    }
}
