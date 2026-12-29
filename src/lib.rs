//! # Pythagorean-hodograph curves, with certified exactness
//!
//! A **Pythagorean-hodograph (PH) curve** is a polynomial curve
//! `r(ξ)` whose derivative — its *hodograph* — satisfies
//!
//! ```text
//! ‖r′(ξ)‖² = σ(ξ)²
//! ```
//!
//! for a *polynomial* `σ`, the curve's speed. That one algebraic
//! fact buys the properties that make PH curves the toolpath and
//! motion-planning curve of choice since Farouki & Sakkalis (1990):
//!
//! - **Arc length is a polynomial.** `s(ξ) = ∫σ` is exact — no
//!   quadrature, no approximation — and over the rationals it is an
//!   exact fraction.
//! - **Offsets are rational** (planar case; v0.2 in this crate).
//! - **Frames are rational** where the curve admits them, and the
//!   Euler–Rodrigues frame is a polynomial expression in the
//!   pre-image.
//!
//! PH curves are built from a **pre-image**: a polynomial whose
//! square (planar: `r′ = w²` for `w ∈ ℂ[ξ]`) or Hopf image
//! (spatial: `r′ = A·i·A*` for `A ∈ ℍ[ξ]`) is the hodograph. In this
//! crate the pre-image is the public API — construct from it, read
//! it back, convert to and from Bézier control points in both
//! directions.
//!
//! ## Why this crate, when `pythagorean-hodographs` exists?
//!
//! The incumbent (0.5.4) is a 378-line f32 spatial-spline
//! interpolator whose segment constructor and pre-image are private.
//! This crate is the workbench version:
//!
//! - **Certified exactness.** With the `exact` feature, PH-ness of
//!   rational Bézier data is *decided* (Yun squarefree test, module
//!   [`exact`]), arc length is an exact rational, and float results
//!   come with exact bracket certificates.
//! - **All branches, returned.** Hermite solvers have a four-fold
//!   branch family. The incumbent picks one by a 25-point Riemann
//!   sum and hides the rest; [`PlanarPhQuintic::hermite_c1`] and
//!   [`SpatialPhQuintic::hermite_c1`] return the whole
//!   [`SolutionSet`] with the metadata to choose knowingly.
//! - **Generic scalars.** `f32`, `f64`, and (with `exact`)
//!   [`Rational`] behind a three-level trait hierarchy — see
//!   [`Field`], [`Real`], [`Float`]. Operations that would need an
//!   irrational result over ℚ *fail to compile* in exact paths.
//! - **Planar and spatial**, cubics and quintics, splines, frames,
//!   curvature and torsion — the field, not one construction from it.
//!
//! ## A first example
//!
//! ```
//! use pythagorean_hodograph::{PlanarPhQuintic, Cx, Vec2, PhCurve};
//!
//! // A planar PH quintic from its pre-image w (Bernstein coeffs).
//! let curve = PlanarPhQuintic::<f64>::from_preimage(
//!     Vec2::new(0.0, 0.0),
//!     [Cx::new(1.0, 0.0), Cx::new(0.0, 1.0), Cx::new(-1.0, 0.0)],
//! ).unwrap();
//!
//! // Arc length is the integral of a polynomial: exact.
//! assert!((curve.total_arc_length() - 7.0 / 15.0).abs() < 1e-12);
//! // Arc-length inversion (for station-keeping along a path):
//! let t = curve.param_at_arclength(0.2).unwrap();
//! assert!((curve.arc_length(t) - 0.2).abs() < 1e-9);
//! ```
//!
//! ## Where to go next
//!
//! - **You have a task** (build a toolpath, certify a curve, space
//!   stations along a route): start with `AGENTS.md` in the
//!   repository — it is the decision tree and recipe book, written
//!   for agents and humans alike — and the programs in `examples/`.
//! - **You are exploring**: read [`planar`] then [`spatial`], then
//!   [`exact`] for the certification story.
//! - **You are migrating from `pythagorean-hodographs`**: the
//!   `compat` feature mirrors its API (module [`compat`]).
//!
//! ## Feature flags
//!
//! - `std` (default): the usual. The crate is `no_std`-capable
//!   without it (splines and the exact backend need `alloc`).
//! - `libm`: float square roots in `no_std` builds.
//! - `exact`: the [`Rational`] scalar and the [`exact`] module
//!   (verification, exact reconstruction, bracket certificates).
//! - `compat`: the incumbent-compatible API + glam interop.
//! - `serde`: serde implementations for the core types.
//!
//! ## Honest limits (v0.1)
//!
//! - Hermite solves are Float-only. Over ℚ you construct from
//!   pre-images and *verify*; exact planar Hermite construction is
//!   v0.2 (it exists only when the end derivatives are squares in
//!   ℚ(i), which the exact `from_control_points` already detects).
//! - Bending-energy branch selection uses the exact functional
//!   J = ∫|r″|² as its default, because the classical energy
//!   ∫κ² ds is a transcendental quantity over ℚ and cannot be
//!   compared "exactly" — see DECISIONS D2 in the repository. The
//!   classical energy is computed by adaptive quadrature and
//!   reported in every branch's metadata.
//! - Spatial control-point reconstruction goes through Hermite
//!   interpolation and verifies the result; full identification
//!   (Farouki–Giannelli–Sestini, with the Hormann–Romani–Viscardi
//!   2024 characterisations) is the 0.3 release.

#![cfg_attr(not(feature = "std"), no_std)]
#![warn(missing_docs)]

#[cfg(all(feature = "feedrate", not(any(feature = "std", feature = "libm"))))]
compile_error!("feature `feedrate` needs a square root: enable `std` or `libm`");

extern crate alloc;

pub mod bern;
pub mod curve;
pub mod error;
pub mod geom;
pub mod offset;
pub mod planar;
pub mod scalar;
pub mod spatial;
pub mod spline;

#[cfg(feature = "compat")]
pub mod compat;
#[cfg(feature = "exact")]
pub mod exact;
#[cfg(feature = "feedrate")]
pub mod feedrate;
#[cfg(any(feature = "glam-034", feature = "mint"))]
pub mod interop;

pub use bern::Bern;
pub use curve::{
    ArcLengthInverse, PhCurve, PlanarCurve, SelectionPolicy, Solution, SolutionSet, SpatialCurve,
};
pub use error::{Error, Result};
pub use geom::{Cx, Quat, Vec2, Vec3};
pub use offset::RationalBezier2;
pub use planar::{PlanarPhCubic, PlanarPhQuintic};
pub use scalar::{Field, Float, Real};
pub use spatial::SpatialPhQuintic;
pub use spline::PhSpline;

#[cfg(feature = "exact")]
pub use rational::Rational;

#[cfg(feature = "exact")]
pub mod rational;
