//! The three-level scalar hierarchy — the load-bearing design choice
//! of this crate (see the crate-level docs and DECISIONS D1).
//!
//! - [`Field`]: `+ − × ÷` and negation. Enough to *evaluate* any PH
//!   curve and its hodograph.
//! - [`Real`]: a [`Field`] with a total order. Enough for every metric
//!   query whose answer is genuinely rational for rational input:
//!   arc length (σ is a polynomial — evaluating it needs no square
//!   root), planar curvature, spatial torsion, squared speeds.
//! - [`Float`]: a [`Real`] with square roots (and f64 conversion).
//!   Needed only where the mathematics is genuinely irrational:
//!   Hermite solves (square roots of end derivatives), arc-length
//!   *inversion*, unit tangents, spatial curvature.
//!
//! `f32` and `f64` implement all three. `Rational` (feature `exact`)
//! implements [`Field`] + [`Real`] and pointedly **not** [`Float`]:
//! code that would need an irrational operation over ℚ fails to
//! compile in an exact path instead of silently degrading to floats.

use core::fmt::Debug;
use core::ops::{Add, Div, Mul, Neg, Sub};

/// A field: the four arithmetic operations and negation, over a
/// `Copy` value type. Implementations must satisfy the field axioms
/// up to their representation (exactly, for `Rational`; to rounding,
/// for floats).
pub trait Field:
    Clone
    + Debug
    + PartialEq
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
{
    /// Additive identity.
    fn zero() -> Self;
    /// Multiplicative identity.
    fn one() -> Self;
    /// The integer `n` as a scalar. Exact for `Rational`; the nearest
    /// float otherwise.
    fn from_i64(n: i64) -> Self;
    /// The rational `num / den` as a scalar (`den != 0`). Exact for
    /// `Rational`.
    fn from_ratio(num: i64, den: i64) -> Self {
        Self::from_i64(num) / Self::from_i64(den)
    }
    /// True iff this is exactly zero. For floats this is an exact
    /// comparison against `0.0` — callers needing a tolerance apply
    /// one at their own layer.
    fn is_zero(&self) -> bool {
        self == &Self::zero()
    }
}

/// A [`Field`] with a total order: comparisons are meaningful and
/// `abs` exists. This is the level at which arc length, planar
/// curvature and the other exactly-rational metric queries live.
pub trait Real: Field + PartialOrd {
    /// Absolute value.
    fn abs(self) -> Self;
    /// The smaller of two values.
    fn min(self, other: Self) -> Self {
        if self <= other { self } else { other }
    }
    /// The larger of two values.
    fn max(self, other: Self) -> Self {
        if self >= other { self } else { other }
    }
}

/// A [`Real`] with the genuinely irrational operations: square root
/// and conversion to/from `f64`. Only floats implement this trait —
/// that is the point (see the module docs).
pub trait Float: Real {
    /// Square root. For negative input the result is NaN (float
    /// semantics); library code checks before calling.
    fn sqrt(self) -> Self;
    /// The nearest float to `x`.
    fn from_f64(x: f64) -> Self;
    /// This value as an f64 (exact for f64, rounded for f32).
    fn to_f64(&self) -> f64;
}

macro_rules! impl_scalar_for_float {
    ($t:ty) => {
        impl Field for $t {
            fn zero() -> Self { 0.0 }
            fn one() -> Self { 1.0 }
            fn from_i64(n: i64) -> Self { n as $t }
            fn from_ratio(num: i64, den: i64) -> Self { num as $t / den as $t }
        }
        impl Real for $t {
            fn abs(self) -> Self { <$t>::abs(self) }
        }
        impl Float for $t {
            fn sqrt(self) -> Self {
                #[cfg(feature = "std")]
                { <$t>::sqrt(self) }
                #[cfg(all(not(feature = "std"), feature = "libm"))]
                { libm::Libm::<$t>::sqrt(self) }
                #[cfg(all(not(feature = "std"), not(feature = "libm")))]
                {
                    // Without std or libm there is no sqrt available;
                    // float *construction* paths are unavailable in
                    // that configuration (evaluation still works).
                    // We return NaN rather than a wrong number.
                    let _ = self;
                    Self::NAN
                }
            }
            fn from_f64(x: f64) -> Self { x as $t }
            fn to_f64(&self) -> f64 { *self as f64 }
        }
    };
}

impl_scalar_for_float!(f32);
impl_scalar_for_float!(f64);
