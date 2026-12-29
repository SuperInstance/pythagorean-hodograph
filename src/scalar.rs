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
    /// Rounding allowance for floating scalars (8·ε); zero for exact
    /// scalars, so identities checked with it must hold exactly over ℚ
    /// while floats are accepted within their rounding (spec §6.1).
    fn epsilon_allowance() -> Self {
        Self::zero()
    }
    /// The smaller of two values.
    fn min(self, other: Self) -> Self {
        if self <= other {
            self
        } else {
            other
        }
    }
    /// The larger of two values.
    fn max(self, other: Self) -> Self {
        if self >= other {
            self
        } else {
            other
        }
    }
}

/// A [`Real`] with the genuinely irrational operations: square root,
/// `atan2`, machine epsilon and conversion to/from `f64`. Only floats
/// implement this trait — that is the point (see the module docs).
///
/// 0.2: `f32`/`f64` implement `Float` only when a square root exists
/// (feature `std` or `libm`). 0.1 returned NaN from `sqrt` in a
/// `no_std` build without `libm`; 0.2 makes that a compile error.
pub trait Float: Real {
    /// Square root. For negative input the result is NaN (float
    /// semantics); library code checks before calling.
    fn sqrt(self) -> Self;
    /// Four-quadrant arctangent of `self / x` (float semantics,
    /// result in `[-π, π]`).
    fn atan2(self, x: Self) -> Self;
    /// Machine epsilon (`f32::EPSILON`, `f64::EPSILON`). Tolerances
    /// in this crate scale with it, so `f32` paths terminate.
    fn epsilon() -> Self;
    /// The nearest float to `x`.
    fn from_f64(x: f64) -> Self;
    /// This value as an f64 (exact for f64, rounded for f32).
    fn to_f64(&self) -> f64;
}

macro_rules! impl_field_real_for_float {
    ($t:ty) => {
        impl Field for $t {
            fn zero() -> Self {
                0.0
            }
            fn one() -> Self {
                1.0
            }
            fn from_i64(n: i64) -> Self {
                n as $t
            }
            fn from_ratio(num: i64, den: i64) -> Self {
                num as $t / den as $t
            }
        }
        impl Real for $t {
            fn abs(self) -> Self {
                <$t>::abs(self)
            }
            fn epsilon_allowance() -> Self {
                8.0 * <$t>::EPSILON
            }
        }
    };
}

#[cfg(any(feature = "std", feature = "libm"))]
macro_rules! impl_float_for_float {
    ($t:ty, $eps:expr) => {
        impl Float for $t {
            fn sqrt(self) -> Self {
                #[cfg(feature = "std")]
                {
                    <$t>::sqrt(self)
                }
                #[cfg(all(not(feature = "std"), feature = "libm"))]
                {
                    libm::Libm::<$t>::sqrt(self)
                }
            }
            fn atan2(self, x: Self) -> Self {
                #[cfg(feature = "std")]
                {
                    <$t>::atan2(self, x)
                }
                #[cfg(all(not(feature = "std"), feature = "libm"))]
                {
                    libm::Libm::<$t>::atan2(self, x)
                }
            }
            fn epsilon() -> Self {
                $eps
            }
            fn from_f64(x: f64) -> Self {
                x as $t
            }
            fn to_f64(&self) -> f64 {
                *self as f64
            }
        }
    };
}

impl_field_real_for_float!(f32);
impl_field_real_for_float!(f64);
#[cfg(any(feature = "std", feature = "libm"))]
impl_float_for_float!(f32, f32::EPSILON);
#[cfg(any(feature = "std", feature = "libm"))]
impl_float_for_float!(f64, f64::EPSILON);
