//! Typed errors. Library code in this crate never `unwrap()`s a
//! construction: every fallible constructor returns [`Error`], grouped
//! by *whose* problem it is — caller-fixable data errors stay distinct
//! from solver failures (the taxonomy the design freezes at 0.2; it is
//! `#[non_exhaustive]` from day one so it can grow without breaking).

use core::fmt;

/// Errors returned by constructions and queries in this crate.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    /// A Hermite end derivative was the zero vector. A PH curve with a
    /// zero end derivative has σ = 0 there and no meaningful tangent;
    /// supply a non-zero derivative (or model the cusp explicitly from
    /// a pre-image instead).
    ZeroDerivative,
    /// The pre-image was identically zero (or a control polygon
    /// degenerated to a point): the "curve" has σ ≡ 0.
    ZeroPreimage,
    /// The supplied Bézier control points are not those of a PH curve
    /// of the requested form. `residual` is the displacement defect
    /// (control points the construction *would* produce, minus the
    /// ones supplied). (0.1's doc promised a `residual` field that
    /// never existed; 0.2 says only what is there.)
    NotPh {
        /// Human-readable detail about which constraint failed.
        detail: &'static str,
    },
    /// An arc-length inversion target outside `[0, total_length]`.
    ArclengthOutOfRange,
    /// A construction was asked for something this scalar type cannot
    /// express — e.g. a Hermite solve over `Rational` (it needs a
    /// square root that does not exist in ℚ(i) for the given data), or
    /// spatial control-point reconstruction over ℚ (that is the
    /// identification problem, scheduled for 0.3).
    Unsupported {
        /// What was attempted.
        what: &'static str,
    },
    /// An exact-arithmetic budget was exceeded (coefficient bit length
    /// or polynomial degree beyond the configured cap). Exact paths
    /// fail loudly rather than running unbounded.
    BudgetExceeded {
        /// Which budget tripped.
        what: &'static str,
    },
    /// The data are PH, but no pre-image of the requested form exists
    /// over the requested scalar: rational control points whose
    /// hodograph is `c·w²` with `c` not a square in ℚ (so
    /// `w ∉ ℚ(i)[ξ]`), or a non-primitive PH curve `r′ = h·w²` with a
    /// non-constant real factor `h` (no polynomial `w` at all). 0.1
    /// reported both as [`Error::NotPh`], which was false.
    NoPreimage,
    /// The parametric speed σ vanishes somewhere on the path, so arc
    /// length does not determine the parameter and feedrate planning
    /// is undefined there.
    ZeroSpeed,
    /// An input violated a documented precondition (non-finite or
    /// non-positive limit, empty spline, ...).
    InvalidInput {
        /// What was wrong.
        what: &'static str,
    },
    /// A feasible plan does not exist under the given limits and
    /// options (e.g. a start speed above the path's limits), or the
    /// verification tolerance could not be met within the
    /// refinement budget.
    Infeasible {
        /// What could not be satisfied.
        what: &'static str,
    },
    /// The solver itself failed on data that should have been
    /// solvable (a bug, or data at the edge of the formulation's
    /// charts). Distinct from [`Error::NotPh`]: the data may well be
    /// PH; *we* failed.
    Numerical {
        /// What the solver was doing.
        what: &'static str,
    },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::ZeroDerivative => write!(f, "zero end derivative in Hermite data"),
            Error::ZeroPreimage => write!(f, "pre-image is identically zero"),
            Error::NotPh { detail } => write!(f, "not a PH curve of the requested form: {detail}"),
            Error::ArclengthOutOfRange => write!(f, "arc-length target outside [0, total]"),
            Error::Unsupported { what } => write!(f, "unsupported for this scalar type: {what}"),
            Error::BudgetExceeded { what } => write!(f, "exact-arithmetic budget exceeded: {what}"),
            Error::NoPreimage => write!(
                f,
                "PH, but no pre-image of the requested form exists over this scalar"
            ),
            Error::ZeroSpeed => write!(f, "parametric speed vanishes on the path"),
            Error::InvalidInput { what } => write!(f, "invalid input: {what}"),
            Error::Infeasible { what } => write!(f, "infeasible: {what}"),
            Error::Numerical { what } => write!(f, "solver failure: {what}"),
        }
    }
}

#[cfg(feature = "std")]
impl std::error::Error for Error {}

#[cfg(not(feature = "std"))]
impl core::error::Error for Error {}

/// Convenience alias used throughout the crate.
pub type Result<T> = core::result::Result<T, Error>;
