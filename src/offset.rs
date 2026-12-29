//! Rational Bézier curves: the exact representation of planar PH
//! offsets (0.2, spec §5).
//!
//! The offset of a planar PH curve at distance `d`,
//! `r_d = r + d·perp(r′)/σ`, is rational because σ is a polynomial:
//! homogeneous control points `Q_k` and weights `W_k` (Bernstein
//! coefficients of `σ·r + d·perp(r′)` and of `σ`, elevated to a common
//! degree) represent it exactly, with field operations only.

use alloc::vec::Vec;

use crate::error::Error;
use crate::geom::Vec2;
use crate::scalar::{Field, Real};

/// A planar rational Bézier curve in homogeneous form:
/// `p(t) = Σ Q_k B_k(t) / Σ W_k B_k(t)`, where `Q_k = W_k·P_k`.
///
/// Weights may be zero or negative (an offset's weights are the
/// Bernstein coefficients of σ, which need not be positive), so the
/// homogeneous form is the primary representation.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct RationalBezier2<S> {
    homogeneous: Vec<Vec2<S>>,
    weights: Vec<S>,
}

impl<S: Real> RationalBezier2<S> {
    /// Build from homogeneous points `Q_k` and weights `W_k` (equal
    /// lengths ≥ 1; [`crate::Error::InvalidInput`] otherwise, and if
    /// every weight is zero).
    pub fn from_homogeneous(homogeneous: Vec<Vec2<S>>, weights: Vec<S>) -> crate::Result<Self> {
        if homogeneous.is_empty()
            || homogeneous.len() != weights.len()
            || weights.iter().all(|w| w.is_zero())
        {
            return Err(Error::InvalidInput {
                what: "homogeneous points and weights must be non-empty, of equal length, and not all zero",
            });
        }
        Ok(RationalBezier2 {
            homogeneous,
            weights,
        })
    }

    /// Degree (number of control points − 1).
    pub fn degree(&self) -> usize {
        self.weights.len() - 1
    }

    /// The homogeneous control points `Q_k = W_k·P_k`.
    pub fn homogeneous_points(&self) -> &[Vec2<S>] {
        &self.homogeneous
    }

    /// The weights `W_k`.
    pub fn weights(&self) -> &[S] {
        &self.weights
    }

    /// The Euclidean control points `P_k = Q_k / W_k`, or `None` if
    /// some weight is zero.
    pub fn control_points(&self) -> Option<Vec<Vec2<S>>> {
        let mut out = Vec::with_capacity(self.weights.len());
        for (q, w) in self.homogeneous.iter().zip(self.weights.iter()) {
            if w.is_zero() {
                return None;
            }
            out.push(q.clone() / w.clone());
        }
        Some(out)
    }

    /// The point at `t`: homogeneous de Casteljau, one division. Exact
    /// over `Rational`. Panics only if the weight function vanishes at
    /// `t` (for an offset, iff σ(t) = 0).
    pub fn point(&self, t: S) -> Vec2<S> {
        let n = self.weights.len();
        let u = S::one() - t.clone();
        let mut q = self.homogeneous.clone();
        let mut w = self.weights.clone();
        for r in 1..n {
            for i in 0..(n - r) {
                q[i] = q[i].clone() * u.clone() + q[i + 1].clone() * t.clone();
                w[i] = w[i].clone() * u.clone() + w[i + 1].clone() * t.clone();
            }
        }
        assert!(
            !w[0].is_zero(),
            "rational Bézier weight vanishes at the queried parameter"
        );
        q[0].clone() / w[0].clone()
    }

    /// The weight function `Σ W_k B_k(t)` at `t` (σ(t) for an offset).
    pub fn weight_at(&self, t: S) -> S {
        let n = self.weights.len();
        let u = S::one() - t.clone();
        let mut w = self.weights.clone();
        for r in 1..n {
            for i in 0..(n - r) {
                w[i] = w[i].clone() * u.clone() + w[i + 1].clone() * t.clone();
            }
        }
        w[0].clone()
    }
}

#[allow(dead_code)]
fn _field_bound<S: Field>() {}
