//! The shared curve surface: [`PhCurve`], the family traits
//! [`PlanarCurve`] / [`SpatialCurve`], and the [`SolutionSet`]
//! machinery that Hermite solvers return.
//!
//! Design commitments visible in this module (DECISIONS D1/D2):
//! constructors are public, branch multiplicity is *returned* rather
//! than hidden, and every branch carries the metadata needed to
//! choose among them with open eyes.

use crate::bern::Bern;
use crate::error::{Error, Result};
use crate::geom::{Vec2, Vec3};
use crate::scalar::{Field, Float, Real};

/// A Pythagorean-hodograph curve: a polynomial curve whose speed
/// `σ(ξ) = ‖r′(ξ)‖` is itself a polynomial — the property everything
/// in this crate is built on.
///
/// The trait is deliberately small. Evaluation and the hodograph
/// need only a [`Field`]; arc length needs a
/// [`Real`] (σ is a polynomial, so its integral is exact — no square
/// root is ever taken to compute a length); arc-length *inversion*
/// needs a [`Float`], and says so in its signature.
pub trait PhCurve: Clone {
    /// The scalar type.
    type S: Real;
    /// The point type (`Vec2<S>` or `Vec3<S>`).
    type Point: Clone;

    /// The point at parameter `t ∈ [0, 1]`.
    fn point(&self, t: Self::S) -> Self::Point;
    /// First derivative `r′(t)`.
    fn deriv(&self, t: Self::S) -> Self::Point;
    /// Second derivative `r″(t)`.
    fn deriv2(&self, t: Self::S) -> Self::Point;
    /// Third derivative `r‴(t)`.
    fn deriv3(&self, t: Self::S) -> Self::Point;

    /// The speed polynomial σ in Bernstein form — a load-bearing
    /// public accessor: σ is the certificate that this curve is PH,
    /// it is what arc length integrates, and keeping it public and
    /// allocation-free is what leaves the door open to batch/GPU
    /// evaluation later (frontier study A6).
    fn speed_poly(&self) -> &Bern<Self::S, 9>;

    /// Speed at `t`: `σ(t)`, by evaluating the speed *polynomial* —
    /// never `√‖r′‖²`, which would lose exactness and suffer
    /// cancellation near zero speed.
    fn speed(&self, t: Self::S) -> Self::S {
        self.speed_poly().eval(t)
    }

    /// Arc length from 0 to `t`: the exact integral of σ. Over
    /// `Rational` this is an exact fraction.
    fn arc_length(&self, t: Self::S) -> Self::S {
        self.speed_poly().integral::<9>().eval(t)
    }

    /// Total arc length.
    fn total_arc_length(&self) -> Self::S {
        self.speed_poly().integral_01()
    }

    /// Arc-length inversion: the parameter `t` with
    /// `arc_length(t) = s`.
    ///
    /// Floating-point by design (DECISIONS D1): Newton's method on
    /// the monotone polynomial `arc_length`, safeguarded by a
    /// bisection bracket. The exact backend's role is to *certify*
    /// the answer — see `certify_arclength_bracket` in the `exact`
    /// module. Errors if `s` is outside `[0, total_arc_length]`.
    ///
    /// # Examples
    ///
    /// ```
    /// use pythagorean_hodograph::{PlanarPhQuintic, Cx, Vec2, PhCurve};
    /// // A straight unit-speed segment: w ≡ 1 gives r(t) = (t, 0).
    /// let w = [Cx::new(1.0, 0.0); 3];
    /// let c = PlanarPhQuintic::<f64>::from_preimage(Vec2::new(0.0, 0.0), w).unwrap();
    /// assert!((c.param_at_arclength(0.25).unwrap() - 0.25).abs() < 1e-12);
    /// ```
    fn param_at_arclength(&self, s: Self::S) -> Result<Self::S>
    where
        Self::S: Float,
    {
        // Spec §4.1: start the safeguarded Newton from the rectilinear
        // estimate s/total, which is exactly the warm-started solver
        // with that hint. A zero total (degenerate curve) cannot be
        // divided by; hand the solver a zero hint and let the range
        // check and endpoint short-circuits settle it.
        let total = self.total_arc_length();
        let hint = if total.is_zero() {
            Self::S::zero()
        } else {
            s.clone() / total
        };
        self.param_at_arclength_from(s, hint)
    }
}

/// Warm-started arc-length inversion (0.2), as a separate trait so the
/// method is available on every [`PhCurve`] without changing
/// `PhCurve`'s required items.
pub trait ArcLengthInverse: PhCurve
where
    Self::S: Float,
{
    /// The parameter `t` with `arc_length(t) = s`, starting the
    /// safeguarded Newton iteration at `hint` (clamped to `[0, 1]`).
    ///
    /// Contract (spec §4.1): returns `t ∈ [0, 1]` with
    /// `|arc_length(t) − s| ≤ 16·ε·total_arc_length()`, where
    /// `ε = S::epsilon()`, for every `s ∈ [0, total]` and every
    /// hint; the result does not depend on the hint beyond that
    /// tolerance. Allocation-free. `s` outside `[0, total]` is
    /// [`Error::ArclengthOutOfRange`].
    fn param_at_arclength_from(&self, s: Self::S, hint: Self::S) -> Result<Self::S>;
}

impl<C> ArcLengthInverse for C
where
    C: PhCurve,
    C::S: Float,
{
    fn param_at_arclength_from(&self, s: Self::S, hint: Self::S) -> Result<Self::S> {
        let zero = Self::S::zero();
        let one = Self::S::one();
        let two = one.clone() + one.clone();
        let total = self.total_arc_length();
        if s < zero || s > total {
            return Err(Error::ArclengthOutOfRange);
        }
        // Endpoints are exact: the residual there is identically zero.
        if s == zero {
            return Ok(zero);
        }
        if s == total {
            return Ok(one);
        }
        // Contract tolerance: |arc_length(t) - s| <= 16 * eps * total.
        // Scaled by epsilon (not a hard-coded 1e-13) so f32 terminates
        // on the residual rather than on the iteration cap.
        let tol = Self::S::from_f64(16.0) * Self::S::epsilon() * total.clone();

        // Bracket [lo, hi] with arc_length(lo) < s < arc_length(hi);
        // both endpoint short-circuits above guarantee strictness.
        let mut lo = zero.clone();
        let mut hi = one;
        // Clamp the hint to [0, 1]; a non-finite hint (e.g. NaN) fails
        // the range check and starts from the midpoint instead.
        let mut t = if hint >= lo && hint <= hi {
            hint
        } else {
            (lo.clone() + hi.clone()) / two.clone()
        };
        // Remember the best iterate so far: if the bracket collapses in
        // floating point (lo and hi adjacent), the best residual wins.
        let mut best_t = t.clone();
        let mut best_err: Option<Self::S> = None;

        for _ in 0..200 {
            let st = self.arc_length(t.clone());
            let err = st - s.clone();
            let abs_err = err.clone().abs();
            if best_err.as_ref().map_or(true, |b| abs_err < *b) {
                best_err = Some(abs_err.clone());
                best_t = t.clone();
            }
            if abs_err <= tol {
                return Ok(t);
            }
            // Tighten the bracket around the root.
            if err > zero {
                hi = t.clone();
            } else {
                lo = t.clone();
            }
            // Safeguarded Newton: step on F(t) = arc_length(t) - s,
            // whose derivative is the speed sigma(t) >= 0.
            let mid = (lo.clone() + hi.clone()) / two.clone();
            let sig = self.speed(t.clone());
            let mut tn = if sig > zero {
                t.clone() - err / sig
            } else {
                // Zero speed: Newton is undefined here, bisect.
                mid.clone()
            };
            // Keep the iterate strictly inside the bracket; if Newton
            // leaves it (or lands on a boundary, or is non-finite),
            // fall back to the bisection midpoint.
            if !(tn > lo && tn < hi) {
                tn = mid;
            }
            if tn == lo || tn == hi || tn == t {
                // Bracket is adjacent in floating point: no further
                // progress is representable. Return the best residual.
                return Ok(best_t);
            }
            t = tn;
        }
        // Iteration cap (not expected to be reached): return the best
        // iterate seen, which still satisfies the contract whenever the
        // loop exited via the residual test.
        Ok(best_t)
    }
}

/// Planar PH curves: curvature is an exactly-rational quantity here
/// (κ = det(r′, r″) / σ³ — σ is the polynomial, evaluated, never a
/// square root), so it lives at the [`Real`] level.
pub trait PlanarCurve<S: Real>: PhCurve<S = S, Point = Vec2<S>> {
    /// Signed curvature at `t`. Positive = turning left.
    fn curvature(&self, t: Self::S) -> Self::S {
        let d1 = self.deriv(t.clone());
        let d2 = self.deriv2(t.clone());
        let sig = self.speed(t);
        d1.cross(d2) / (sig.clone() * sig.clone() * sig)
    }
}

impl<S, C> PlanarCurve<S> for C
where
    S: Real,
    C: PhCurve<S = S, Point = Vec2<S>>,
{
}

/// Spatial PH curves. Torsion and squared curvature are rational
/// quantities (no square roots); curvature itself needs a [`Float`].
pub trait SpatialCurve<S: Real>: PhCurve<S = S, Point = Vec3<S>> {
    /// `|r′ × r″|²` at `t` — the numerator of κ².
    fn curvature_numerator_sq(&self, t: Self::S) -> Self::S {
        self.deriv(t.clone()).cross(self.deriv2(t)).norm_sq()
    }
    /// Squared curvature κ² at `t` — exact over `Rational`.
    fn curvature_squared(&self, t: Self::S) -> Self::S {
        let sig = self.speed(t.clone());
        let s3 = sig.clone() * sig.clone() * sig;
        self.curvature_numerator_sq(t) / (s3.clone() * s3)
    }
    /// Torsion τ = det(r′, r″, r‴) / |r′ × r″|² at `t` — exact over
    /// `Rational` (the square roots in κ cancel in τ).
    fn torsion(&self, t: Self::S) -> Self::S {
        let d1 = self.deriv(t.clone());
        let d2 = self.deriv2(t.clone());
        let d3 = self.deriv3(t.clone());
        d1.cross(d2).dot(d3) / self.curvature_numerator_sq(t)
    }
    /// Curvature κ at `t` (Float only — it is a genuine square root).
    fn curvature(&self, t: Self::S) -> Self::S
    where
        Self::S: Float,
    {
        self.curvature_squared(t).sqrt()
    }
}

impl<S, C> SpatialCurve<S> for C
where
    S: Real,
    C: PhCurve<S = S, Point = Vec3<S>>,
{
}

/// One solution branch from a Hermite solver, with the metadata
/// needed to choose among branches knowingly.
#[derive(Clone, Copy, Debug)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct Solution<C: PhCurve> {
    /// The curve itself.
    pub curve: C,
    /// Which branch of the solver's branch family this is
    /// (sign pattern / root index — solver-defined, stable within a
    /// solver, and documented there).
    pub branch: u8,
    /// Exact total arc length of this branch.
    pub arc_length: C::S,
    /// The exact polynomial bending functional
    /// `J = ∫₀¹ |r″(ξ)|² dξ` — exactly rational over ℚ. This is the
    /// default selection criterion; see DECISIONS D2 for why the
    /// classical bending energy cannot be the exact one.
    pub bending_j: C::S,
    /// The classical bending energy `E = ∫₀¹ κ²σ dξ`, computed by
    /// adaptive quadrature on Float paths; `None` on exact paths.
    /// Reported, never silently used as an "exact" value.
    pub bending_energy: Option<f64>,
    /// The absolute rotation index `R_abs = (1/2π) ∫|κ| ds` — the
    /// total turning of the tangent, in turns (0.2, spec §3.3).
    /// Planar Float paths: closed form from the pre-image roots.
    /// Spatial Float paths: Gauss–Legendre quadrature. `None` on
    /// exact paths.
    pub abs_rotation: Option<f64>,
    /// Displacement residual for constructions that cannot impose
    /// the endpoint displacement exactly (planar cubic Hermite —
    /// DECISIONS D7): `|ΔP_implied − ΔP_given|`. `None` where the
    /// construction imposes the displacement exactly (quintics).
    pub residual: Option<C::S>,
}

/// How [`SolutionSet::best`] chooses among branches.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum SelectionPolicy {
    /// Minimise the absolute rotation index `R_abs` (0.2 default,
    /// spec §3.3): similarity- and reparametrisation-invariant, closed
    /// form for planar curves, and the PH literature's shape criterion
    /// (Farouki & Neff 1995; Moon, Farouki & Choi 2001). Ties (within
    /// 1e-12) break by `MinBendingJ`. Falls back to `MinBendingJ` when
    /// no branch carries `abs_rotation` (exact paths).
    MinAbsoluteRotation,
    /// Minimise the exact functional J = ∫|r″|² (default; the only
    /// policy available on exact paths).
    MinBendingJ,
    /// Minimise the classical bending energy E = ∫κ² ds, using the
    /// quadrature values in the metadata. Falls back to
    /// [`SelectionPolicy::MinBendingJ`] if no branch carries an
    /// energy (e.g. an exact-path solve).
    MinBendingEnergy,
    /// Shortest branch.
    MinArcLength,
    /// Longest branch.
    MaxArcLength,
}

/// The full set of solution branches from a Hermite solve — the
/// crate's answer to the incumbent's hidden branch suppression.
///
/// Fixed capacity, no allocation. `N` defaults to 8; solvers that
/// could produce more set `truncated` rather than silently dropping
/// branches (the mcode consult's warning, adopted).
#[derive(Clone, Debug)]
pub struct SolutionSet<C: PhCurve, const N: usize = 8> {
    branches: [Option<Solution<C>>; N],
    len: usize,
    truncated: bool,
}

impl Default for SelectionPolicy {
    /// [`SelectionPolicy::MinAbsoluteRotation`] (0.2; see spec §3.3
    /// for the simulation that moved the default off `MinBendingJ`).
    fn default() -> Self {
        SelectionPolicy::MinAbsoluteRotation
    }
}

impl<C: PhCurve, const N: usize> SolutionSet<C, N> {
    /// An empty set.
    pub fn new() -> Self {
        SolutionSet {
            branches: core::array::from_fn(|_| None),
            len: 0,
            truncated: false,
        }
    }

    /// Add a branch. If the set is full, the branch is dropped and
    /// the set is marked truncated — never silently.
    pub fn push(&mut self, s: Solution<C>) {
        if self.len < N {
            self.branches[self.len] = Some(s);
            self.len += 1;
        } else {
            self.truncated = true;
        }
    }

    /// Number of branches in the set.
    pub fn len(&self) -> usize {
        self.len
    }

    /// True iff there are no branches (e.g. incompatible cubic
    /// Hermite data — see `PlanarPhCubic::hermite_c1`).
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// True iff branches were dropped for capacity.
    pub fn truncated(&self) -> bool {
        self.truncated
    }

    /// Iterate over the branches.
    pub fn iter(&self) -> impl Iterator<Item = &Solution<C>> {
        self.branches[..self.len]
            .iter()
            .map(|b| b.as_ref().expect("filled"))
    }

    /// The branch chosen by `policy`, if the set is non-empty.
    pub fn best(&self, policy: SelectionPolicy) -> Option<&Solution<C>> {
        if policy == SelectionPolicy::MinAbsoluteRotation {
            if let Some(b) = self.best_by_abs_rotation() {
                return Some(b);
            }
            // No branch carries abs_rotation (exact paths): fall back
            // to the exact functional (spec §3.3).
            return self.best(SelectionPolicy::MinBendingJ);
        }
        if policy == SelectionPolicy::MinBendingEnergy {
            if let Some(b) = self.best_by_energy() {
                return Some(b);
            }
            // No branch carries a quadrature energy (exact path):
            // fall back to the exact functional.
            return self.best(SelectionPolicy::MinBendingJ);
        }
        let mut it = self.iter();
        let mut champion = it.next()?;
        for cand in it {
            let better = match policy {
                SelectionPolicy::MinBendingJ => cand.bending_j < champion.bending_j,
                SelectionPolicy::MinArcLength => cand.arc_length < champion.arc_length,
                SelectionPolicy::MaxArcLength => cand.arc_length > champion.arc_length,
                SelectionPolicy::MinBendingEnergy => unreachable!("handled above"),
                SelectionPolicy::MinAbsoluteRotation => unreachable!("handled above"),
            };
            if better {
                champion = cand;
            }
        }
        Some(champion)
    }

    /// Minimum `abs_rotation`; ties within 1e-12 break by
    /// `bending_j` (spec §3.3). `None` when no branch carries it.
    fn best_by_abs_rotation(&self) -> Option<&Solution<C>> {
        let mut champion: Option<&Solution<C>> = None;
        for cand in self.iter() {
            let Some(ar) = cand.abs_rotation else {
                continue;
            };
            match champion {
                None => champion = Some(cand),
                Some(ch) => {
                    let car = ch.abs_rotation.expect("champion has abs_rotation");
                    if ar < car - 1e-12 {
                        champion = Some(cand);
                    } else if (ar - car).abs() <= 1e-12 && cand.bending_j < ch.bending_j {
                        champion = Some(cand);
                    }
                }
            }
        }
        champion
    }

    fn best_by_energy(&self) -> Option<&Solution<C>> {
        let mut champion: Option<&Solution<C>> = None;
        for cand in self.iter() {
            if let Some(e) = cand.bending_energy {
                match champion {
                    None => champion = Some(cand),
                    Some(ch) if e < ch.bending_energy.expect("champion has energy") => {
                        champion = Some(cand);
                    }
                    _ => {}
                }
            }
        }
        champion
    }

    /// The curve chosen by `policy`, consuming the set.
    pub fn into_best(self, policy: SelectionPolicy) -> Option<C> {
        self.best(policy).map(|s| s.curve.clone())
    }
}

impl<C: PhCurve, const N: usize> Default for SolutionSet<C, N> {
    fn default() -> Self {
        Self::new()
    }
}

/// Adaptive Simpson quadrature with an error estimate. Used for the
/// one genuinely non-polynomial quantity in the crate — the
/// classical bending energy (DECISIONS D2) — where it replaces the
/// incumbent's 25-point Riemann sum with something whose error is
/// measured, not hoped for.
///
/// Returns `(value, error_estimate)`.
pub(crate) fn adaptive_simpson(f: &dyn Fn(f64) -> f64, a: f64, b: f64, eps: f64) -> (f64, f64) {
    fn simpson(fa: f64, fm: f64, fb: f64, a: f64, b: f64) -> f64 {
        (b - a) * (fa + 4.0 * fm + fb) / 6.0
    }
    #[allow(clippy::too_many_arguments)] // recursive kernel: state is the signature
    fn recurse(
        f: &dyn Fn(f64) -> f64,
        a: f64,
        b: f64,
        fa: f64,
        fm: f64,
        fb: f64,
        whole: f64,
        eps: f64,
        depth: usize,
        budget: &mut usize,
    ) -> (f64, f64) {
        let m = 0.5 * (a + b);
        let lm = 0.5 * (a + m);
        let rm = 0.5 * (m + b);
        let flm = f(lm);
        let frm = f(rm);
        *budget = budget.saturating_sub(2);
        let left = simpson(fa, flm, fm, a, m);
        let right = simpson(fm, frm, fb, m, b);
        let delta = left + right - whole;
        // The budget matters: near a cusp the bending-energy density
        // blows up and an uncapped recursion subdivides ~2^depth
        // times. The energy is *metadata* (DECISIONS D2) — a
        // bounded-effort estimate with an honest error figure beats
        // an unbounded wait. (The battery caught the unbounded
        // version hanging a Hermite call past 100 s.)
        if depth == 0 || *budget == 0 || delta.abs() <= 15.0 * eps {
            (left + right + delta / 15.0, delta.abs() / 15.0)
        } else {
            let (lv, le) = recurse(f, a, m, fa, flm, fm, left, 0.5 * eps, depth - 1, budget);
            let (rv, re) = recurse(f, m, b, fm, frm, fb, right, 0.5 * eps, depth - 1, budget);
            (lv + rv, le + re)
        }
    }
    let fa = f(a);
    let fb = f(b);
    let fm = f(0.5 * (a + b));
    let whole = simpson(fa, fm, fb, a, b);
    let mut budget = 8192usize;
    recurse(f, a, b, fa, fm, fb, whole, eps, 24, &mut budget)
}
