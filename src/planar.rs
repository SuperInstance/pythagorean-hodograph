//! Planar PH curves: pre-image `w ∈ ℂ[ξ]`, hodograph `r′(ξ) = w(ξ)²`.
//!
//! Two families ship in v0.1:
//!
//! - [`PlanarPhCubic`] — `w` of degree 1. Planar PH cubics are the
//!   cuspidal cubics of Farouki–Sakkalis; their shape is fully
//!   classified, and C¹ Hermite data over-determine them (see
//!   [`PlanarPhCubic::hermite_c1`]).
//! - [`PlanarPhQuintic`] — `w` of degree 2. The workhorse: C¹ Hermite
//!   interpolation with a four-branch solution family, all of which
//!   are returned.
//!
//! Everything is generic over the scalar. Construction from a
//! pre-image, evaluation, arc length and curvature need only a
//! [`Field`](crate::Field)/[`Real`]; Hermite solves need a [`Float`] (they take
//! square roots of the end derivatives); control-point reconstruction
//! is closed-form in the plane and works over floats *and* — when
//! the needed square root exists in ℚ(i) — over `Rational`.

use crate::bern::{bernstein_bilinear, Bern};
use crate::curve::{adaptive_simpson, PhCurve, PlanarCurve, Solution, SolutionSet};
use crate::error::{Error, Result};
use crate::geom::{Cx, Vec2};
use crate::scalar::{Float, Real};

/// Complex square root (principal branch), for `S: Float`.
///
/// Numerically stable form: the larger of u, v is computed from
/// `(|z| ± Re z)/2` (no cancellation on that side) and the smaller
/// by division, `v = Im z / (2u)`. The naive both-roots form loses
/// the small component entirely when `z` is near the real axis —
/// battery B4's near-antiparallel case (d = (1, 1e-7)) is exactly
/// that failure, caught by the battery.
fn csqrt<S: Float>(z: Cx<S>) -> Cx<S> {
    let r = z.clone().norm_sq().sqrt(); // |z|
    let two = S::one() + S::one();
    if z.re >= S::zero() {
        let u = ((r + z.re.clone()) / two.clone()).sqrt();
        if u.is_zero() {
            return Cx::zero();
        }
        let v = z.im / (two * u.clone());
        Cx::new(u, v)
    } else {
        let mut v = ((r.clone() - z.re.clone()) / two.clone()).sqrt();
        if z.im < S::zero() {
            v = -v;
        }
        if v.is_zero() {
            // z is a negative real: root is +i sqrt(|z|).
            return Cx::new(S::zero(), r.sqrt());
        }
        let u = z.im / (two.clone() * v.clone());
        Cx::new(u, v)
    }
}

/// Bending energy E = ∫₀¹ det(r′,r″)² / σ⁵ dξ by adaptive quadrature
/// (Float paths only; DECISIONS D2).
fn bending_energy_planar<S, C>(curve: &C) -> f64
where
    S: Float,
    C: PlanarCurve<S>,
{
    let f = |t: f64| -> f64 {
        let tt = C::S::from_f64(t);
        let d1 = curve.deriv(tt.clone());
        let d2 = curve.deriv2(tt.clone());
        let det = d1.cross(d2).to_f64();
        let sig = curve.speed(tt).to_f64();
        if sig.abs() < 1e-300 {
            1e300 // cusp: energy density blows up; report a huge finite value
        } else {
            det * det / (sig * sig * sig * sig * sig)
        }
    };
    adaptive_simpson(&f, 0.0, 1.0, 1e-10).0
}

/// J = ∫₀¹ |r″|² dξ for a planar hodograph (exact; DECISIONS D2).
fn bending_j_planar<S: Real, const CAP: usize>(hod: &Bern<Vec2<S>, CAP>) -> S {
    let d2 = hod.derivative();
    let sq: Bern<S, 12> = bernstein_bilinear(&d2, &d2, |a, b| a.dot(b), S::zero());
    sq.integral_01()
}

// ---------------------------------------------------------------------------
// Quintic
// ---------------------------------------------------------------------------

/// A planar PH quintic: `r′ = w²` with `w` a quadratic complex
/// polynomial (Bernstein coefficients `w[0..3]`).
///
/// Construct from a pre-image with [`PlanarPhQuintic::from_preimage`],
/// from Hermite data with [`PlanarPhQuintic::hermite_c1`], or from
/// Bézier control points with
/// [`PlanarPhQuintic::from_control_points`].
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct PlanarPhQuintic<S: Real> {
    preimage: Bern<Cx<S>, 3>,
    hod: Bern<Vec2<S>, 5>,
    sigma: Bern<S, 9>,
    ctrl: Bern<Vec2<S>, 6>,
}

impl<S: Real> PlanarPhQuintic<S> {
    /// Construct from a start point and a quadratic complex
    /// pre-image (Bernstein coefficients).
    ///
    /// # Examples
    ///
    /// ```
    /// use pythagorean_hodograph::{PlanarPhQuintic, Cx, Vec2, PhCurve};
    /// // w = 1 + i·t-ish pre-image (Bernstein coeffs 1, i, -1):
    /// let c = PlanarPhQuintic::<f64>::from_preimage(
    ///     Vec2::new(0.0, 0.0),
    ///     [Cx::new(1.0, 0.0), Cx::new(0.0, 1.0), Cx::new(-1.0, 0.0)],
    /// ).unwrap();
    /// // Exact for this data (battery B1): total length 7/15.
    /// assert!((c.total_arc_length() - 7.0 / 15.0).abs() < 1e-12);
    /// ```
    pub fn from_preimage(start: Vec2<S>, w: [Cx<S>; 3]) -> Result<Self> {
        if w.iter().all(|c| c.re.is_zero() && c.im.is_zero()) {
            return Err(Error::ZeroPreimage);
        }
        let preimage = Bern::from_coeffs(&w);
        let hod_cx: Bern<Cx<S>, 5> = bernstein_bilinear::<_, _, _, S, 3, 5>(&preimage, &preimage, |a, b| a * b, Cx::zero());
        let hod: Bern<Vec2<S>, 5> = hod_cx.map(|c| Vec2::new(c.re, c.im));
        let wconj: Bern<Cx<S>, 3> = preimage.map(|c| c.conj());
        let sigma_cx: Bern<Cx<S>, 9> =
            bernstein_bilinear::<_, _, _, S, 3, 9>(&preimage, &wconj, |a, b| a * b, Cx::zero());
        let sigma: Bern<S, 9> = sigma_cx.map(|c| c.re);
        let ctrl: Bern<Vec2<S>, 6> = hod.integrate_from(start);
        Ok(PlanarPhQuintic { preimage, hod, sigma, ctrl })
    }

    /// The pre-image's Bernstein coefficients — the public,
    /// two-way representation (DECISIONS: the pre-image *is* the API).
    pub fn preimage(&self) -> &[Cx<S>] {
        self.preimage.coeffs()
    }

    /// The Bézier control points (the CAD-facing form).
    pub fn control_points(&self) -> [Vec2<S>; 6] {
        let c = self.ctrl.coeffs();
        [c[0].clone(), c[1].clone(), c[2].clone(), c[3].clone(), c[4].clone(), c[5].clone()]
    }

    fn solution(&self, branch: u8, energy: Option<f64>) -> Solution<Self> {
        Solution {
            curve: self.clone(),
            branch,
            arc_length: self.total_arc_length(),
            bending_j: bending_j_planar(&self.hod),
            bending_energy: energy,
            residual: None,
        }
    }
}

impl<S: Float> PlanarPhQuintic<S> {
    /// C¹ Hermite interpolation: the four PH quintics matching
    /// endpoints `p0, p1` and end derivatives `d0, d1`.
    ///
    /// **All four branches are returned.** Branch index encodes
    /// `(sign of w₂ root) · 2 + (quadratic root index)`. Choose with
    /// [`SolutionSet::best`]; the classical choice is
    /// [`SelectionPolicy::MinBendingEnergy`](crate::SelectionPolicy)
    /// (here: by the exact functional J by default — DECISIONS D2).
    ///
    /// # Examples
    ///
    /// ```
    /// use pythagorean_hodograph::{PlanarPhQuintic, Vec2, PhCurve, SelectionPolicy};
    /// let set = PlanarPhQuintic::hermite_c1(
    ///     Vec2::new(0.0, 0.0), Vec2::new(1.0, 0.5),
    ///     Vec2::new(1.0, 0.0), Vec2::new(0.5, -1.0),
    /// ).unwrap();
    /// assert_eq!(set.len(), 4);
    /// let best = set.into_best(SelectionPolicy::MinBendingJ).unwrap();
    /// assert_eq!(best.point(0.0), Vec2::new(0.0, 0.0));
    /// ```
    pub fn hermite_c1(
        p0: Vec2<S>,
        d0: Vec2<S>,
        p1: Vec2<S>,
        d1: Vec2<S>,
    ) -> Result<SolutionSet<Self>> {
        if d0.clone().norm_sq().is_zero() || d1.clone().norm_sq().is_zero() {
            return Err(Error::ZeroDerivative);
        }
        let dpv = p1.clone() - p0.clone();
        let dp = Cx::new(dpv.x, dpv.y);
        let w0 = csqrt(Cx::new(d0.x, d0.y));
        let w2p = csqrt(Cx::new(d1.x, d1.y));
        // Quadratic for w1: A w1^2 + B w1 + C = 0 with
        // A = 2/15, B = (w0 + w2)/5,
        // C = (w0^2 + w2^2)/5 + w0 w2/15 - ΔP.
        let a = S::from_ratio(2, 15);
        let mut set = SolutionSet::new();
        let mut branch = 0u8;
        for w2sign in [S::one(), -S::one()] {
            let w2 = w2p.clone() * w2sign;
            let b = (w0.clone() + w2.clone()) / S::from_i64(5);
            let c = (w0.clone() * w0.clone() + w2.clone() * w2.clone()) / S::from_i64(5)
                + w0.clone() * w2.clone() / S::from_i64(15)
                - dp.clone();
            let disc = csqrt(b.clone() * b.clone() - c * (a.clone() * S::from_i64(4)));
            for root_sign in [S::one(), -S::one()] {
                let w1 = (-b.clone() + disc.clone() * root_sign) / (a.clone() * (S::one() + S::one()));
                let curve = Self::from_preimage(p0.clone(), [w0.clone(), w1, w2.clone()])?;
                let energy = bending_energy_planar(&curve);
                set.push(curve.solution(branch, Some(energy)));
                branch += 1;
            }
        }
        Ok(set)
    }

    /// The branch of [`PlanarPhQuintic::hermite_c1`] chosen by
    /// `policy` — convenience for callers who want the classical
    /// single-answer API without suppressing the set's existence.
    pub fn hermite_c1_best(
        p0: Vec2<S>,
        d0: Vec2<S>,
        p1: Vec2<S>,
        d1: Vec2<S>,
        policy: crate::SelectionPolicy,
    ) -> Result<Self> {
        let set = Self::hermite_c1(p0, d0, p1, d1)?;
        set.into_best(policy).ok_or(Error::Numerical { what: "planar Hermite produced no branches" })
    }

    /// Reconstruct a PH quintic from its Bézier control points
    /// (floats; the hodograph is factored by one complex square
    /// root and the factorisation is *verified* against every
    /// hodograph coefficient).
    ///
    /// `tol` is the absolute tolerance on hodograph coefficients for
    /// the verification. For an exact verdict use
    /// `from_control_points_exact` (feature `exact`).
    ///
    /// # Examples
    ///
    /// ```
    /// use pythagorean_hodograph::{PlanarPhQuintic, Cx, Vec2};
    /// let c = PlanarPhQuintic::<f64>::from_preimage(
    ///     Vec2::new(0.0, 0.0),
    ///     [Cx::new(1.0, 0.0), Cx::new(0.0, 1.0), Cx::new(-1.0, 0.0)],
    /// ).unwrap();
    /// let back = PlanarPhQuintic::<f64>::from_control_points(&c.control_points(), 1e-9).unwrap();
    /// for (a, b) in back.control_points().iter().zip(c.control_points().iter()) {
    ///     assert!((a.x - b.x).abs() < 1e-12 && (a.y - b.y).abs() < 1e-12);
    /// }
    /// ```
    pub fn from_control_points(ctrl: &[Vec2<S>; 6], tol: S) -> Result<Self> {
        let h = hodograph_from_ctrl(ctrl);
        // Try both relative signs of (w0, w2); w1 follows from h1 = w0 w1.
        let w0p = csqrt(h[0].clone());
        let w2p = csqrt(h[4].clone());
        for w2sign in [S::one(), -S::one()] {
            let w0 = w0p.clone();
            let w2 = w2p.clone() * w2sign;
            let w1 = if !w0.clone().norm_sq().is_zero() {
                h[1].clone() / w0.clone()
            } else if !w2.clone().norm_sq().is_zero() {
                h[3].clone() / w2.clone()
            } else {
                // w0 = w2 = 0: h2 = (2/3) w1^2.
                csqrt(h[2].clone() * S::from_ratio(3, 2))
            };
            if verify_hodograph(&[w0.clone(), w1.clone(), w2.clone()], &h, tol.clone()) {
                return Self::from_preimage(ctrl[0].clone(), [w0, w1, w2]);
            }
        }
        Err(Error::NotPh { detail: "hodograph does not factor as w^2 within tolerance" })
    }
}

/// Hodograph Bernstein coefficients from quintic control points:
/// `H_i = 5 (P_{i+1} − P_i)`.
fn hodograph_from_ctrl<S: Real>(ctrl: &[Vec2<S>; 6]) -> [Cx<S>; 5] {
    let five = S::from_i64(5);
    let mut h: [Cx<S>; 5] = core::array::from_fn(|_| Cx::zero());
    for i in 0..5 {
        let d = (ctrl[i + 1].clone() - ctrl[i].clone()) * five.clone();
        h[i] = Cx::new(d.x, d.y);
    }
    h
}

/// Check that `w`'s squared hodograph matches `h` coefficient-wise
/// within `tol` (max norm of the difference).
fn verify_hodograph<S: Float>(w: &[Cx<S>; 3], h: &[Cx<S>; 5], tol: S) -> bool {
    // h_k must equal Σ_{i+j=k} C(2,i)C(2,j)/C(4,k) · w_i w_j.
    let binom2 = [1i64, 2, 1];
    let binom4 = [1i64, 4, 6, 4, 1];
    for k in 0..5 {
        let mut acc = Cx::zero();
        for i in 0..3 {
            for j in 0..3 {
                if i + j == k {
                    let weight = S::from_i64(binom2[i] * binom2[j]) / S::from_i64(binom4[k]);
                    acc = acc + w[i].clone() * w[j].clone() * weight;
                }
            }
        }
        if (acc - h[k].clone()).norm_sq() > tol.clone() * tol.clone() {
            return false;
        }
    }
    true
}

impl<S: Real> PhCurve for PlanarPhQuintic<S> {
    type S = S;
    type Point = Vec2<S>;
    fn point(&self, t: S) -> Vec2<S> {
        self.ctrl.eval(t)
    }
    fn deriv(&self, t: S) -> Vec2<S> {
        self.hod.eval(t)
    }
    fn deriv2(&self, t: S) -> Vec2<S> {
        self.hod.derivative().eval(t)
    }
    fn deriv3(&self, t: S) -> Vec2<S> {
        self.hod.derivative().derivative().eval(t)
    }
    fn speed_poly(&self) -> &Bern<S, 9> {
        &self.sigma
    }
}

// ---------------------------------------------------------------------------
// Cubic
// ---------------------------------------------------------------------------

/// A planar PH cubic: `r′ = w²` with `w` of degree 1.
///
/// Planar PH cubics are cuspidal: `w` has a real root ξ₀ (counted
/// with the complex structure), and where `w(ξ₀) = 0` the curve has
/// a cusp (σ(ξ₀) = 0). This is a classification fact about the
/// family, not a defect of any particular cubic.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct PlanarPhCubic<S: Real> {
    preimage: Bern<Cx<S>, 2>,
    hod: Bern<Vec2<S>, 3>,
    sigma: Bern<S, 9>,
    ctrl: Bern<Vec2<S>, 4>,
}

impl<S: Real> PlanarPhCubic<S> {
    /// Construct from a start point and a degree-1 complex pre-image.
    ///
    /// # Examples
    ///
    /// ```
    /// use pythagorean_hodograph::{PlanarPhCubic, Cx, Vec2, PhCurve};
    /// // w(ξ) = 1 - 2ξ: the cusp fixture of battery B9b.
    /// let c = PlanarPhCubic::<f64>::from_preimage(
    ///     Vec2::new(0.0, 0.0),
    ///     [Cx::new(1.0, 0.0), Cx::new(-1.0, 0.0)],
    /// ).unwrap();
    /// assert!((c.total_arc_length() - 1.0 / 3.0).abs() < 1e-12);
    /// assert!(c.speed(0.5).abs() < 1e-15); // σ(1/2) = 0: the cusp
    /// ```
    pub fn from_preimage(start: Vec2<S>, w: [Cx<S>; 2]) -> Result<Self> {
        if w.iter().all(|c| c.re.is_zero() && c.im.is_zero()) {
            return Err(Error::ZeroPreimage);
        }
        let preimage = Bern::from_coeffs(&w);
        let hod_cx: Bern<Cx<S>, 3> = bernstein_bilinear::<_, _, _, S, 2, 3>(&preimage, &preimage, |a, b| a * b, Cx::zero());
        let hod: Bern<Vec2<S>, 3> = hod_cx.map(|c| Vec2::new(c.re, c.im));
        let wconj: Bern<Cx<S>, 2> = preimage.map(|c| c.conj());
        let sigma_cx: Bern<Cx<S>, 5> =
            bernstein_bilinear::<_, _, _, S, 2, 5>(&preimage, &wconj, |a, b| a * b, Cx::zero());
        let sigma: Bern<S, 9> = sigma_cx.map(|c| c.re);
        let ctrl: Bern<Vec2<S>, 4> = hod.integrate_from(start);
        Ok(PlanarPhCubic { preimage, hod, sigma, ctrl })
    }

    /// The pre-image's Bernstein coefficients.
    pub fn preimage(&self) -> &[Cx<S>] {
        self.preimage.coeffs()
    }

    /// The Bézier control points.
    pub fn control_points(&self) -> [Vec2<S>; 4] {
        let c = self.ctrl.coeffs();
        [c[0].clone(), c[1].clone(), c[2].clone(), c[3].clone()]
    }

    fn solution(&self, branch: u8, residual: S, energy: Option<f64>) -> Solution<Self> {
        Solution {
            curve: self.clone(),
            branch,
            arc_length: self.total_arc_length(),
            bending_j: bending_j_planar(&self.hod),
            bending_energy: energy,
            residual: Some(residual),
        }
    }
}

impl<S: Float> PlanarPhCubic<S> {
    /// All sign candidates for C¹ Hermite data, with the displacement
    /// residual of each in its metadata (DECISIONS D7).
    ///
    /// A PH cubic's pre-image has four real degrees of freedom; C¹
    /// Hermite data impose six conditions beyond the start point, so
    /// a cubic interpolant exists only for *compatible* data. This
    /// function returns the (up to) two candidate curves determined
    /// by the end derivatives, each carrying
    /// `residual = |ΔP_implied − ΔP_given|`; use
    /// [`PlanarPhCubic::hermite_c1`] to filter by a tolerance.
    pub fn hermite_c1_candidates(
        p0: Vec2<S>,
        d0: Vec2<S>,
        p1: Vec2<S>,
        d1: Vec2<S>,
    ) -> Result<SolutionSet<Self>> {
        if d0.clone().norm_sq().is_zero() || d1.clone().norm_sq().is_zero() {
            return Err(Error::ZeroDerivative);
        }
        let dp = p1.clone() - p0.clone();
        let w0 = csqrt(Cx::new(d0.x, d0.y));
        let w1p = csqrt(Cx::new(d1.x, d1.y));
        let mut set = SolutionSet::new();
        for (branch, w1sign) in [S::one(), -S::one()].into_iter().enumerate() {
            let branch = branch as u8;
            let w1 = w1p.clone() * w1sign;
            let curve = Self::from_preimage(p0.clone(), [w0.clone(), w1])?;
            let implied = curve.control_points()[3].clone() - p0.clone();
            let residual = (implied - dp.clone()).norm_sq().sqrt();
            let energy = bending_energy_planar(&curve);
            set.push(curve.solution(branch, residual, Some(energy)));
        }
        Ok(set)
    }

    /// C¹ Hermite interpolation by a PH cubic, keeping only branches
    /// whose displacement residual is at most `tol`. For generic
    /// data the set is empty — that is the correct answer for this
    /// family (DECISIONS D7), not a failure.
    ///
    /// # Examples
    ///
    /// ```
    /// use pythagorean_hodograph::{PlanarPhCubic, Cx, Vec2, PhCurve};
    /// // Data manufactured from the cubic w = (1, 1+i) (battery B9a):
    /// // endpoints (0,0) -> (2/3, 1), end derivatives (1,0) and
    /// // (1+i)^2 = (0,2)... read off the fixture's hodograph ends.
    /// let src = PlanarPhCubic::from_preimage(
    ///     Vec2::new(0.0, 0.0),
    ///     [Cx::new(1.0, 0.0), Cx::new(1.0, 1.0)],
    /// ).unwrap();
    /// let set = PlanarPhCubic::hermite_c1(
    ///     Vec2::new(0.0, 0.0), src.deriv(0.0),
    ///     src.point(1.0), src.deriv(1.0), 1e-9,
    /// ).unwrap();
    /// assert!(!set.is_empty());
    /// ```
    pub fn hermite_c1(
        p0: Vec2<S>,
        d0: Vec2<S>,
        p1: Vec2<S>,
        d1: Vec2<S>,
        tol: S,
    ) -> Result<SolutionSet<Self>> {
        let all = Self::hermite_c1_candidates(p0, d0, p1, d1)?;
        let mut set = SolutionSet::new();
        for s in all.iter() {
            if s.residual.clone().expect("cubic candidates carry residuals") <= tol {
                set.push(s.clone());
            }
        }
        Ok(set)
    }

    /// Reconstruct a PH cubic from its Bézier control points
    /// (floats; verified factorisation, as for the quintic).
    pub fn from_control_points(ctrl: &[Vec2<S>; 4], tol: S) -> Result<Self> {
        let three = S::from_i64(3);
        let mut h: [Cx<S>; 3] = core::array::from_fn(|_| Cx::zero());
        for i in 0..3 {
            let d = (ctrl[i + 1].clone() - ctrl[i].clone()) * three.clone();
            h[i] = Cx::new(d.x, d.y);
        }
        let w0 = csqrt(h[0].clone());
        let w1p = csqrt(h[2].clone());
        for w1sign in [S::one(), -S::one()] {
            let w1 = w1p.clone() * w1sign;
            // h1 must equal w0 w1.
            if (w0.clone() * w1.clone() - h[1].clone()).norm_sq() <= tol.clone() * tol.clone() {
                return Self::from_preimage(ctrl[0].clone(), [w0.clone(), w1]);
            }
        }
        Err(Error::NotPh { detail: "cubic hodograph does not factor as w^2 within tolerance" })
    }
}

impl<S: Real> PhCurve for PlanarPhCubic<S> {
    type S = S;
    type Point = Vec2<S>;
    fn point(&self, t: S) -> Vec2<S> {
        self.ctrl.eval(t)
    }
    fn deriv(&self, t: S) -> Vec2<S> {
        self.hod.eval(t)
    }
    fn deriv2(&self, t: S) -> Vec2<S> {
        self.hod.derivative().eval(t)
    }
    fn deriv3(&self, t: S) -> Vec2<S> {
        self.hod.derivative().derivative().eval(t)
    }
    fn speed_poly(&self) -> &Bern<S, 9> {
        &self.sigma
    }
}
