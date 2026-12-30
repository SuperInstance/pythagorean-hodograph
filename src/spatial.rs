//! Spatial PH curves: pre-image `A ∈ ℍ[ξ]`, hodograph
//! `r′(ξ) = A(ξ) · i · A*(ξ)`, speed `σ = |A|²`.
//!
//! v0.1 ships the quintic family (quadratic quaternion pre-image) —
//! the family the incumbent implements, rebuilt with public
//! pre-images, generic scalars, all Hermite branches, and an exact
//! backend. Spatial PH *cubics* are all helices (a classification
//! theorem of Farouki et al.); the named cubic type arrives in v0.2
//! with the classification stated in its docs, rather than as a
//! silent special case here.

use crate::bern::{bernstein_bilinear, Bern};
use crate::curve::{adaptive_simpson, PhCurve, Solution, SolutionSet, SpatialCurve};
use crate::error::{Error, Result};
use crate::geom::{Quat, Vec3};
use crate::scalar::{Float, Real};

/// Bending energy E = ∫₀¹ |r′×r″|² / σ⁵ dξ by adaptive quadrature
/// (Float paths only; DECISIONS D2).
fn bending_energy_spatial<S, C>(curve: &C) -> f64
where
    S: Float,
    C: SpatialCurve<S>,
{
    let f = |t: f64| -> f64 {
        let tt = C::S::from_f64(t);
        let d1 = curve.deriv(tt.clone());
        let d2 = curve.deriv2(tt.clone());
        let cross_sq = d1.cross(d2).norm_sq().to_f64();
        let sig = curve.speed(tt).to_f64();
        if sig.abs() < 1e-300 {
            1e300
        } else {
            cross_sq / (sig * sig * sig * sig * sig)
        }
    };
    adaptive_simpson(&f, 0.0, 1.0, 1e-10).0
}

/// J = ∫₀¹ |r″|² dξ for a spatial hodograph (exact; DECISIONS D2).
fn bending_j_spatial<S: Real, const CAP: usize>(hod: &Bern<Vec3<S>, CAP>) -> S {
    let d2 = hod.derivative();
    let sq: Bern<S, 12> = bernstein_bilinear(&d2, &d2, |a, b| a.dot(b), S::zero());
    sq.integral_01()
}

/// One member of the one-parameter family `{A : A·i·A* = v}`,
/// in the canonical gauge.
///
/// Two charts (DECISIONS D4): chart B sets the scalar part `w = 0`
/// and is singular only for `v` along −x; chart A sets `z = 0` and
/// is singular only for `v` along +x. The chart whose singularity is
/// *farther* from `v` is used, so the division is always by a
/// quantity ≥ √(|v|/2)-ish — the incumbent's ν → 1 cliff does not
/// exist here.
fn solve_preimage<S: Float>(v: Vec3<S>) -> Quat<S> {
    let zero = S::zero();
    if v.clone().norm_sq().is_zero() {
        return Quat::zero();
    }
    let sig = v.clone().norm_sq().sqrt(); // |v| = |A|^2
    let two = S::one() + S::one();
    if v.x >= zero.clone() {
        // Chart B (w = 0): x = sqrt((σ + vx)/2) ≥ sqrt(σ/2) > 0.
        let x = ((sig + v.x.clone()) / two.clone()).sqrt();
        Quat::new(
            zero,
            x.clone(),
            v.y / (two.clone() * x.clone()),
            v.z / (two * x),
        )
    } else {
        // Chart A (z = 0): y = sqrt((σ − vx)/2) > sqrt(σ/2) > 0.
        let y = ((sig - v.x) / two.clone()).sqrt();
        Quat::new(
            -v.z.clone() / (two.clone() * y.clone()),
            v.y / (two.clone() * y.clone()),
            y,
            zero,
        )
    }
}

/// The unit quaternion rotating +x onto `v`'s direction, built from
/// the pre-image family of `v` itself: if `A·i·A* = v` then
/// `q = A/|A|` satisfies `q·i·q* = v/|v|`.
fn rotation_to<S: Float>(v: Vec3<S>) -> Quat<S> {
    let a = solve_preimage(v);
    let n = a.clone().norm_sq().sqrt();
    if n.is_zero() {
        return Quat::one();
    }
    a / n
}

/// Rotate a vector by a unit quaternion's *inverse*: `q* · v · q`.
fn rotate_inv<S: Real>(q: Quat<S>, v: Vec3<S>) -> Vec3<S> {
    (q.clone().conj() * Quat::from_vec(v) * q).vec()
}

/// A spatial PH quintic: `r′ = A·i·A*` with `A` a quadratic
/// quaternion polynomial (Bernstein coefficients `a[0..3]`).
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct SpatialPhQuintic<S: Real> {
    preimage: Bern<Quat<S>, 3>,
    hod: Bern<Vec3<S>, 5>,
    sigma: Bern<S, 9>,
    ctrl: Bern<Vec3<S>, 6>,
}

impl<S: Real> SpatialPhQuintic<S> {
    /// Construct from a start point and a quadratic quaternion
    /// pre-image (Bernstein coefficients).
    ///
    /// # Examples
    ///
    /// ```
    /// use pythagorean_hodograph::{SpatialPhQuintic, Quat, Vec3, PhCurve};
    /// // Constant pre-image A = 1: r(t) = (t, 0, 0), a unit segment.
    /// let a = Quat::new(1.0, 0.0, 0.0, 0.0);
    /// let c = SpatialPhQuintic::<f64>::from_preimage(Vec3::new(0.0, 0.0, 0.0), [a; 3]).unwrap();
    /// assert!((c.total_arc_length() - 1.0).abs() < 1e-12);
    /// assert_eq!(c.point(0.5), Vec3::new(0.5, 0.0, 0.0));
    /// ```
    pub fn from_preimage(start: Vec3<S>, a: [Quat<S>; 3]) -> Result<Self> {
        if a.iter().all(|q| q.clone().norm_sq().is_zero()) {
            return Err(Error::ZeroPreimage);
        }
        let preimage = Bern::from_coeffs(&a);
        // Hodograph: A(ξ) · (i A(ξ)*), a polynomial product.
        let ia_conj: Bern<Quat<S>, 3> = preimage.map(|q| Quat::i() * q.conj());
        let hod_q: Bern<Quat<S>, 5> =
            bernstein_bilinear::<_, _, _, S, 3, 5>(&preimage, &ia_conj, |p, q| p * q, Quat::zero());
        let hod: Bern<Vec3<S>, 5> = hod_q.map(|q| q.vec());
        let sigma: Bern<S, 9> = bernstein_bilinear::<_, _, _, S, 3, 9>(
            &preimage,
            &preimage,
            |p, q| p.dot(q),
            S::zero(),
        );
        let ctrl: Bern<Vec3<S>, 6> = hod.integrate_from(start);
        Ok(SpatialPhQuintic {
            preimage,
            hod,
            sigma,
            ctrl,
        })
    }

    /// The pre-image's Bernstein coefficients — public, as with the
    /// planar family.
    pub fn preimage(&self) -> &[Quat<S>] {
        self.preimage.coeffs()
    }

    /// The start point.
    pub fn start(&self) -> Vec3<S> {
        self.ctrl.coeff(0)
    }

    /// The pre-image polynomial evaluated at `t`: `A(t)`. Its Hopf
    /// image is the ERF (see [`SpatialPhQuintic::erf_unnormalized`]).
    pub fn preimage_eval(&self, t: S) -> Quat<S> {
        self.preimage.eval(t)
    }

    /// The same curve with its pre-image negated. `A` and `−A` give
    /// the same hodograph, so the geometry is identical; only the
    /// Euler–Rodrigues frame's representative changes (the ERF is a
    /// double cover). Spline construction uses this to make frames
    /// continuous across segments (DECISIONS D5).
    pub fn with_sign_flipped_preimage(&self) -> Self {
        SpatialPhQuintic {
            preimage: self.preimage.map(|q| -q),
            hod: self.hod.clone(),
            sigma: self.sigma.clone(),
            ctrl: self.ctrl.clone(),
        }
    }

    /// The Bézier control points.
    pub fn control_points(&self) -> [Vec3<S>; 6] {
        let c = self.ctrl.coeffs();
        [
            c[0].clone(),
            c[1].clone(),
            c[2].clone(),
            c[3].clone(),
            c[4].clone(),
            c[5].clone(),
        ]
    }

    /// The Euler–Rodrigues frame at `t`, *unnormalised*: the three
    /// vectors `A·i·A*`, `A·j·A*`, `A·k·A*`, each of norm σ(t).
    /// Field operations only — exact over `Rational`.
    ///
    /// Note (the fact the incumbent's docs blur): the ERF is **not**
    /// rotation-minimising. Rational RMFs exist only on the RRMF
    /// subset of PH curves; the RMF arrives in v0.2 with that
    /// characterisation attached.
    pub fn erf_unnormalized(&self, t: S) -> [Vec3<S>; 3] {
        self.preimage.eval(t).hopf()
    }

    fn solution(
        &self,
        branch: u8,
        energy: Option<f64>,
        abs_rotation: Option<f64>,
    ) -> Solution<Self> {
        Solution {
            curve: self.clone(),
            branch,
            arc_length: self.total_arc_length(),
            bending_j: bending_j_spatial(&self.hod),
            bending_energy: energy,
            abs_rotation,
            residual: None,
        }
    }
}

impl<S: Float> SpatialPhQuintic<S> {
    /// The Euler–Rodrigues frame at `t`, normalised to an
    /// orthonormal right-handed frame whose first vector is the unit
    /// tangent.
    ///
    /// # Examples
    ///
    /// ```
    /// use pythagorean_hodograph::{SpatialPhQuintic, Quat, Vec3, PhCurve, SpatialCurve};
    /// let a = [Quat::new(1.0, 0.0, 0.0, 0.0),
    ///          Quat::new(0.8, 0.2, 0.1, 0.0),
    ///          Quat::new(0.5, 0.0, 0.3, 0.2)];
    /// let c = SpatialPhQuintic::<f64>::from_preimage(Vec3::new(0.0, 0.0, 0.0), a).unwrap();
    /// let f = c.erf(0.5);
    /// assert!((f[0].norm_sq() - 1.0).abs() < 1e-12);
    /// assert!((f[0].dot(f[1])).abs() < 1e-12);
    /// ```
    pub fn erf(&self, t: S) -> [Vec3<S>; 3] {
        let sig = self.speed(t.clone());
        let f = self.erf_unnormalized(t);
        [
            f[0].clone() / sig.clone(),
            f[1].clone() / sig.clone(),
            f[2].clone() / sig,
        ]
    }

    /// C¹ Hermite interpolation: the four spatial PH quintics
    /// matching endpoints `p0, p1` and end derivatives `d0, d1`.
    ///
    /// Construction (DECISIONS D4): rotate by the quaternion built
    /// from `d0 + d1`, take canonical-gauge end pre-images, solve the
    /// middle coefficient from the displacement identity
    /// `A₁ = −¾(A₀+A₂) + r/4` with `r·i·r* = 120ΔP − 15(d₀+d₁) +
    /// 5(A₀iA₂* + A₂iA₀*)`, and enumerate the four sign branches of
    /// (A₀, A₂). **All four are returned.**
    ///
    /// # Examples
    ///
    /// ```
    /// use pythagorean_hodograph::{SpatialPhQuintic, Vec3, PhCurve};
    /// let set = SpatialPhQuintic::hermite_c1(
    ///     Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 2.0, 0.0),
    ///     Vec3::new(2.0, 0.0, 0.0), Vec3::new(0.0, -2.0, 0.0),
    /// ).unwrap();
    /// assert_eq!(set.len(), 4);
    /// for b in set.iter() {
    ///     assert_eq!(b.curve.point(0.0), Vec3::new(0.0, 0.0, 0.0));
    ///     assert!((b.curve.deriv(1.0) - Vec3::new(0.0, -2.0, 0.0)).norm_sq() < 1e-18);
    /// }
    /// ```
    pub fn hermite_c1(
        p0: Vec3<S>,
        d0: Vec3<S>,
        p1: Vec3<S>,
        d1: Vec3<S>,
    ) -> Result<SolutionSet<Self>> {
        if d0.clone().norm_sq().is_zero() || d1.clone().norm_sq().is_zero() {
            return Err(Error::ZeroDerivative);
        }
        let dp = p1.clone() - p0.clone();
        let sum = d0.clone() + d1.clone();
        // Rotation taking +x to (d0 + d1)'s direction; identity in the
        // degenerate case d1 = -d0 (gauges then come from the charts
        // directly — the algebra does not need the rotation, it only
        // canonicalises the gauge).
        let q = if sum.clone().norm_sq().is_zero() {
            Quat::one()
        } else {
            rotation_to(sum)
        };
        let rd0 = rotate_inv(q.clone(), d0);
        let rd1 = rotate_inv(q.clone(), d1);
        let rdp = rotate_inv(q.clone(), dp);
        let ra0 = solve_preimage(rd0.clone());
        let ra2 = solve_preimage(rd1.clone());

        let mut set = SolutionSet::new();
        let mut branch = 0u8;
        for s0 in [S::one(), -S::one()] {
            for s2 in [S::one(), -S::one()] {
                let a0 = ra0.clone() * s0.clone();
                let a2 = ra2.clone() * s2;
                // X = a0 i a2* + a2 i a0*
                let x = (a0.clone() * Quat::i() * a2.clone().conj()
                    + a2.clone() * Quat::i() * a0.clone().conj())
                .vec();
                let cvec = rdp.clone() * S::from_i64(120)
                    - (rd0.clone() + rd1.clone()) * S::from_i64(15)
                    + x * S::from_i64(5);
                let r = solve_preimage(cvec);
                let a1 = (a0.clone() + a2.clone()) * S::from_ratio(-3, 4) + r / S::from_i64(4);
                // Rotate the pre-image back: left-multiplication by q
                // rotates the whole curve by q.
                let curve = Self::from_preimage(
                    p0.clone(),
                    [q.clone() * a0, q.clone() * a1, q.clone() * a2],
                )?;
                let energy = bending_energy_spatial(&curve);
                let abs_rotation = curve.absolute_rotation().to_f64();
                set.push(curve.solution(branch, Some(energy), Some(abs_rotation)));
                branch += 1;
            }
        }
        Ok(set)
    }

    /// The branch of [`SpatialPhQuintic::hermite_c1`] chosen by
    /// `policy`.
    pub fn hermite_c1_best(
        p0: Vec3<S>,
        d0: Vec3<S>,
        p1: Vec3<S>,
        d1: Vec3<S>,
        policy: crate::SelectionPolicy,
    ) -> Result<Self> {
        let set = Self::hermite_c1(p0, d0, p1, d1)?;
        set.into_best(policy).ok_or(Error::Numerical {
            what: "spatial Hermite produced no branches",
        })
    }

    /// Reconstruct a spatial PH quintic from Bézier control points,
    /// via the Hermite route (DECISIONS D8): end derivatives from
    /// the end legs, then the branch whose control points match the
    /// input within `tol`. If no branch matches, the error says so —
    /// this function never returns a curve that does not reproduce
    /// its input.
    ///
    /// **The gauge caveat (D8, amended by the build).** The spatial
    /// Hermite problem has a continuous family of solutions: each
    /// end pre-image carries a stabiliser-circle gauge, and every
    /// solver (this crate's, the incumbent's) returns the branches
    /// of one gauge convention. A curve built by
    /// [`SpatialPhQuintic::from_preimage`] from an arbitrary
    /// pre-image generally sits in a different gauge, so its control
    /// points will *not* be reproduced here and the honest answer is
    /// `NotPh`. Curves produced by this crate's own Hermite solver
    /// roundtrip exactly, as the example shows. Recovering an
    /// arbitrary-gauge pre-image from control points is the 0.3
    /// identification problem (the H₁ linear system plus its
    /// consistency conditions), not a conversion.
    ///
    /// # Examples
    ///
    /// ```
    /// use pythagorean_hodograph::{SpatialPhQuintic, SelectionPolicy, Vec3};
    /// let c = SpatialPhQuintic::<f64>::hermite_c1_best(
    ///     Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.2, 1.0, 0.0),
    ///     Vec3::new(1.0, 0.3, 0.2), Vec3::new(0.2, -1.0, 0.3),
    ///     SelectionPolicy::MinBendingJ,
    /// ).unwrap();
    /// let back = SpatialPhQuintic::<f64>::from_control_points(&c.control_points(), 1e-7).unwrap();
    /// for (a, b) in back.control_points().iter().zip(c.control_points().iter()) {
    ///     assert!((a.x - b.x).abs() < 1e-12 && (a.y - b.y).abs() < 1e-12 && (a.z - b.z).abs() < 1e-12);
    /// }
    /// ```
    pub fn from_control_points(ctrl: &[Vec3<S>; 6], tol: S) -> Result<Self> {
        let five = S::from_i64(5);
        let d0 = (ctrl[1].clone() - ctrl[0].clone()) * five.clone();
        let d1 = (ctrl[5].clone() - ctrl[4].clone()) * five;
        let set = Self::hermite_c1(ctrl[0].clone(), d0, ctrl[5].clone(), d1)?;
        for sol in set.iter() {
            let got = sol.curve.control_points();
            let mut ok = true;
            for i in 0..6 {
                if (got[i].clone() - ctrl[i].clone()).norm_sq() > tol.clone() * tol.clone() {
                    ok = false;
                    break;
                }
            }
            if ok {
                return Ok(sol.curve.clone());
            }
        }
        Err(Error::NotPh {
            detail: "no Hermite branch reproduces the control points",
        })
    }
}

impl<S: Real> SpatialPhQuintic<S> {
    /// The same curve with its pre-image right-multiplied by the unit
    /// complex quaternion `q = cos + sin·i` (spec §6.1). The hodograph
    /// is unchanged (`A q i q* A* = A i A*` for `|q| = 1`), and the
    /// Euler–Rodrigues normals rotate by angle 2φ about the tangent:
    /// `e₂ ↦ (c²−s²)e₂ + 2cs·e₃`, `e₃ ↦ −2cs·e₂ + (c²−s²)e₃`.
    ///
    /// Requires `cos² + sin² = 1`: exactly for exact scalars (rational
    /// points on the circle — Pythagorean triples — exist), within
    /// `8·ε` for floats; otherwise [`Error::InvalidInput`].
    pub fn gauge_rotated(&self, cos: S, sin: S) -> Result<Self> {
        let one = S::one();
        let norm = cos.clone() * cos.clone() + sin.clone() * sin.clone();
        let diff = (norm - one).abs();
        if diff > S::epsilon_allowance() {
            return Err(Error::InvalidInput {
                what: "gauge rotation requires cos² + sin² = 1",
            });
        }
        // Right-multiply every pre-image coefficient by q = cos + sin·i.
        // The hodograph (A q i q* A* = A i A*), speed and control
        // points are unchanged; only the ERF normals rotate.
        let q = Quat::new(cos, sin, S::zero(), S::zero());
        let preimage = self.preimage.map(|a| a * q.clone());
        Ok(SpatialPhQuintic {
            preimage,
            hod: self.hod.clone(),
            sigma: self.sigma.clone(),
            ctrl: self.ctrl.clone(),
        })
    }
}

/// 8-point Gauss–Legendre rule on one panel `[a, b]`.
fn gauss8_panel(f: &dyn Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const X: [f64; 4] = [
        0.1834346424956498,
        0.525_532_409_916_329,
        0.7966664774136267,
        0.9602898564975363,
    ];
    const W: [f64; 4] = [
        0.362_683_783_378_362,
        0.3137066458778873,
        0.2223810344533745,
        0.1012285362903763,
    ];
    let m = 0.5 * (a + b);
    let h = 0.5 * (b - a);
    let mut acc = 0.0_f64;
    for i in 0..4 {
        let dx = h * X[i];
        acc += W[i] * (f(m - dx) + f(m + dx));
    }
    acc * h
}

/// Composite Gauss–Legendre quadrature over [0, 1], doubling the number
/// of panels until two successive composites agree to 1e-12 relative.
fn composite_gauss_legendre(f: &dyn Fn(f64) -> f64) -> f64 {
    let mut panels = 16usize;
    let mut prev = 0.0_f64;
    let mut have_prev = false;
    loop {
        let mut acc = 0.0_f64;
        for i in 0..panels {
            let a = i as f64 / panels as f64;
            let b = (i + 1) as f64 / panels as f64;
            acc += gauss8_panel(f, a, b);
        }
        if have_prev && (acc - prev).abs() <= 1e-12 * (1.0 + acc.abs()) {
            return acc;
        }
        prev = acc;
        have_prev = true;
        if panels >= 4096 {
            return acc;
        }
        panels *= 2;
    }
}

impl<S: Float> SpatialPhQuintic<S> {
    /// The absolute rotation index `R_abs = (1/2π) ∫₀¹ |r′×r″|/σ² dξ`
    /// (total tangent turning, in turns), by composite Gauss–Legendre
    /// quadrature with relative accuracy 1e-10 on smooth integrands
    /// (spec §3.3).
    pub fn absolute_rotation(&self) -> S {
        let f = |t: f64| -> f64 {
            let tt = S::from_f64(t);
            let d1 = self.deriv(tt.clone());
            let d2 = self.deriv2(tt.clone());
            let num = d1.cross(d2).norm_sq().sqrt().to_f64();
            let sig = self.speed(tt).to_f64();
            num / (sig * sig)
        };
        let total = composite_gauss_legendre(&f);
        S::from_f64(total / core::f64::consts::TAU)
    }
}

impl<S: Real> PhCurve for SpatialPhQuintic<S> {
    type S = S;
    type Point = Vec3<S>;
    fn point(&self, t: S) -> Vec3<S> {
        self.ctrl.eval(t)
    }
    fn deriv(&self, t: S) -> Vec3<S> {
        self.hod.eval(t)
    }
    fn deriv2(&self, t: S) -> Vec3<S> {
        self.hod.derivative().eval(t)
    }
    fn deriv3(&self, t: S) -> Vec3<S> {
        self.hod.derivative().derivative().eval(t)
    }
    fn speed_poly(&self) -> &Bern<S, 9> {
        &self.sigma
    }
}
