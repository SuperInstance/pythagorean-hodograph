//! The exact backend (feature `exact`): PH *verification* over ℚ.
//!
//! The centre of the crate's exactness claim. Given Bézier control
//! points with rational coordinates, [`verify_ph_planar`] /
//! [`verify_ph_spatial`] decide — not estimate — whether the curve
//! is Pythagorean-hodograph: they form `p = ‖r′‖² ∈ ℚ[t]` and test
//! whether `p` is the square of a polynomial, by Yun's squarefree
//! decomposition. If it is, the verdict carries σ itself, so a
//! caller can re-check `σ² = p` without trusting this code (the
//! independently-recomputed-certificate pattern, DECISIONS D3).
//!
//! Also here: exact square roots in ℚ(i) (for planar pre-image
//! reconstruction over ℚ), exact control-point reconstruction for
//! the planar families, and exact arc-length bracket certification
//! — the exact backend's half of arc-length inversion (DECISIONS D1).

use alloc::vec::Vec;

use crate::curve::PhCurve;
use crate::error::{Error, Result};
use crate::geom::{Cx, Vec2, Vec3};
use crate::planar::{PlanarPhCubic, PlanarPhQuintic};
use crate::rational::Rational;
use crate::scalar::Field;

/// A polynomial over `Rational` in the **power basis**
/// (`coeffs[k]` multiplies `t^k`), trailing zeros trimmed. The zero
/// polynomial has no coefficients.
#[derive(Clone, Debug, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct RatPoly {
    coeffs: Vec<Rational>,
}

impl RatPoly {
    /// Build from power-basis coefficients (trailing zeros trimmed).
    pub fn new(mut coeffs: Vec<Rational>) -> Self {
        while coeffs.last().map(|c| c.is_zero()) == Some(true) {
            coeffs.pop();
        }
        RatPoly { coeffs }
    }

    /// The zero polynomial.
    pub fn zero() -> Self {
        RatPoly { coeffs: Vec::new() }
    }

    /// A constant polynomial.
    pub fn constant(c: Rational) -> Self {
        if c.is_zero() {
            Self::zero()
        } else {
            RatPoly {
                coeffs: alloc::vec![c],
            }
        }
    }

    /// True iff this is the zero polynomial.
    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    /// Degree, or `None` for the zero polynomial.
    pub fn degree(&self) -> Option<usize> {
        if self.coeffs.is_empty() {
            None
        } else {
            Some(self.coeffs.len() - 1)
        }
    }

    /// Power-basis coefficients.
    pub fn coeffs(&self) -> &[Rational] {
        &self.coeffs
    }

    /// Leading coefficient. Panics on the zero polynomial.
    pub fn leading(&self) -> Rational {
        self.coeffs
            .last()
            .expect("zero polynomial has no leading coefficient")
            .clone()
    }

    /// This polynomial scaled to leading coefficient 1.
    pub fn monic(&self) -> Self {
        if self.is_zero() {
            return self.clone();
        }
        let lc = self.leading();
        RatPoly::new(self.coeffs.iter().map(|c| c.clone() / lc.clone()).collect())
    }

    /// Evaluate at a rational point (Horner).
    pub fn eval(&self, t: &Rational) -> Rational {
        let mut acc = Rational::zero();
        for c in self.coeffs.iter().rev() {
            acc = acc * t.clone() + c.clone();
        }
        acc
    }

    /// Formal derivative.
    pub fn derivative(&self) -> Self {
        if self.coeffs.len() <= 1 {
            return Self::zero();
        }
        RatPoly::new(
            self.coeffs[1..]
                .iter()
                .enumerate()
                .map(|(i, c)| c.clone() * Rational::from_i64((i + 1) as i64))
                .collect(),
        )
    }

    /// Largest coefficient bit-length (the exact-budget measure).
    pub fn max_coeff_bits(&self) -> u64 {
        self.coeffs
            .iter()
            .map(|c| c.coefficient_bits())
            .max()
            .unwrap_or(0)
    }

    /// Division with remainder: `(quotient, remainder)` with
    /// `self = q·d + r`, `deg r < deg d`. Panics if `d` is zero.
    pub fn divmod(&self, d: &RatPoly) -> (RatPoly, RatPoly) {
        assert!(!d.is_zero(), "polynomial division by zero");
        if self.degree().unwrap_or(0) < d.degree().unwrap_or(0) || self.is_zero() {
            return (RatPoly::zero(), self.clone());
        }
        let dd = d.degree().unwrap();
        let dlc = d.leading();
        let mut rem = self.coeffs.clone();
        let mut quo = alloc::vec![Rational::zero(); self.degree().unwrap() - dd + 1];
        while rem.len() > dd {
            let k = rem.len() - 1 - dd;
            let factor = rem.last().unwrap().clone() / dlc.clone();
            quo[k] = factor.clone();
            for (j, dc) in d.coeffs.iter().enumerate() {
                let idx = k + j;
                rem[idx] = rem[idx].clone() - factor.clone() * dc.clone();
            }
            while rem.last().map(|c| c.is_zero()) == Some(true) {
                rem.pop();
            }
        }
        while rem.len() > dd && rem.last().map(|c| c.is_zero()) == Some(true) {
            rem.pop();
        }
        (RatPoly::new(quo), RatPoly::new(rem))
    }

    /// Polynomial gcd, monic (Euclid's algorithm over ℚ\[t\]).
    pub fn gcd(&self, other: &RatPoly) -> RatPoly {
        if self.is_zero() {
            return other.monic();
        }
        if other.is_zero() {
            return self.monic();
        }
        let (mut a, mut b) = (self.clone(), other.clone());
        while !b.is_zero() {
            let (_, r) = a.divmod(&b);
            a = b;
            b = r;
        }
        a.monic()
    }
}

impl core::ops::Add for RatPoly {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        let n = self.coeffs.len().max(o.coeffs.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let a = self.coeffs.get(i).cloned().unwrap_or_else(Rational::zero);
            let b = o.coeffs.get(i).cloned().unwrap_or_else(Rational::zero);
            out.push(a + b);
        }
        RatPoly::new(out)
    }
}

impl core::ops::Sub for RatPoly {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        let n = self.coeffs.len().max(o.coeffs.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let a = self.coeffs.get(i).cloned().unwrap_or_else(Rational::zero);
            let b = o.coeffs.get(i).cloned().unwrap_or_else(Rational::zero);
            out.push(a - b);
        }
        RatPoly::new(out)
    }
}

impl core::ops::Mul for RatPoly {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        if self.is_zero() || o.is_zero() {
            return RatPoly::zero();
        }
        let mut out = alloc::vec![Rational::zero(); self.coeffs.len() + o.coeffs.len() - 1];
        for (i, a) in self.coeffs.iter().enumerate() {
            for (j, b) in o.coeffs.iter().enumerate() {
                out[i + j] = out[i + j].clone() + a.clone() * b.clone();
            }
        }
        RatPoly::new(out)
    }
}

/// Yun's squarefree decomposition: returns `(a_1, a_2, …)` with
/// `f = Π a_i^i` (for monic `f`), each `a_i` squarefree and the
/// `a_i` pairwise coprime. Characteristic 0 — no inseparability
/// cases. Internal; the public face is [`poly_sqrt`].
fn yun_squarefree(f: &RatPoly) -> Vec<RatPoly> {
    debug_assert!(!f.is_zero());
    let df = f.derivative();
    let a0 = f.gcd(&df);
    let mut b = f.divmod(&a0).0;
    let c = df.divmod(&a0).0;
    let mut d = c - b.derivative();
    let mut out = Vec::new();
    while b.degree().unwrap_or(0) > 0 {
        let a = b.gcd(&d);
        out.push(a.clone());
        b = b.divmod(&a).0;
        d = d.divmod(&a).0 - b.derivative();
    }
    out
}

/// Limits on exact computation (spec §7.4). Exceeding one is
/// [`Error::BudgetExceeded`] — never a verdict.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ExactBudget {
    /// Largest coefficient bit length (numerator or denominator) of
    /// `‖r′‖²` in the power basis that verification will process.
    pub max_coeff_bits: u64,
}

impl Default for ExactBudget {
    /// `max_coeff_bits = 8192` (0.1's constant, now an error instead of
    /// a false `NotPh`).
    fn default() -> Self {
        ExactBudget {
            max_coeff_bits: 8192,
        }
    }
}

/// Decide whether `p` is the square of a polynomial over ℚ, and if so
/// return a square root (Yun's squarefree test; leading coefficient a
/// square in ℚ). Budget exceeded is an error, not `None` (0.1 returned
/// `None`, i.e. "not a square", for large inputs — a false verdict).
pub fn poly_sqrt(p: &RatPoly, budget: ExactBudget) -> Result<Option<RatPoly>> {
    if p.max_coeff_bits() > budget.max_coeff_bits {
        return Err(Error::BudgetExceeded {
            what: "polynomial coefficients exceed max_coeff_bits",
        });
    }
    if p.is_zero() {
        return Ok(Some(RatPoly::zero()));
    }
    let deg = p.degree().unwrap();
    if deg % 2 != 0 {
        return Ok(None);
    }
    let lc = p.leading();
    let Some(root_lc) = lc.sqrt_exact() else {
        return Ok(None);
    };
    let m = p.monic();
    let factors = yun_squarefree(&m);
    let mut root = RatPoly::constant(Rational::one());
    for (i, a) in factors.iter().enumerate() {
        let mult = i + 1;
        if a.degree().unwrap_or(0) == 0 {
            continue;
        }
        if mult % 2 == 1 {
            return Ok(None);
        }
        for _ in 0..(mult / 2) {
            root = root * a.clone();
        }
    }
    root = root * RatPoly::constant(root_lc);
    if root.clone() * root.clone() != *p {
        return Ok(None);
    }
    Ok(Some(root))
}

/// Decide whether `p` is the square of a **real** polynomial, and if so
/// return `(scale, s)` with `p = scale·s²`, `scale > 0` rational and
/// `s ∈ ℚ[t]` (spec §7.4). A rational polynomial is a real square iff
/// its leading coefficient is positive and its monic part is a square
/// in ℚ\[t\] (the monic square root of a monic rational polynomial has
/// rational coefficients). Normalisation: if `lc(p)` is a square `q²`
/// in ℚ then `scale = 1` and `s = q·m` with `m` the monic root; else
/// `scale = lc(p)` and `s = m` (monic). The zero polynomial returns
/// `Some((1, 0))`.
pub fn poly_sqrt_real(p: &RatPoly, budget: ExactBudget) -> Result<Option<(Rational, RatPoly)>> {
    if p.max_coeff_bits() > budget.max_coeff_bits {
        return Err(Error::BudgetExceeded {
            what: "polynomial coefficients exceed max_coeff_bits",
        });
    }
    if p.is_zero() {
        return Ok(Some((Rational::one(), RatPoly::zero())));
    }
    let lc = p.leading();
    if lc < Rational::zero() {
        return Ok(None);
    }
    if lc.sqrt_exact().is_some() {
        // Leading coefficient is a rational square: scale 1.
        return Ok(poly_sqrt(p, budget)?.map(|s| (Rational::one(), s)));
    }
    // Otherwise scale = lc and the monic part must be a rational square.
    let m = p.monic();
    Ok(poly_sqrt(&m, budget)?.map(|s| (lc, s)))
}

/// The verdict of a PH verification (0.2, spec §7.4).
///
/// PH means `‖r′(t)‖² = σ(t)²` for a **real** polynomial σ. For
/// rational control points that is equivalent to
/// `‖r′‖² = scale · sigma²` with `scale ∈ ℚ, scale > 0` and
/// `sigma ∈ ℚ[t]`; the true speed polynomial is `√scale · sigma` (up
/// to sign). 0.1 demanded `scale` be a square in ℚ and so returned
/// `NotPh` for PH curves such as the segment (0,0)→(1,1).
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum PhVerdict {
    /// The curve is PH: `‖r′‖² = scale · sigma²` exactly, normalised
    /// as in [`poly_sqrt_real`]. The certificate is checkable without
    /// trusting this crate: recompute `‖r′‖²` and compare.
    Ph {
        /// Positive rational factor; `1` iff the curve has a rational
        /// speed polynomial (and hence rational arc length).
        scale: Rational,
        /// `sigma ∈ ℚ[t]`, power basis.
        sigma: RatPoly,
    },
    /// The curve is not PH: `‖r′‖²` is not the square of a real
    /// polynomial.
    NotPh,
}

impl PhVerdict {
    /// True iff PH with `scale == 1`: σ itself is rational, so arc
    /// length is rational at rational parameters.
    ///
    /// This is a statement about the *speed*, not about the
    /// pre-image: a curve can have a rational speed and still have
    /// no pre-image in ℚ(i)\[ξ\] — the hodograph may be `c·w²` with
    /// `c` a rational that is not a square in ℚ(i) (see
    /// [`has_rational_preimage`]). Use this predicate for "the arc
    /// length is exact" and `has_rational_preimage` for "the curve
    /// can be reconstructed from its control points exactly".
    pub fn rational_speed(&self) -> bool {
        match self {
            PhVerdict::Ph { scale, .. } => *scale == Rational::one(),
            PhVerdict::NotPh => false,
        }
    }
}

/// Convert Bernstein coefficients (degree n) to a power-basis
/// polynomial over ℚ.
fn bernstein_to_power(coeffs: &[Rational]) -> RatPoly {
    let n = coeffs.len() - 1;
    let mut out = alloc::vec![Rational::zero(); n + 1];
    for (i, b) in coeffs.iter().enumerate() {
        for j in 0..=(n - i) {
            let k = i + j;
            // B_i^n(t) contributes C(n,i) C(n-i,j) (-1)^j t^{i+j}
            let mut term = b.clone()
                * Rational::from_i64(crate::bern::binom(n, i))
                * Rational::from_i64(crate::bern::binom(n - i, j));
            if j % 2 == 1 {
                term = -term;
            }
            out[k] = out[k].clone() + term;
        }
    }
    RatPoly::new(out)
}

/// Shared verification core: `components` are the hodograph's
/// Bernstein coefficients, one vector per spatial component.
fn verify_ph_core(components: &[Vec<Rational>], budget: ExactBudget) -> Result<PhVerdict> {
    let mut p = RatPoly::zero();
    for comp in components {
        let poly = bernstein_to_power(comp);
        p = p + poly.clone() * poly;
    }
    if p.is_zero() {
        return Err(Error::ZeroPreimage);
    }
    match poly_sqrt_real(&p, budget)? {
        Some((scale, sigma)) => Ok(PhVerdict::Ph { scale, sigma }),
        None => Ok(PhVerdict::NotPh),
    }
}

/// Hodograph Bernstein coefficients (per component) from control
/// points given component-wise.
fn hodograph_components<const D: usize>(ctrl: &[[Rational; D]]) -> Vec<Vec<Rational>> {
    let n = ctrl.len() - 1;
    let nf = Rational::from_i64(n as i64);
    let mut comps: Vec<Vec<Rational>> = (0..D).map(|_| Vec::with_capacity(n)).collect();
    for i in 0..n {
        for (d, comp) in comps.iter_mut().enumerate() {
            comp.push((ctrl[i + 1][d].clone() - ctrl[i][d].clone()) * nf.clone());
        }
    }
    comps
}

/// Verify a planar Bézier curve (degree 3 or 5, control points over
/// ℚ) is Pythagorean-hodograph.
///
/// # Examples
///
/// ```
/// use pythagorean_hodograph::{PlanarPhQuintic, Cx, Vec2};
/// use pythagorean_hodograph::exact::{verify_ph_planar, PhVerdict};
/// use pythagorean_hodograph::Field;
/// use pythagorean_hodograph::Rational;
/// let r = |n: i64, d: i64| Rational::from_ratio(n, d);
/// let w = [Cx::new(r(1, 1), r(0, 1)), Cx::new(r(0, 1), r(1, 1)), Cx::new(r(-1, 1), r(0, 1))];
/// let c = PlanarPhQuintic::<Rational>::from_preimage(Vec2::new(r(0, 1), r(0, 1)), w).unwrap();
/// match verify_ph_planar(&c.control_points()).unwrap() {
///     PhVerdict::Ph { sigma, .. } => {
///         // σ Bernstein coeffs for this data are [1, 0, 1/3, 0, 1] (battery B1).
///         assert_eq!(sigma.coeffs().len(), 5);
///     }
///     _ => panic!("constructed PH curve must verify"),
/// }
/// ```
pub fn verify_ph_planar(ctrl: &[Vec2<Rational>]) -> Result<PhVerdict> {
    if ctrl.len() != 4 && ctrl.len() != 6 {
        return Err(Error::Unsupported {
            what: "verify_ph_planar takes cubic or quintic control points",
        });
    }
    verify_ph_planar_with(ctrl, ExactBudget::default())
}

/// [`verify_ph_planar`] with an explicit budget.
pub fn verify_ph_planar_with(ctrl: &[Vec2<Rational>], budget: ExactBudget) -> Result<PhVerdict> {
    if ctrl.len() != 4 && ctrl.len() != 6 {
        return Err(Error::Unsupported {
            what: "verify_ph_planar takes cubic or quintic control points",
        });
    }
    let pts: Vec<[Rational; 2]> = ctrl.iter().map(|p| [p.x.clone(), p.y.clone()]).collect();
    verify_ph_core(&hodograph_components(&pts), budget)
}

/// Verify a spatial Bézier curve (degree 3 or 5, control points
/// over ℚ) is Pythagorean-hodograph. The verdict certifies PH-ness;
/// spatial pre-image *reconstruction* is the 0.3 release's subject.
pub fn verify_ph_spatial(ctrl: &[Vec3<Rational>]) -> Result<PhVerdict> {
    if ctrl.len() != 4 && ctrl.len() != 6 {
        return Err(Error::Unsupported {
            what: "verify_ph_spatial takes cubic or quintic control points",
        });
    }
    verify_ph_spatial_with(ctrl, ExactBudget::default())
}

/// [`verify_ph_spatial`] with an explicit budget.
pub fn verify_ph_spatial_with(ctrl: &[Vec3<Rational>], budget: ExactBudget) -> Result<PhVerdict> {
    if ctrl.len() != 4 && ctrl.len() != 6 {
        return Err(Error::Unsupported {
            what: "verify_ph_spatial takes cubic or quintic control points",
        });
    }
    let pts: Vec<[Rational; 3]> = ctrl
        .iter()
        .map(|p| [p.x.clone(), p.y.clone(), p.z.clone()])
        .collect();
    verify_ph_core(&hodograph_components(&pts), budget)
}

/// Exact square root in ℚ(i): returns `u + iv` with `(u+iv)² = z`,
/// when it exists. The planar reconstruction primitive.
pub fn cx_sqrt_exact(z: Cx<Rational>) -> Option<Cx<Rational>> {
    let r = z.clone().norm_sq().sqrt_exact()?; // |z|, a non-negative rational
    let two = Rational::from_i64(2);
    let u2 = (r.clone() + z.re.clone()) / two.clone();
    let v2 = (r - z.re.clone()) / two;
    let u = u2.sqrt_exact()?;
    let v = v2.sqrt_exact()?;
    // (u+iv)^2 = (u^2 - v^2) + 2uv i; |2uv| = |im| is automatic.
    let zero = Rational::zero();
    let v = if z.im < zero { -v } else { v };
    Some(Cx::new(u, v))
}

/// True iff `z` has an exact square root in ℚ(i) — i.e. whether
/// [`cx_sqrt_exact`] would succeed for it.
///
/// This is the *pre-image* half of the exact backend: a planar
/// pre-image lives in ℚ(i)\[ξ\], so its leading coefficient is a
/// square root in ℚ(i). The *speed* half is [`PhVerdict::rational_speed`]:
/// the two are not the same question, and a curve can pass one and
/// fail the other.
pub fn cx_sqrt_exists_exact(z: Cx<Rational>) -> bool {
    cx_sqrt_exact(z).is_some()
}

/// Certify an arc-length inversion bracket exactly: true iff
/// `arc_length(lo) ≤ s ≤ arc_length(hi)` over ℚ. This is the exact
/// backend's half of inversion (DECISIONS D1): the float solver
/// proposes, the exact path disposes.
///
/// # Examples
///
/// ```
/// use pythagorean_hodograph::{PlanarPhQuintic, Cx, Vec2, PhCurve};
/// use pythagorean_hodograph::exact::certify_arclength_bracket;
/// use pythagorean_hodograph::Field;
/// use pythagorean_hodograph::Rational;
/// let r = |n: i64, d: i64| Rational::from_ratio(n, d);
/// let w = [Cx::new(r(1, 1), r(0, 1)), Cx::new(r(0, 1), r(1, 1)), Cx::new(r(-1, 1), r(0, 1))];
/// let c = PlanarPhQuintic::<Rational>::from_preimage(Vec2::new(r(0, 1), r(0, 1)), w).unwrap();
/// // Total length is exactly 7/15 (battery B1); t = 1/2 has
/// // s = arc_length(1/2); bracket it.
/// let s = c.arc_length(r(1, 2));
/// assert!(certify_arclength_bracket(&c, &s, &r(1, 3), &r(2, 3)));
/// assert!(!certify_arclength_bracket(&c, &s, &r(3, 5), &r(2, 3)));
/// ```
pub fn certify_arclength_bracket<C>(curve: &C, s: &Rational, lo: &Rational, hi: &Rational) -> bool
where
    C: PhCurve<S = Rational>,
{
    curve.arc_length(lo.clone()) <= *s && *s <= curve.arc_length(hi.clone())
}

// The planar exact reconstruction impls live here because they need
// cx_sqrt_exact; they are inherent impls on the planar types.

impl PlanarPhQuintic<Rational> {
    /// Reconstruct a planar PH quintic from rational Bézier control
    /// points, exactly. Succeeds iff the hodograph factors as `w²`
    /// in ℚ(i)\[ξ\] — decided exactly, no tolerance.
    ///
    /// Errors (0.2, spec §7.5): [`Error::NotPh`] iff
    /// [`verify_ph_planar`] says `NotPh`; [`Error::NoPreimage`]
    /// when the curve is PH but no pre-image exists in ℚ(i)\[ξ\]
    /// (e.g. `scale` not a square, or a non-primitive PH quintic
    /// `r′ = h·w²` with `h` a non-constant real factor).
    ///
    /// The `NoPreimage` condition, precisely: the reconstruction
    /// needs the *hodograph* to be the square of a polynomial with
    /// coefficients in ℚ(i), so its leading Bernstein coefficient
    /// `h₀` (and `h₄`) must have an exact square root in ℚ(i) —
    /// [`cx_sqrt_exists_exact`] decides that. A curve whose
    /// hodograph is `c·w²` with `c` a rational that is not a
    /// square in ℚ(i) — the half-scaled cubic of
    /// [`has_rational_preimage`], where `h₀ = 1/2` — is therefore
    /// PH, with a rational speed (`scale = 1`), and still has no
    /// pre-image. `NoPreimage` here is an *API* boundary, not a
    /// verdict on the curve: its arc length and its planar offset
    /// are rational all the same (the offset `r + d·perp(r′)/σ` is
    /// invariant under a uniform scaling of `r`, since `r′` and
    /// `σ` scale alike). What is missing is only the *route* from
    /// control points to the reconstructed curve.
    pub fn from_control_points_exact(ctrl: &[Vec2<Rational>; 6]) -> Result<Self> {
        // Spec §7.5: decide PH-ness first; NotPh is distinct from a PH
        // curve that merely has no pre-image in ℚ(i)[ξ] (NoPreimage).
        match verify_ph_planar(&ctrl[..])? {
            PhVerdict::NotPh => {
                return Err(Error::NotPh {
                    detail: "control points are not a PH curve",
                })
            }
            PhVerdict::Ph { .. } => {}
        }
        let five = Rational::from_i64(5);
        let mut h: [Cx<Rational>; 5] = core::array::from_fn(|_| Cx::zero());
        for i in 0..5 {
            let d = (ctrl[i + 1].clone() - ctrl[i].clone()) * five.clone();
            h[i] = Cx::new(d.x, d.y);
        }
        let w0 = cx_sqrt_exact(h[0].clone()).ok_or(Error::NoPreimage)?;
        let w2p = cx_sqrt_exact(h[4].clone()).ok_or(Error::NoPreimage)?;
        for w2sign in [Rational::one(), -Rational::one()] {
            let w2 = w2p.clone() * w2sign;
            let w1 = if !w0.clone().norm_sq().is_zero() {
                h[1].clone() / w0.clone()
            } else if !w2.clone().norm_sq().is_zero() {
                h[3].clone() / w2.clone()
            } else {
                cx_sqrt_exact(h[2].clone() * Rational::from_ratio(3, 2)).ok_or(Error::NoPreimage)?
            };
            if hodograph_matches_exact(&[w0.clone(), w1.clone(), w2.clone()], &h) {
                return Self::from_preimage(ctrl[0].clone(), [w0, w1, w2]);
            }
        }
        Err(Error::NoPreimage)
    }
}

impl PlanarPhCubic<Rational> {
    /// Reconstruct a planar PH cubic from rational control points,
    /// exactly (the cubic analogue of
    /// [`PlanarPhQuintic::from_control_points_exact`]).
    ///
    /// The [`Error::NoPreimage`] condition is the same as for the
    /// quintic: the leading hodograph coefficient `h₀` must be an
    /// exact square in ℚ(i) ([`cx_sqrt_exists_exact`]). A uniform
    /// scaling of the control points by `1/2` keeps the curve PH
    /// with a rational speed but moves `h₀` to `1/2`, which is not
    /// a square in ℚ(i) — the curve is then rejected with
    /// `NoPreimage` although its arc length and its planar offset
    /// are rational. [`has_rational_preimage`] answers that question
    /// without constructing anything.
    pub fn from_control_points_exact(ctrl: &[Vec2<Rational>; 4]) -> Result<Self> {
        match verify_ph_planar(&ctrl[..])? {
            PhVerdict::NotPh => {
                return Err(Error::NotPh {
                    detail: "control points are not a PH curve",
                })
            }
            PhVerdict::Ph { .. } => {}
        }
        let three = Rational::from_i64(3);
        let mut h: [Cx<Rational>; 3] = core::array::from_fn(|_| Cx::zero());
        for i in 0..3 {
            let d = (ctrl[i + 1].clone() - ctrl[i].clone()) * three.clone();
            h[i] = Cx::new(d.x, d.y);
        }
        let w0 = cx_sqrt_exact(h[0].clone()).ok_or(Error::NoPreimage)?;
        let w1p = cx_sqrt_exact(h[2].clone()).ok_or(Error::NoPreimage)?;
        for w1sign in [Rational::one(), -Rational::one()] {
            let w1 = w1p.clone() * w1sign;
            if w0.clone() * w1.clone() == h[1] {
                return Self::from_preimage(ctrl[0].clone(), [w0.clone(), w1]);
            }
        }
        Err(Error::NoPreimage)
    }
}

/// Whether the planar PH curve with these control points admits a
/// pre-image in ℚ(i)\[ξ\] — i.e. whether the exact reconstruction
/// (`from_control_points_exact`) can succeed.
///
/// # The distinction this makes explicit
///
/// [`PhVerdict::rational_speed`] asks whether the *speed* `σ` is
/// rational; this asks whether the *hodograph* is the square of a
/// polynomial with coefficients in ℚ(i). The two come apart: take
/// the cubic PH curve with control points `(0,0), (1/3,0),
/// (1/3,1/3), (0,1/3)` (pre-image `w = [1, i]`, arc length
/// `2/3`) and scale every control point by `1/2`. The scaled
/// curve is still PH with a rational speed (`scale = 1`, speed
/// `σ/2`), but its leading hodograph coefficient is `h₀ = 1/2`,
/// and `1/2` is not a square in ℚ(i) (`√2 ∉ ℚ(i)`), so no
/// pre-image exists and the reconstruction returns
/// [`Error::NoPreimage`]. The mathematics is fine — the scaled
/// curve's arc length is rational and its planar offset is rational
/// too, since the offset `r + d·perp(r′)/σ` is invariant under a
/// uniform scaling of `r` (both `r′` and `σ` scale by the same
/// factor). What 0.2.1 adds is the *predicate*, so a caller can ask
/// the question before it runs into the refusal.
///
/// # Errors
///
/// [`Error::Unsupported`] if `ctrl` is neither a cubic (4 points)
/// nor a quintic (6 points); [`Error::ZeroPreimage`] if the curve
/// is degenerate (zero hodograph), as in [`verify_ph_planar`].
pub fn has_rational_preimage(ctrl: &[Vec2<Rational>]) -> Result<bool> {
    if ctrl.len() != 4 && ctrl.len() != 6 {
        return Err(Error::Unsupported {
            what: "has_rational_preimage takes cubic or quintic control points",
        });
    }
    // Decide PH-ness first, as the reconstruction does: a curve that
    // is not PH has no pre-image by definition.
    match verify_ph_planar(ctrl)? {
        PhVerdict::NotPh => return Ok(false),
        PhVerdict::Ph { .. } => {}
    }
    Ok(if ctrl.len() == 4 {
        cubic_preimage_exists(ctrl)
    } else {
        quintic_preimage_exists(ctrl)
    })
}

/// The cubic's pre-image question: `h₀ = w₀²`, `h₁ = w₀w₁`,
/// `h₂ = w₁²` with `w₀, w₁ ∈ ℚ(i)`.
fn cubic_preimage_exists(ctrl: &[Vec2<Rational>]) -> bool {
    let three = Rational::from_i64(3);
    let mut h: [Cx<Rational>; 3] = core::array::from_fn(|_| Cx::zero());
    for i in 0..3 {
        let d = (ctrl[i + 1].clone() - ctrl[i].clone()) * three.clone();
        h[i] = Cx::new(d.x, d.y);
    }
    let Some(w0) = cx_sqrt_exact(h[0].clone()) else {
        return false;
    };
    let Some(w1p) = cx_sqrt_exact(h[2].clone()) else {
        return false;
    };
    for w1sign in [Rational::one(), -Rational::one()] {
        let w1 = w1p.clone() * w1sign;
        if w0.clone() * w1.clone() == h[1] {
            return true;
        }
    }
    false
}

/// The quintic's pre-image question: the same factorisation the
/// reconstruction attempts, with its two sign branches.
fn quintic_preimage_exists(ctrl: &[Vec2<Rational>]) -> bool {
    let five = Rational::from_i64(5);
    let mut h: [Cx<Rational>; 5] = core::array::from_fn(|_| Cx::zero());
    for i in 0..5 {
        let d = (ctrl[i + 1].clone() - ctrl[i].clone()) * five.clone();
        h[i] = Cx::new(d.x, d.y);
    }
    let Some(w0) = cx_sqrt_exact(h[0].clone()) else {
        return false;
    };
    let Some(w2p) = cx_sqrt_exact(h[4].clone()) else {
        return false;
    };
    for w2sign in [Rational::one(), -Rational::one()] {
        let w2 = w2p.clone() * w2sign;
        let w1 = if !w0.clone().norm_sq().is_zero() {
            h[1].clone() / w0.clone()
        } else if !w2.clone().norm_sq().is_zero() {
            h[3].clone() / w2.clone()
        } else {
            match cx_sqrt_exact(h[2].clone() * Rational::from_ratio(3, 2)) {
                Some(w1) => w1,
                None => return false,
            }
        };
        if hodograph_matches_exact(&[w0.clone(), w1.clone(), w2.clone()], &h) {
            return true;
        }
    }
    false
}

/// Exact check of the quintic hodograph factorisation over ℚ(i).
fn hodograph_matches_exact(w: &[Cx<Rational>; 3], h: &[Cx<Rational>; 5]) -> bool {
    let binom2 = [1i64, 2, 1];
    let binom4 = [1i64, 4, 6, 4, 1];
    for k in 0..5 {
        let mut acc = Cx::zero();
        for i in 0..3 {
            for j in 0..3 {
                if i + j == k {
                    let weight =
                        Rational::from_i64(binom2[i] * binom2[j]) / Rational::from_i64(binom4[k]);
                    acc = acc + w[i].clone() * w[j].clone() * weight;
                }
            }
        }
        if acc != h[k] {
            return false;
        }
    }
    true
}
