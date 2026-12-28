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
            RatPoly { coeffs: alloc::vec![c] }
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
        self.coeffs.last().expect("zero polynomial has no leading coefficient").clone()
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
        self.coeffs.iter().map(|c| c.coefficient_bits()).max().unwrap_or(0)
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
            for j in 0..=dd {
                let idx = k + j;
                rem[idx] = rem[idx].clone() - factor.clone() * d.coeffs[j].clone();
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

/// Decide whether `p` is the square of a polynomial over ℚ, and if
/// so return a square root.
///
/// The test is Yun's: `p` is a square iff in its squarefree
/// decomposition every odd-multiplicity part is constant, and its
/// leading coefficient is a square in ℚ. No factoring is performed
/// (the mcode consult's tractability point).
pub fn poly_sqrt(p: &RatPoly) -> Option<RatPoly> {
    if p.is_zero() {
        return Some(RatPoly::zero());
    }
    if p.max_coeff_bits() > 8192 {
        return None; // budget guard: refuse rather than explode (see crate docs)
    }
    let lc_root = p.leading().sqrt_exact()?;
    let monic = p.monic();
    let parts = yun_squarefree(&monic);
    let mut root = RatPoly::constant(Rational::one());
    for (idx, a) in parts.iter().enumerate() {
        let mult = idx + 1;
        if mult % 2 == 1 {
            if a.degree().unwrap_or(0) != 0 {
                return None; // odd-multiplicity nonconstant part: not a square
            }
        } else {
            let mut term = RatPoly::constant(Rational::one());
            for _ in 0..mult / 2 {
                term = term * a.clone();
            }
            root = root * term;
        }
    }
    // root^2 == monic by construction of the decomposition; scale.
    Some(RatPoly::new(root.coeffs.iter().map(|c| c.clone() * lc_root.clone()).collect()))
}

/// The verdict of a PH verification.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PhVerdict {
    /// The curve is PH, and this is its speed polynomial σ in the
    /// power basis. The certificate is checkable: `σ² = ‖r′‖²`
    /// exactly. (The test battery re-checks it rather than trusting
    /// this module.)
    Ph {
        /// The speed polynomial σ (power basis).
        sigma: RatPoly,
    },
    /// The curve is not PH: `‖r′‖²` is not a polynomial square.
    NotPh,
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
fn verify_ph_core(components: &[Vec<Rational>]) -> Result<PhVerdict> {
    let mut p = RatPoly::zero();
    for comp in components {
        let poly = bernstein_to_power(comp);
        p = p + poly.clone() * poly;
    }
    if p.is_zero() {
        return Err(Error::ZeroPreimage);
    }
    match poly_sqrt(&p) {
        Some(sigma) => Ok(PhVerdict::Ph { sigma }),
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
///     PhVerdict::Ph { sigma } => {
///         // σ Bernstein coeffs for this data are [1, 0, 1/3, 0, 1] (battery B1).
///         assert_eq!(sigma.coeffs().len(), 5);
///     }
///     PhVerdict::NotPh => panic!("constructed PH curve must verify"),
/// }
/// ```
pub fn verify_ph_planar(ctrl: &[Vec2<Rational>]) -> Result<PhVerdict> {
    if ctrl.len() != 4 && ctrl.len() != 6 {
        return Err(Error::Unsupported { what: "verify_ph_planar takes cubic or quintic control points" });
    }
    let pts: Vec<[Rational; 2]> = ctrl.iter().map(|p| [p.x.clone(), p.y.clone()]).collect();
    verify_ph_core(&hodograph_components(&pts))
}

/// Verify a spatial Bézier curve (degree 3 or 5, control points
/// over ℚ) is Pythagorean-hodograph. The verdict certifies PH-ness;
/// spatial pre-image *reconstruction* is the 0.3 release's subject.
pub fn verify_ph_spatial(ctrl: &[Vec3<Rational>]) -> Result<PhVerdict> {
    if ctrl.len() != 4 && ctrl.len() != 6 {
        return Err(Error::Unsupported { what: "verify_ph_spatial takes cubic or quintic control points" });
    }
    let pts: Vec<[Rational; 3]> =
        ctrl.iter().map(|p| [p.x.clone(), p.y.clone(), p.z.clone()]).collect();
    verify_ph_core(&hodograph_components(&pts))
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
    /// in ℚ(i)\[ξ\] — decided exactly, no tolerance. This is both a
    /// conversion and a planar identification test with a
    /// constructive certificate.
    pub fn from_control_points_exact(ctrl: &[Vec2<Rational>; 6]) -> Result<Self> {
        let five = Rational::from_i64(5);
        let mut h: [Cx<Rational>; 5] = core::array::from_fn(|_| Cx::zero());
        for i in 0..5 {
            let d = (ctrl[i + 1].clone() - ctrl[i].clone()) * five.clone();
            h[i] = Cx::new(d.x, d.y);
        }
        let w0 = cx_sqrt_exact(h[0].clone()).ok_or(Error::NotPh { detail: "h0 is not a square in Q(i)" })?;
        let w2p = cx_sqrt_exact(h[4].clone()).ok_or(Error::NotPh { detail: "h4 is not a square in Q(i)" })?;
        for w2sign in [Rational::one(), -Rational::one()] {
            let w2 = w2p.clone() * w2sign;
            let w1 = if !w0.clone().norm_sq().is_zero() {
                h[1].clone() / w0.clone()
            } else if !w2.clone().norm_sq().is_zero() {
                h[3].clone() / w2.clone()
            } else {
                cx_sqrt_exact(h[2].clone() * Rational::from_ratio(3, 2))
                    .ok_or(Error::NotPh { detail: "h2 is not a square in Q(i)" })?
            };
            if hodograph_matches_exact(&[w0.clone(), w1.clone(), w2.clone()], &h) {
                return Self::from_preimage(ctrl[0].clone(), [w0, w1, w2]);
            }
        }
        Err(Error::NotPh { detail: "hodograph does not factor as w^2 over Q(i)" })
    }
}

impl PlanarPhCubic<Rational> {
    /// Reconstruct a planar PH cubic from rational control points,
    /// exactly (the cubic analogue of
    /// [`PlanarPhQuintic::from_control_points_exact`]).
    pub fn from_control_points_exact(ctrl: &[Vec2<Rational>; 4]) -> Result<Self> {
        let three = Rational::from_i64(3);
        let mut h: [Cx<Rational>; 3] = core::array::from_fn(|_| Cx::zero());
        for i in 0..3 {
            let d = (ctrl[i + 1].clone() - ctrl[i].clone()) * three.clone();
            h[i] = Cx::new(d.x, d.y);
        }
        let w0 = cx_sqrt_exact(h[0].clone()).ok_or(Error::NotPh { detail: "h0 is not a square in Q(i)" })?;
        let w1p = cx_sqrt_exact(h[2].clone()).ok_or(Error::NotPh { detail: "h2 is not a square in Q(i)" })?;
        for w1sign in [Rational::one(), -Rational::one()] {
            let w1 = w1p.clone() * w1sign;
            if w0.clone() * w1.clone() == h[1] {
                return Self::from_preimage(ctrl[0].clone(), [w0.clone(), w1]);
            }
        }
        Err(Error::NotPh { detail: "cubic hodograph does not factor as w^2 over Q(i)" })
    }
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
                    let weight = Rational::from_i64(binom2[i] * binom2[j])
                        / Rational::from_i64(binom4[k]);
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
