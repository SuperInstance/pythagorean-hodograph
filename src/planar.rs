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
use crate::offset::RationalBezier2;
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
// §3.2 closed forms: power-basis helpers, roots, turning angle
// ---------------------------------------------------------------------------

/// Power-basis coefficients `(c0, c1, c2)` of a pre-image given in
/// Bernstein form (`w(ξ) = c0 + c1 ξ + c2 ξ²`). A linear pre-image
/// (cubic curve, two coefficients) pads `c2 = 0`.
fn preimage_power<S: Real>(w: &[Cx<S>]) -> (Cx<S>, Cx<S>, Cx<S>) {
    let two = S::one() + S::one();
    if w.len() >= 3 {
        let c0 = w[0].clone();
        let c1 = (w[1].clone() - w[0].clone()) * two.clone();
        let c2 = w[0].clone() - w[1].clone() * two + w[2].clone();
        (c0, c1, c2)
    } else {
        let c0 = w[0].clone();
        let c1 = w[1].clone() - w[0].clone();
        (c0, c1, Cx::zero())
    }
}

/// Power-basis coefficients of the curvature numerator
/// `g(ξ) = Im(conj(w(ξ)) · w′(ξ))`, a real polynomial of degree ≤ 2
/// (spec §3.2): `[g0, g1, g2]`.
fn curvature_g_power<S: Real>(w: &[Cx<S>]) -> [S; 3] {
    let (c0, c1, c2) = preimage_power(w);
    let two_c2 = c2.clone() * (S::one() + S::one());
    let p0 = c0.clone().conj() * c1.clone();
    let p1 = c0.clone().conj() * two_c2.clone() + c1.clone().conj() * c1.clone();
    let p2 = c1.clone().conj() * two_c2 + c2.clone().conj() * c1;
    [p0.im, p1.im, p2.im]
}

/// Non-real roots of the pre-image `w` (spec §3.2): the roots are
/// computed with the stable quadratic formula `q = −(c1 + sgn·√(c1² −
/// 4c2c0))/2` (sign chosen so `Re(conj(c1)·√·) ≥ 0`), `z1 = q/c2`,
/// `z2 = c0/q`. A real root (`Im z = 0`) is a stationary point whose
/// tangent angle jumps by a multiple of 2π and is dropped.
fn preimage_nonreal_roots<S: Float>(w: &[Cx<S>]) -> alloc::vec::Vec<Cx<S>> {
    let (c0, c1, c2) = preimage_power(w);
    let mut out = alloc::vec::Vec::new();
    if c2.clone().norm_sq().is_zero() {
        // Degree lowered to one (or a constant, with no roots).
        if c1.clone().norm_sq().is_zero() {
            return out;
        }
        out.push((-c0) / c1);
    } else {
        let disc = c1.clone() * c1.clone() - c0.clone() * c2.clone() * S::from_i64(4);
        let s = csqrt(disc);
        let dot = c1.clone().conj() * s.clone();
        let s = if dot.re < S::zero() { -s } else { s };
        let q = -(c1.clone() + s) * S::from_ratio(1, 2);
        if !q.clone().norm_sq().is_zero() {
            out.push(q.clone() / c2.clone());
            out.push(c0.clone() / q);
        }
    }
    out.retain(|z| !z.im.is_zero());
    out
}

/// `arg w(ξ)` up to the constant `arg c`: the sum of
/// `atan2(−Im z_j, ξ − Re z_j)` over the non-real roots (spec §3.2).
fn root_angle_sum<S: Float>(roots: &[Cx<S>], t: S) -> S {
    let mut acc = S::zero();
    for z in roots {
        acc = acc + (-z.im.clone()).atan2(t.clone() - z.re.clone());
    }
    acc
}

/// Absolute rotation index from the pre-image roots:
/// `R_abs = (1/2π)·Σ|θ(b) − θ(a)|` over the pieces `[a, b]` of
/// `{0, inflections…, 1}`, where `θ = 2·[arg c + Σ_j atan2(…)]`
/// (spec §3.2). The constant `arg c` cancels in differences.
fn absolute_rotation_from_roots<S: Float>(roots: &[Cx<S>], inflections: &[S]) -> S {
    if roots.is_empty() {
        return S::zero();
    }
    let mut pts = alloc::vec::Vec::with_capacity(inflections.len() + 2);
    pts.push(S::zero());
    for t in inflections {
        pts.push(t.clone());
    }
    pts.push(S::one());
    let mut total = S::zero();
    for w in pts.windows(2) {
        let a = root_angle_sum(roots, w[0].clone());
        let b = root_angle_sum(roots, w[1].clone());
        total = total + (b - a).abs();
    }
    total * S::from_f64(2.0) / S::from_f64(core::f64::consts::TAU)
}

/// Real roots in the open interval (0, 1) of the quadratic
/// `g0 + g1 ξ + g2 ξ²`, increasing (closed form, spec §3.2).
fn quadratic_roots_open_unit<S: Float>(g0: S, g1: S, g2: S) -> alloc::vec::Vec<S> {
    let zero = S::zero();
    let one = S::one();
    let scale = g0.clone().abs().max(g1.clone().abs()).max(g2.clone().abs());
    let mut roots = alloc::vec::Vec::new();
    if scale.is_zero() || !scale.to_f64().is_finite() {
        return roots;
    }
    let g0 = g0 / scale.clone();
    let g1 = g1 / scale.clone();
    let g2 = g2 / scale;
    let tiny = S::from_f64(1e-14);
    let two = one.clone() + one.clone();
    if g2.clone().abs() <= tiny {
        if g1.clone().abs() > tiny {
            roots.push(-g0 / g1);
        }
    } else {
        let disc = g1.clone() * g1.clone() - (two.clone() + two.clone()) * g2.clone() * g0.clone();
        if disc >= zero.clone() {
            let sq = disc.sqrt();
            if sq.is_zero() {
                roots.push(-g1 / (two * g2));
            } else {
                let q = -(g1.clone() + if g1 >= zero.clone() { sq } else { -sq }) / two;
                roots.push(q.clone() / g2.clone());
                roots.push(g0 / q);
            }
        }
    }
    roots.retain(|r| *r > S::zero() && *r < S::one());
    roots.sort_by(|a, b| a.partial_cmp(b).unwrap_or(core::cmp::Ordering::Equal));
    let tol = S::from_f64(1e-12);
    let mut out: alloc::vec::Vec<S> = alloc::vec::Vec::new();
    for r in roots {
        if out
            .last()
            .map_or(true, |p| (r.clone() - p.clone()).abs() > tol)
        {
            out.push(r);
        }
    }
    out
}

/// Power-basis coefficients of a scalar polynomial in Bernstein form.
fn bern_to_power_real<S: Real>(b: &[S]) -> alloc::vec::Vec<S> {
    let n = b.len() - 1;
    let mut out = alloc::vec::Vec::with_capacity(n + 1);
    for _ in 0..=n {
        out.push(S::zero());
    }
    for (i, bi) in b.iter().enumerate() {
        for k in 0..=(n - i) {
            let j = i + k;
            let mut coeff =
                S::from_i64(crate::bern::binom(n, i)) * S::from_i64(crate::bern::binom(n - i, k));
            if k % 2 == 1 {
                coeff = -coeff;
            }
            out[j] = out[j].clone() + bi.clone() * coeff;
        }
    }
    out
}

fn fpoly_mul(a: &[f64], b: &[f64]) -> alloc::vec::Vec<f64> {
    if a.is_empty() || b.is_empty() {
        return alloc::vec::Vec::new();
    }
    let mut out = alloc::vec![0.0_f64; a.len() + b.len() - 1];
    for (i, ai) in a.iter().enumerate() {
        for (j, bj) in b.iter().enumerate() {
            out[i + j] += ai * bj;
        }
    }
    out
}

fn fpoly_eval(a: &[f64], t: f64) -> f64 {
    let mut v = 0.0_f64;
    for c in a.iter().rev() {
        v = v * t + c;
    }
    v
}

fn fpoly_trim(a: &[f64]) -> alloc::vec::Vec<f64> {
    let scale = a.iter().fold(0.0_f64, |m, c| m.max(c.abs()));
    if scale == 0.0 || !scale.is_finite() {
        return alloc::vec![0.0_f64];
    }
    let mut out: alloc::vec::Vec<f64> = a.iter().map(|c| c / scale).collect();
    while out.len() > 1 && out[out.len() - 1].abs() <= 1e-14 {
        out.pop();
    }
    out
}

/// Real roots of a power-basis polynomial in the open interval (0, 1),
/// increasing, by derivative-root partitioning and bisection (spec
/// §3.2's robust isolator; degree ≤ 5 here). Simple roots are bracketed
/// by sign changes; a double (tangential) root sits at a critical point
/// of the polynomial and is reported once.
pub(crate) fn fpoly_roots_open_unit(a_in: &[f64]) -> alloc::vec::Vec<f64> {
    let a = fpoly_trim(a_in);
    let n = a.len() - 1;
    if n == 0 {
        return alloc::vec::Vec::new();
    }
    if n == 1 {
        let r = -a[0] / a[1];
        return if r > 0.0 && r < 1.0 {
            alloc::vec![r]
        } else {
            alloc::vec::Vec::new()
        };
    }
    let d: alloc::vec::Vec<f64> = (1..a.len()).map(|i| a[i] * i as f64).collect();
    let crit = fpoly_roots_open_unit(&d);
    let mut pts = alloc::vec::Vec::with_capacity(crit.len() + 2);
    pts.push(0.0);
    pts.extend(crit.iter().cloned());
    pts.push(1.0);
    let mut roots = alloc::vec::Vec::new();
    for w in pts.windows(2) {
        let (l, r) = (w[0], w[1]);
        if r.partial_cmp(&l) != Some(core::cmp::Ordering::Greater) {
            continue;
        }
        let fl = fpoly_eval(&a, l);
        let fr = fpoly_eval(&a, r);
        if fl == 0.0 {
            if l > 0.0 && l < 1.0 {
                roots.push(l);
            }
        } else if fr == 0.0 {
            if r > 0.0 && r < 1.0 {
                roots.push(r);
            }
        } else if (fl < 0.0) != (fr < 0.0) {
            let (mut lo, mut hi, mut flo) = (l, r, fl);
            for _ in 0..200 {
                let mid = 0.5 * (lo + hi);
                if mid == lo || mid == hi {
                    break;
                }
                let fm = fpoly_eval(&a, mid);
                if fm == 0.0 {
                    lo = mid;
                    hi = mid;
                    break;
                }
                if (flo < 0.0) != (fm < 0.0) {
                    hi = mid;
                } else {
                    lo = mid;
                    flo = fm;
                }
                if hi - lo <= 1e-15 {
                    break;
                }
            }
            roots.push(0.5 * (lo + hi));
        }
    }
    // A tangential interior root is a critical point where p ≈ 0.
    for c in &crit {
        if fpoly_eval(&a, *c).abs() <= 1e-12 && !roots.iter().any(|r| (r - *c).abs() <= 1e-7) {
            roots.push(*c);
        }
    }
    roots.sort_by(|x, y| x.partial_cmp(y).unwrap_or(core::cmp::Ordering::Equal));
    let mut out: alloc::vec::Vec<f64> = alloc::vec::Vec::new();
    for r in roots {
        if r > 0.0 && r < 1.0 && out.last().map_or(true, |p: &f64| (r - *p).abs() > 1e-9) {
            out.push(r);
        }
    }
    out
}

/// Bernstein product of two coefficient slices: degree `m + n`, length
/// `m + n + 1`. Field operations only (exact over `Rational`).
fn bern_product<S: Real, T>(a: &[S], b: &[T]) -> alloc::vec::Vec<T>
where
    T: Clone + core::ops::Add<Output = T> + core::ops::Mul<S, Output = T>,
{
    let m = a.len() - 1;
    let n = b.len() - 1;
    let deg = m + n;
    let mut out = alloc::vec::Vec::with_capacity(deg + 1);
    for k in 0..=deg {
        let lo = k.saturating_sub(n);
        let hi = k.min(m);
        let mut acc = b[0].clone() * S::zero();
        for (i, a_i) in a.iter().enumerate().take(hi + 1).skip(lo) {
            let j = k - i;
            let w = S::from_i64(crate::bern::binom(m, i)) * S::from_i64(crate::bern::binom(n, j))
                / S::from_i64(crate::bern::binom(deg, k));
            acc = acc + b[j].clone() * (a_i.clone() * w);
        }
        out.push(acc);
    }
    out
}

/// Elevate a Bernstein coefficient slice from its degree to `to_deg`
/// by repeated single-degree elevation (exact over `Rational`).
fn bern_elevate<S: Real, T>(a: &[T], to_deg: usize) -> alloc::vec::Vec<T>
where
    T: Clone + core::ops::Add<Output = T> + core::ops::Mul<S, Output = T>,
{
    let mut cur: alloc::vec::Vec<T> = a.to_vec();
    let mut d = cur.len() - 1;
    while d < to_deg {
        let nd = d + 1;
        let mut next = alloc::vec::Vec::with_capacity(nd + 1);
        for k in 0..=nd {
            let kf = S::from_i64(k as i64) / S::from_i64(nd as i64);
            let mut val: Option<T> = None;
            if k <= d {
                val = Some(cur[k].clone() * (S::one() - kf.clone()));
            }
            if k >= 1 {
                let term = cur[k - 1].clone() * kf;
                val = Some(match val {
                    Some(v) => v + term,
                    None => term,
                });
            }
            next.push(val.expect("elevation coefficient has a contributor"));
        }
        cur = next;
        d = nd;
    }
    cur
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
        let hod_cx: Bern<Cx<S>, 5> =
            bernstein_bilinear::<_, _, _, S, 3, 5>(&preimage, &preimage, |a, b| a * b, Cx::zero());
        let hod: Bern<Vec2<S>, 5> = hod_cx.map(|c| Vec2::new(c.re, c.im));
        let wconj: Bern<Cx<S>, 3> = preimage.map(|c| c.conj());
        let sigma_cx: Bern<Cx<S>, 9> =
            bernstein_bilinear::<_, _, _, S, 3, 9>(&preimage, &wconj, |a, b| a * b, Cx::zero());
        let sigma: Bern<S, 9> = sigma_cx.map(|c| c.re);
        let ctrl: Bern<Vec2<S>, 6> = hod.integrate_from(start);
        Ok(PlanarPhQuintic {
            preimage,
            hod,
            sigma,
            ctrl,
        })
    }

    /// The pre-image's Bernstein coefficients — the public,
    /// two-way representation (DECISIONS: the pre-image *is* the API).
    pub fn preimage(&self) -> &[Cx<S>] {
        self.preimage.coeffs()
    }

    /// The Bézier control points (the CAD-facing form).
    pub fn control_points(&self) -> [Vec2<S>; 6] {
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
            bending_j: bending_j_planar(&self.hod),
            bending_energy: energy,
            abs_rotation,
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
        // Canonical, similarity-invariant branch labels (spec §3.1):
        // normalise by ρ = Δp (else d0 + d1, else d0), take principal
        // roots, and index branches by 2·[s2 = −1] + [sr = −1].
        if d0.clone().norm_sq().is_zero() || d1.clone().norm_sq().is_zero() {
            return Err(Error::ZeroDerivative);
        }
        let one = S::one();
        let dpv = p1.clone() - p0.clone();
        let dp = Cx::new(dpv.x, dpv.y);
        let d0c = Cx::new(d0.x, d0.y);
        let d1c = Cx::new(d1.x, d1.y);
        let sum = d0c.clone() + d1c.clone();
        let rho = if !dp.clone().norm_sq().is_zero() {
            dp.clone()
        } else if !sum.clone().norm_sq().is_zero() {
            sum
        } else {
            d0c.clone()
        };
        let big_d0 = d0c / rho.clone();
        let big_d1 = d1c / rho.clone();
        let big_p = dp / rho.clone();
        let w0h = csqrt(big_d0.clone());
        let w2h_base = csqrt(big_d1.clone());
        let sqrt_rho = csqrt(rho);
        let mut set = SolutionSet::new();
        let mut branch = 0u8;
        for s2 in [one.clone(), -one.clone()] {
            let w2h = w2h_base.clone() * s2;
            // R = 120 P − 15 (D0 + D1) + 10 ŵ0 ŵ2.
            let r_big = big_p.clone() * S::from_i64(120)
                - (big_d0.clone() + big_d1.clone()) * S::from_i64(15)
                + w0h.clone() * w2h.clone() * S::from_i64(10);
            let sqrt_r = csqrt(r_big);
            for sr in [one.clone(), -one.clone()] {
                // ŵ1 = −¾(ŵ0 + ŵ2) + ¼·sr·√R.
                let w1h = (w0h.clone() + w2h.clone()) * S::from_ratio(-3, 4)
                    + sqrt_r.clone() * sr * S::from_ratio(1, 4);
                let w0 = sqrt_rho.clone() * w0h.clone();
                let w1 = sqrt_rho.clone() * w1h;
                let w2 = sqrt_rho.clone() * w2h.clone();
                let curve = Self::from_preimage(p0.clone(), [w0, w1, w2])?;
                let energy = bending_energy_planar(&curve);
                let abs_rotation = curve.absolute_rotation().to_f64();
                set.push(curve.solution(branch, Some(energy), Some(abs_rotation)));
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
        set.into_best(policy).ok_or(Error::Numerical {
            what: "planar Hermite produced no branches",
        })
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
        Err(Error::NotPh {
            detail: "hodograph does not factor as w^2 within tolerance",
        })
    }
}

impl<S: Float> PlanarPhQuintic<S> {
    /// The absolute rotation index `R_abs = (1/2π) ∫₀¹ |κ| σ dξ`, in
    /// turns, in closed form (spec §3.2): with `w(ξ) = c·Π(ξ − z_j)`,
    /// the tangent angle is `θ(ξ) = 2·[arg c + Σ_j atan2(−Im z_j, ξ − Re z_j)]`
    /// (continuous for non-real roots; real roots of `w` contribute a
    /// multiple of 2π and are dropped), and `R_abs` is the sum of
    /// `|θ(b) − θ(a)|` over the pieces between consecutive
    /// [`inflections`](Self::inflections). No quadrature. Always finite.
    pub fn absolute_rotation(&self) -> S {
        let roots = preimage_nonreal_roots(self.preimage.coeffs());
        let infl = self.inflections();
        absolute_rotation_from_roots(&roots, &infl)
    }

    /// Parameters in the open interval (0, 1) where the curvature
    /// changes sign: the real roots of `g(ξ) = Im(w̄(ξ) w′(ξ))`, a real
    /// polynomial of degree ≤ 2 (spec §3.2), in increasing order. A
    /// root of multiplicity two (tangency, no sign change) is still
    /// listed once.
    pub fn inflections(&self) -> alloc::vec::Vec<S> {
        let g = curvature_g_power(self.preimage.coeffs());
        quadratic_roots_open_unit(g[0].clone(), g[1].clone(), g[2].clone())
    }

    /// Parameters in (0, 1) where `κ` has a local extremum: the real
    /// roots of `g′σ − 2gσ′` (degree ≤ 5; κ = 2g/σ²), in increasing
    /// order, found by robust real-root isolation (spec §3.2).
    pub fn curvature_extrema(&self) -> alloc::vec::Vec<S> {
        // Real roots of h = g′σ − 2 g σ′ (κ = 2g/σ², spec §3.2).
        let g_s = curvature_g_power(self.preimage.coeffs());
        let g = [g_s[0].to_f64(), g_s[1].to_f64(), g_s[2].to_f64()];
        let sigma: alloc::vec::Vec<f64> = bern_to_power_real(self.sigma.coeffs())
            .into_iter()
            .map(|v| v.to_f64())
            .collect();
        let dg = [g[1], 2.0 * g[2]];
        let dsig: alloc::vec::Vec<f64> = (1..sigma.len()).map(|i| sigma[i] * i as f64).collect();
        let a = fpoly_mul(&dg, &sigma);
        let b = fpoly_mul(&g, &dsig);
        let len = a.len().max(b.len());
        let mut h = alloc::vec![0.0_f64; len];
        for (i, v) in a.iter().enumerate() {
            h[i] += *v;
        }
        for (i, v) in b.iter().enumerate() {
            h[i] -= 2.0 * *v;
        }
        fpoly_roots_open_unit(&h)
            .into_iter()
            .map(S::from_f64)
            .collect()
    }
}

impl<S: Real> PlanarPhQuintic<S> {
    /// The offset at signed distance `d` (positive = to the left of
    /// the direction of travel), as an exact rational Bézier curve of
    /// degree 9: `r_d = r + d·perp(r′)/σ` with `perp(x, y) = (−y, x)`
    /// (spec §5). Field operations only — exact over `Rational`.
    pub fn offset(&self, d: S) -> RationalBezier2<S> {
        // Spec §5: r_d = (σ·r + d·perp(r′))/σ, numerator and denominator
        // of degree 2n − 1 = 9 for the quintic.
        let target = 9usize;
        let sigma = self.sigma.coeffs();
        let product = bern_product(sigma, self.ctrl.coeffs()); // σ·r, degree 9
        let hod_elev = bern_elevate(self.hod.coeffs(), target); // r′, degree 9
        let mut q = alloc::vec::Vec::with_capacity(target + 1);
        for (k, prod) in product.into_iter().enumerate() {
            let perp = hod_elev[k].clone().perp() * d.clone();
            q.push(prod + perp);
        }
        let w = bern_elevate(sigma, target);
        RationalBezier2::from_homogeneous(q, w).expect("offset has a valid homogeneous form")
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
/// Non-degenerate planar PH cubics are regular arcs of Tschirnhausen's
/// cubic (Farouki & Sakkalis 1990): σ = |w|² > 0 on the real line
/// unless the root of `w` is real, in which case `w` is a complex
/// constant times a real linear polynomial and the curve is a straight
/// segment traversed with a stationary point (σ = 0, no cusp: the
/// tangent `w²` does not reverse). 0.1 called the family "cuspidal",
/// which was wrong.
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
        let hod_cx: Bern<Cx<S>, 3> =
            bernstein_bilinear::<_, _, _, S, 2, 3>(&preimage, &preimage, |a, b| a * b, Cx::zero());
        let hod: Bern<Vec2<S>, 3> = hod_cx.map(|c| Vec2::new(c.re, c.im));
        let wconj: Bern<Cx<S>, 2> = preimage.map(|c| c.conj());
        let sigma_cx: Bern<Cx<S>, 5> =
            bernstein_bilinear::<_, _, _, S, 2, 5>(&preimage, &wconj, |a, b| a * b, Cx::zero());
        let sigma: Bern<S, 9> = sigma_cx.map(|c| c.re);
        let ctrl: Bern<Vec2<S>, 4> = hod.integrate_from(start);
        Ok(PlanarPhCubic {
            preimage,
            hod,
            sigma,
            ctrl,
        })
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

    fn solution(
        &self,
        branch: u8,
        residual: S,
        energy: Option<f64>,
        abs_rotation: Option<f64>,
    ) -> Solution<Self> {
        Solution {
            curve: self.clone(),
            branch,
            arc_length: self.total_arc_length(),
            bending_j: bending_j_planar(&self.hod),
            bending_energy: energy,
            abs_rotation,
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
            let abs_rotation = curve.absolute_rotation().to_f64();
            set.push(curve.solution(branch, residual, Some(energy), Some(abs_rotation)));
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
            if s.residual
                .clone()
                .expect("cubic candidates carry residuals")
                <= tol
            {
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
        Err(Error::NotPh {
            detail: "cubic hodograph does not factor as w^2 within tolerance",
        })
    }
}

impl<S: Float> PlanarPhCubic<S> {
    /// The absolute rotation index, closed form (as for the quintic;
    /// `w` is linear so there is one root and no inflection).
    pub fn absolute_rotation(&self) -> S {
        // w is linear: one root, g constant, no inflection.
        let roots = preimage_nonreal_roots(self.preimage.coeffs());
        absolute_rotation_from_roots(&roots, &[])
    }
}

impl<S: Real> PlanarPhCubic<S> {
    /// The offset at signed distance `d` as an exact rational Bézier
    /// curve of degree 5 (spec §5).
    pub fn offset(&self, d: S) -> RationalBezier2<S> {
        let target = 5usize;
        let sigma = self.sigma.coeffs();
        let product = bern_product(sigma, self.ctrl.coeffs()); // σ·r, degree 5
        let hod_elev = bern_elevate(self.hod.coeffs(), target); // r′, degree 5
        let mut q = alloc::vec::Vec::with_capacity(target + 1);
        for (k, prod) in product.into_iter().enumerate() {
            let perp = hod_elev[k].clone().perp() * d.clone();
            q.push(prod + perp);
        }
        let w = bern_elevate(sigma, target);
        RationalBezier2::from_homogeneous(q, w).expect("offset has a valid homogeneous form")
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
