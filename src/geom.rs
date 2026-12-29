//! Small geometric value types over a generic scalar: [`Vec2`],
//! [`Vec3`], [`Cx`] (complex numbers — the planar pre-image's home),
//! and [`Quat`] (quaternions — the spatial pre-image's home).
//!
//! These are deliberately our own types rather than a vector library's:
//! the incumbent hardwired glam into its public traits, which is what
//! made it unusable for other scalars. Interop with glam lives behind
//! the `compat` feature, at the boundary, where it belongs.

use core::ops::{Add, Div, Mul, Neg, Sub};

use crate::scalar::Field;

/// A 2-vector (a point or direction in the plane) over scalar `S`.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Vec2<S> {
    /// The x component.
    pub x: S,
    /// The y component.
    pub y: S,
}

impl<S: Field> Vec2<S> {
    /// A vector from components.
    pub fn new(x: S, y: S) -> Self {
        Vec2 { x, y }
    }
    /// The zero vector.
    pub fn zero() -> Self {
        Vec2 {
            x: S::zero(),
            y: S::zero(),
        }
    }
    /// Dot product.
    pub fn dot(self, o: Self) -> S {
        self.x * o.x + self.y * o.y
    }
    /// Squared norm — a polynomial identity's worth of exactness:
    /// over `Rational` this is exact.
    pub fn norm_sq(self) -> S {
        self.clone().dot(self)
    }
    /// The z-component of the 3-D cross product (the planar
    /// determinant): `self.x * o.y - self.y * o.x`. Signed area ×2.
    pub fn cross(self, o: Self) -> S {
        self.x * o.y - self.y * o.x
    }
    /// Rotate 90° counterclockwise: (−y, x). The planar offset
    /// direction is `perp(deriv) / σ`.
    pub fn perp(self) -> Self {
        Vec2 {
            x: -self.y,
            y: self.x,
        }
    }
}

impl<S: Field> Add for Vec2<S> {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Vec2::new(self.x + o.x, self.y + o.y)
    }
}
impl<S: Field> Sub for Vec2<S> {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Vec2::new(self.x - o.x, self.y - o.y)
    }
}
impl<S: Field> Neg for Vec2<S> {
    type Output = Self;
    fn neg(self) -> Self {
        Vec2::new(-self.x, -self.y)
    }
}
impl<S: Field> Mul<S> for Vec2<S> {
    type Output = Self;
    fn mul(self, s: S) -> Self {
        Vec2::new(self.x * s.clone(), self.y * s)
    }
}
impl<S: Field> Div<S> for Vec2<S> {
    type Output = Self;
    fn div(self, s: S) -> Self {
        Vec2::new(self.x / s.clone(), self.y / s)
    }
}

/// A 3-vector over scalar `S`.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Vec3<S> {
    /// The x component.
    pub x: S,
    /// The y component.
    pub y: S,
    /// The z component.
    pub z: S,
}

impl<S: Field> Vec3<S> {
    /// A vector from components.
    pub fn new(x: S, y: S, z: S) -> Self {
        Vec3 { x, y, z }
    }
    /// The zero vector.
    pub fn zero() -> Self {
        Vec3 {
            x: S::zero(),
            y: S::zero(),
            z: S::zero(),
        }
    }
    /// Dot product.
    pub fn dot(self, o: Self) -> S {
        self.x * o.x + self.y * o.y + self.z * o.z
    }
    /// Squared norm.
    pub fn norm_sq(self) -> S {
        self.clone().dot(self)
    }
    /// Cross product.
    pub fn cross(self, o: Self) -> Self {
        Vec3::new(
            self.y.clone() * o.z.clone() - self.z.clone() * o.y.clone(),
            self.z.clone() * o.x.clone() - self.x.clone() * o.z,
            self.x * o.y - self.y * o.x,
        )
    }
}

impl<S: Field> Add for Vec3<S> {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Vec3::new(self.x + o.x, self.y + o.y, self.z + o.z)
    }
}
impl<S: Field> Sub for Vec3<S> {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Vec3::new(self.x - o.x, self.y - o.y, self.z - o.z)
    }
}
impl<S: Field> Neg for Vec3<S> {
    type Output = Self;
    fn neg(self) -> Self {
        Vec3::new(-self.x, -self.y, -self.z)
    }
}
impl<S: Field> Mul<S> for Vec3<S> {
    type Output = Self;
    fn mul(self, s: S) -> Self {
        Vec3::new(self.x * s.clone(), self.y * s.clone(), self.z * s)
    }
}
impl<S: Field> Div<S> for Vec3<S> {
    type Output = Self;
    fn div(self, s: S) -> Self {
        Vec3::new(self.x / s.clone(), self.y / s.clone(), self.z / s)
    }
}

/// A complex number over scalar `S`. Planar PH pre-images live in
/// ℂ\[ξ\]: the hodograph of a planar PH curve is `w(ξ)²` for a complex
/// polynomial `w`.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Cx<S> {
    /// The real part.
    pub re: S,
    /// The imaginary part.
    pub im: S,
}

impl<S: Field> Cx<S> {
    /// A complex number from parts.
    pub fn new(re: S, im: S) -> Self {
        Cx { re, im }
    }
    /// Zero.
    pub fn zero() -> Self {
        Cx {
            re: S::zero(),
            im: S::zero(),
        }
    }
    /// One.
    pub fn one() -> Self {
        Cx {
            re: S::one(),
            im: S::zero(),
        }
    }
    /// Complex conjugate.
    pub fn conj(self) -> Self {
        Cx {
            re: self.re,
            im: -self.im,
        }
    }
    /// `|z|² = z·z̄` — exact over `Rational`; this is the planar σ
    /// integrand.
    pub fn norm_sq(self) -> S {
        self.re.clone() * self.re + self.im.clone() * self.im
    }
}

impl<S: Field> Add for Cx<S> {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Cx::new(self.re + o.re, self.im + o.im)
    }
}
impl<S: Field> Sub for Cx<S> {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Cx::new(self.re - o.re, self.im - o.im)
    }
}
impl<S: Field> Neg for Cx<S> {
    type Output = Self;
    fn neg(self) -> Self {
        Cx::new(-self.re, -self.im)
    }
}
impl<S: Field> Mul for Cx<S> {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        Cx::new(
            self.re.clone() * o.re.clone() - self.im.clone() * o.im.clone(),
            self.re * o.im + self.im * o.re,
        )
    }
}
impl<S: Field> Mul<S> for Cx<S> {
    type Output = Self;
    fn mul(self, s: S) -> Self {
        Cx::new(self.re * s.clone(), self.im * s)
    }
}
impl<S: Field> Div for Cx<S> {
    type Output = Self;
    fn div(self, o: Self) -> Self {
        let d = o.clone().norm_sq();
        let n = self * o.conj();
        Cx::new(n.re / d.clone(), n.im / d)
    }
}
impl<S: Field> Div<S> for Cx<S> {
    type Output = Self;
    fn div(self, s: S) -> Self {
        Cx::new(self.re / s.clone(), self.im / s)
    }
}

/// A quaternion over scalar `S`, stored scalar-first `(w, x, y, z)`.
/// Spatial PH pre-images live in ℍ\[ξ\]: the hodograph is
/// `A(ξ) · i · A*(ξ)` and the speed is `σ = |A|²`.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Quat<S> {
    /// The scalar part.
    pub w: S,
    /// The i component.
    pub x: S,
    /// The j component.
    pub y: S,
    /// The k component.
    pub z: S,
}

impl<S: Field> Quat<S> {
    /// A quaternion from components (scalar first).
    pub fn new(w: S, x: S, y: S, z: S) -> Self {
        Quat { w, x, y, z }
    }
    /// Zero.
    pub fn zero() -> Self {
        Quat {
            w: S::zero(),
            x: S::zero(),
            y: S::zero(),
            z: S::zero(),
        }
    }
    /// The identity quaternion.
    pub fn one() -> Self {
        Quat {
            w: S::one(),
            x: S::zero(),
            y: S::zero(),
            z: S::zero(),
        }
    }
    /// The pure quaternion `i`.
    pub fn i() -> Self {
        Quat {
            w: S::zero(),
            x: S::one(),
            y: S::zero(),
            z: S::zero(),
        }
    }
    /// The pure quaternion `j`.
    pub fn j() -> Self {
        Quat {
            w: S::zero(),
            x: S::zero(),
            y: S::one(),
            z: S::zero(),
        }
    }
    /// The pure quaternion `k`.
    pub fn k() -> Self {
        Quat {
            w: S::zero(),
            x: S::zero(),
            y: S::zero(),
            z: S::one(),
        }
    }
    /// A pure quaternion from a vector (scalar part zero).
    pub fn from_vec(v: Vec3<S>) -> Self {
        Quat {
            w: S::zero(),
            x: v.x,
            y: v.y,
            z: v.z,
        }
    }
    /// The vector part.
    pub fn vec(self) -> Vec3<S> {
        Vec3::new(self.x, self.y, self.z)
    }
    /// Conjugate `A*`.
    pub fn conj(self) -> Self {
        Quat {
            w: self.w,
            x: -self.x,
            y: -self.y,
            z: -self.z,
        }
    }
    /// `|A|² = A·A*` (a scalar). For a pre-image this *is* the speed
    /// polynomial's value: σ(ξ) = |A(ξ)|².
    pub fn norm_sq(self) -> S {
        self.w.clone() * self.w
            + self.x.clone() * self.x
            + self.y.clone() * self.y
            + self.z.clone() * self.z
    }
    /// Inner product of two quaternions as 4-vectors (used in the
    /// Bernstein product that builds σ).
    pub fn dot(self, o: Self) -> S {
        self.w * o.w + self.x * o.x + self.y * o.y + self.z * o.z
    }
    /// The Hopf map: `(A·i·A*, A·j·A*, A·k·A*)`.
    ///
    /// The first component is the hodograph of the spatial PH curve
    /// with pre-image `A`. All three components have norm `|A|² = σ`;
    /// divided by σ they are the Euler–Rodrigues frame. Every entry
    /// is a polynomial in the components of `A` — no square roots —
    /// so this is exact over `Rational`.
    pub fn hopf(self) -> [Vec3<S>; 3] {
        let (w, x, y, z) = (&self.w, &self.x, &self.y, &self.z);
        let pr = |a: &S, b: &S| a.clone() * b.clone();
        let two = S::one() + S::one();
        let e1 = Vec3::new(
            pr(w, w) + pr(x, x) - pr(y, y) - pr(z, z),
            two.clone() * (pr(x, y) + pr(w, z)),
            two.clone() * (pr(x, z) - pr(y, w)),
        );
        let e2 = Vec3::new(
            two.clone() * (pr(x, y) - pr(w, z)),
            pr(w, w) - pr(x, x) + pr(y, y) - pr(z, z),
            two.clone() * (pr(y, z) + pr(x, w)),
        );
        let e3 = Vec3::new(
            two.clone() * (pr(x, z) + pr(y, w)),
            two.clone() * (pr(y, z) - pr(x, w)),
            pr(w, w) - pr(x, x) - pr(y, y) + pr(z, z),
        );
        [e1, e2, e3]
    }
    /// `A · i · A*` — the spatial hodograph map.
    pub fn hopf_i(self) -> Vec3<S> {
        let h = self.hopf();
        h[0].clone()
    }
    /// Rotate a vector by this quaternion: `A · v · A*`. For a *unit*
    /// quaternion this is the rotation; in general the result is
    /// scaled by `|A|²`.
    pub fn rotate(self, v: Vec3<S>) -> Vec3<S> {
        (self.clone() * Quat::from_vec(v) * self.conj()).vec()
    }
}

impl<S: Field> Add for Quat<S> {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Quat::new(self.w + o.w, self.x + o.x, self.y + o.y, self.z + o.z)
    }
}
impl<S: Field> Sub for Quat<S> {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Quat::new(self.w - o.w, self.x - o.x, self.y - o.y, self.z - o.z)
    }
}
impl<S: Field> Neg for Quat<S> {
    type Output = Self;
    fn neg(self) -> Self {
        Quat::new(-self.w, -self.x, -self.y, -self.z)
    }
}
impl<S: Field> Mul for Quat<S> {
    type Output = Self;
    /// Hamilton product.
    fn mul(self, o: Self) -> Self {
        let (a, b) = (&self, &o);
        let pr = |u: &S, v: &S| u.clone() * v.clone();
        Quat::new(
            pr(&a.w, &b.w) - pr(&a.x, &b.x) - pr(&a.y, &b.y) - pr(&a.z, &b.z),
            pr(&a.w, &b.x) + pr(&a.x, &b.w) + pr(&a.y, &b.z) - pr(&a.z, &b.y),
            pr(&a.w, &b.y) - pr(&a.x, &b.z) + pr(&a.y, &b.w) + pr(&a.z, &b.x),
            pr(&a.w, &b.z) + pr(&a.x, &b.y) - pr(&a.y, &b.x) + pr(&a.z, &b.w),
        )
    }
}
impl<S: Field> Mul<S> for Quat<S> {
    type Output = Self;
    fn mul(self, s: S) -> Self {
        Quat::new(
            self.w * s.clone(),
            self.x * s.clone(),
            self.y * s.clone(),
            self.z * s,
        )
    }
}
impl<S: Field> Div<S> for Quat<S> {
    type Output = Self;
    fn div(self, s: S) -> Self {
        Quat::new(
            self.w / s.clone(),
            self.x / s.clone(),
            self.y / s.clone(),
            self.z / s,
        )
    }
}

// The float instantiations are Copy, like every other small vector
// type a user has met (glam's included); the exact instantiations
// (Rational) are Clone-only, since a BigInt copy is a real copy.
impl Copy for Vec2<f32> {}
impl Copy for Vec2<f64> {}
impl Copy for Vec3<f32> {}
impl Copy for Vec3<f64> {}
impl Copy for Cx<f32> {}
impl Copy for Cx<f64> {}
impl Copy for Quat<f32> {}
impl Copy for Quat<f64> {}
