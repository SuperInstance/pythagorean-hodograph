//! Compatibility with `pythagorean-hodographs` 0.5.4 (feature
//! `compat`): its trait and type names — [`Curve3`], [`Frame`],
//! [`QuinticPHCurve`], [`Spline`] — over glam `f32` types, backed
//! by this crate's generic core.
//!
//! This module exists so the incumbent's users can migrate by
//! changing an import. Three behavioural differences are deliberate
//! and documented, not silent:
//!
//! 1. **Branch selection.** The incumbent picks its Hermite branch
//!    by a 25-point Riemann sum of the bending energy. Ours picks by
//!    the exact functional J = ∫|r″|² (DECISIONS D2). The curve is
//!    usually the same branch; where it differs, both are valid
//!    interpolants and the full set is available one module over.
//! 2. **Catmull-Rom coverage.** The incumbent's iterator chain drops
//!    the first and last input points. Ours interpolates all of
//!    them. Curves will differ near the ends — in the direction of
//!    the documented intent.
//! 3. **Frame continuity.** The incumbent adjusts spline frames by
//!    multiplying pre-images by a non-unit quaternion, which changes
//!    segment geometry. Ours aligns pre-image *signs* only, which
//!    provably preserves every segment (DECISIONS D5).
//!
//! Beyond the mirror: [`QuinticPHCurve::from_hermite`] is public
//! (the incumbent's constructor was private — the single most
//! limiting decision in its API), and glam conversions for this
//! crate's own types are provided below.

use alloc::vec::Vec;

use glam::f32::{Affine3A, Mat3, Quat as GQuat, Vec3 as GVec3};

use crate::geom::{Quat, Vec2, Vec3};
use crate::spatial::SpatialPhQuintic;
use crate::{PhCurve, SelectionPolicy};

/// The incumbent's curve trait, signature for signature.
pub trait Curve3 {
    /// The value of this curve.
    fn p(&self, u: f32) -> GVec3;
    /// The derivative of this curve.
    fn dp(&self, u: f32) -> GVec3;
    /// The second derivative of this curve.
    fn d2p(&self, u: f32) -> GVec3;
    /// The speed of this curve.
    fn speed(&self, u: f32) -> f32;
    /// The arc length of this curve between 0 and u.
    fn arc_length(&self, u: f32) -> f32;
    /// The unit tangent.
    fn tangent(&self, u: f32) -> GVec3 {
        self.dp(u) / self.speed(u)
    }
}

/// The incumbent's frame trait, signature for signature.
pub trait Frame: Curve3 {
    /// The unnormalised pre-image quaternion at `u` (the ERF's
    /// representative; its norm is σ(u)).
    fn quat_unnormalized(&self, u: f32) -> GQuat;
    /// The normalised pre-image quaternion.
    fn quat(&self, u: f32) -> GQuat {
        self.quat_unnormalized(u).normalize()
    }
    /// The Euler–Rodrigues frame as an affine transform.
    fn frame(&self, u: f32) -> Affine3A {
        let a = self.quat_unnormalized(u);
        let ai = a.mul_vec3(GVec3::X) / a.length_squared();
        let aj = a.mul_vec3(GVec3::Y) / a.length_squared();
        let ak = a.mul_vec3(GVec3::Z) / a.length_squared();
        Affine3A::from_mat3_translation(Mat3::from_cols(ai, aj, ak), self.p(u))
    }
}

/// A spatial PH quintic segment (the incumbent's
/// `QuinticPHCurve`), backed by [`SpatialPhQuintic<f32>`].
#[derive(Clone, Debug)]
pub struct QuinticPHCurve {
    inner: SpatialPhQuintic<f32>,
}

impl QuinticPHCurve {
    /// Construct from C¹ Hermite data (positions and derivatives),
    /// choosing the branch by the exact functional J.
    ///
    /// Unlike the incumbent, this constructor is **public**: a
    /// single segment is a legitimate thing to want.
    pub fn from_hermite(pi: GVec3, pf: GVec3, di: GVec3, df: GVec3) -> Option<Self> {
        SpatialPhQuintic::hermite_c1_best(
            Vec3::new(pi.x, pi.y, pi.z),
            Vec3::new(di.x, di.y, di.z),
            Vec3::new(pf.x, pf.y, pf.z),
            Vec3::new(df.x, df.y, df.z),
            SelectionPolicy::MinBendingJ,
        )
        .ok()
        .map(|inner| QuinticPHCurve { inner })
    }

    /// The backing curve in this crate's own API.
    pub fn inner(&self) -> &SpatialPhQuintic<f32> {
        &self.inner
    }
}

fn gv(v: Vec3<f32>) -> GVec3 {
    GVec3::new(v.x, v.y, v.z)
}

impl Curve3 for QuinticPHCurve {
    fn p(&self, u: f32) -> GVec3 {
        gv(self.inner.point(u))
    }
    fn dp(&self, u: f32) -> GVec3 {
        gv(self.inner.deriv(u))
    }
    fn d2p(&self, u: f32) -> GVec3 {
        gv(self.inner.deriv2(u))
    }
    fn speed(&self, u: f32) -> f32 {
        self.inner.speed(u)
    }
    fn arc_length(&self, u: f32) -> f32 {
        self.inner.arc_length(u)
    }
}

impl Frame for QuinticPHCurve {
    fn quat_unnormalized(&self, u: f32) -> GQuat {
        let q = self.inner.preimage_eval(u);
        GQuat::from_array([q.x, q.y, q.z, q.w])
    }
}

/// The incumbent's piecewise spline: uniform parameter scaling
/// across segments (parameter is scaled by segment count), as in
/// 0.5.4. For chord-weighted parameterisation and per-segment
/// lengths, use [`PhSpline`](crate::PhSpline).
#[derive(Debug, Clone)]
pub struct Spline<T: Curve3> {
    /// The segments.
    pub segments: Vec<T>,
}

impl<T: Curve3> Spline<T> {
    fn normalize(&self, mut u: f32) -> (f32, usize) {
        u *= self.segments.len() as f32;
        let i = libm::floorf(u).clamp(0., self.segments.len() as f32 - 1.);
        (u - i, i as usize)
    }
}

impl<T: Curve3> Curve3 for Spline<T> {
    fn p(&self, u: f32) -> GVec3 {
        let (u, i) = self.normalize(u);
        self.segments[i].p(u)
    }
    fn dp(&self, u: f32) -> GVec3 {
        let (u, i) = self.normalize(u);
        self.segments[i].dp(u) * self.segments.len() as f32
    }
    fn d2p(&self, u: f32) -> GVec3 {
        let (u, i) = self.normalize(u);
        self.segments[i].d2p(u) * (self.segments.len() as f32) * (self.segments.len() as f32)
    }
    fn speed(&self, u: f32) -> f32 {
        let (u, i) = self.normalize(u);
        self.segments[i].speed(u) * self.segments.len() as f32
    }
    fn arc_length(&self, u: f32) -> f32 {
        let (u, i) = self.normalize(u);
        self.segments[0..i]
            .iter()
            .map(|h| h.arc_length(1.0))
            .sum::<f32>()
            + self.segments[i].arc_length(u)
    }
}

impl<T: Frame> Frame for Spline<T> {
    fn quat_unnormalized(&self, u: f32) -> GQuat {
        let (u, i) = self.normalize(u);
        self.segments[i].quat_unnormalized(u)
    }
}

impl Spline<QuinticPHCurve> {
    /// PH spline through points with Catmull-Rom derivatives
    /// (interpolates **all** points — see the module docs).
    pub fn catmull_rom(pts: &[GVec3]) -> Self {
        let n = pts.len();
        let mut segments = Vec::with_capacity(n.saturating_sub(1));
        if n >= 2 {
            let deriv = |i: usize| -> GVec3 {
                if i == 0 {
                    pts[1] - pts[0]
                } else if i == n - 1 {
                    pts[n - 1] - pts[n - 2]
                } else {
                    0.5 * (pts[i + 1] - pts[i - 1])
                }
            };
            for i in 0..n - 1 {
                // Hermite data from the fleet core; a segment that
                // fails (zero derivative) is skipped rather than
                // panicking, matching the incumbent's infallible
                // signature. (With Catmull-Rom data from distinct
                // points this does not occur.)
                if let Some(seg) =
                    QuinticPHCurve::from_hermite(pts[i], pts[i + 1], deriv(i), deriv(i + 1))
                {
                    segments.push(seg);
                }
            }
        }
        Self { segments }.make_frames_continuous()
    }

    /// PH spline from C¹ Hermite data (position/derivative pairs).
    pub fn hermite(data: &[(GVec3, GVec3)]) -> Self {
        let mut segments = Vec::with_capacity(data.len().saturating_sub(1));
        for w in data.windows(2) {
            let (p0, d0) = w[0];
            let (p1, d1) = w[1];
            if let Some(seg) = QuinticPHCurve::from_hermite(p0, p1, d0, d1) {
                segments.push(seg);
            }
        }
        Self { segments }.make_frames_continuous()
    }

    fn make_frames_continuous(mut self) -> Self {
        for k in 1..self.segments.len() {
            let prev_end = self.segments[k - 1].inner.preimage()[2];
            let this_start = self.segments[k].inner.preimage()[0];
            if prev_end.dot(this_start) < 0.0 {
                let flipped = self.segments[k].inner.with_sign_flipped_preimage();
                self.segments[k] = QuinticPHCurve { inner: flipped };
            }
        }
        self
    }
}

// ---------------------------------------------------------------------------
// glam interop for this crate's own types
// ---------------------------------------------------------------------------

impl From<Vec3<f32>> for GVec3 {
    fn from(v: Vec3<f32>) -> Self {
        GVec3::new(v.x, v.y, v.z)
    }
}

impl From<GVec3> for Vec3<f32> {
    fn from(v: GVec3) -> Self {
        Vec3::new(v.x, v.y, v.z)
    }
}

impl From<Vec2<f32>> for glam::f32::Vec2 {
    fn from(v: Vec2<f32>) -> Self {
        glam::f32::Vec2::new(v.x, v.y)
    }
}

impl From<glam::f32::Vec2> for Vec2<f32> {
    fn from(v: glam::f32::Vec2) -> Self {
        Vec2::new(v.x, v.y)
    }
}

impl From<Quat<f32>> for GQuat {
    fn from(q: Quat<f32>) -> Self {
        GQuat::from_array([q.x, q.y, q.z, q.w])
    }
}

impl From<GQuat> for Quat<f32> {
    fn from(q: GQuat) -> Self {
        Quat::new(q.w, q.x, q.y, q.z)
    }
}

impl From<Vec3<f64>> for glam::f64::DVec3 {
    fn from(v: Vec3<f64>) -> Self {
        glam::f64::DVec3::new(v.x, v.y, v.z)
    }
}

impl From<glam::f64::DVec3> for Vec3<f64> {
    fn from(v: glam::f64::DVec3) -> Self {
        Vec3::new(v.x, v.y, v.z)
    }
}
